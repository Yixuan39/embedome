"""Protein-embedding backend for the embedome R package.

Invoked as a standalone Python subprocess inside the basilisk environment
defined in `R/basilisk.R`; `embed()` is the core entry point and `_run_cli()`
handles binary matrix IPC with R. Supports structure-calibrated `tmvec2`
(TM-Vec 2 over Lobster-24M) alongside mean-pooled `lobster` sequence language
models (`lobster-24m`, `lobster-150m`) through a single `weights_only=True`
checkpoint loader, returning L2-normalised float64 rows and any deduplicated
device-fallback warnings.
"""

import gc
import json
import os
import re
import sys
from functools import lru_cache

# Must precede the torch import: on macOS a second OpenMP runtime in the process
# aborts at load time, and MPS fallback handles any unsupported ops cleanly.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")

import numpy as np  # noqa: E402
import torch  # noqa: E402
from huggingface_hub import hf_hub_download  # noqa: E402
from torch import nn  # noqa: E402
from tqdm import tqdm  # noqa: E402
from transformers import EsmConfig, EsmModel, EsmTokenizer  # noqa: E402


def _lobster_expected_missing(cfg_d):
    """Exact EsmModel parameters omitted by Lobster checkpoints (contact_head
    plus Q/K/V/intermediate linear biases disabled in config.json)."""
    n_layers = int(cfg_d["num_hidden_layers"])
    bias_flags = (
        ("attention.self.query", bool(cfg_d.get("query_bias", True))),
        ("attention.self.key", bool(cfg_d.get("key_bias", True))),
        ("attention.self.value", bool(cfg_d.get("value_bias", True))),
        ("intermediate.dense", bool(cfg_d.get("intermediate_bias", True))),
    )
    missing = {"contact_head.regression.weight", "contact_head.regression.bias"}
    for layer in range(n_layers):
        for part, has_bias in bias_flags:
            if not has_bias:
                missing.add("encoder.layer.{}.{}.bias".format(layer, part))
    return frozenset(missing)


def resolve_device(requested):
    """Map "auto" onto the best available accelerator, or check an explicit one."""
    mps = getattr(torch.backends, "mps", None)
    available = {"cuda": torch.cuda.is_available(),
                 "mps": mps is not None and mps.is_available(),
                 "cpu": True}
    if requested == "auto":
        return next(name for name, ok in available.items() if ok)
    if not available[requested]:
        raise ValueError(
            "requested device '{}' is not available (torch reports {})".format(
                requested,
                ", ".join("{} = {}".format(*kv) for kv in available.items())))
    return requested


class _TMVec2Head(nn.Module):
    """TM-Vec 2 transformer + 2-layer MLP head over frozen Lobster-24M states."""

    def __init__(self, cfg):
        super().__init__()
        layer = nn.TransformerEncoderLayer(
            d_model=cfg["d_model"], nhead=cfg["nhead"],
            dim_feedforward=cfg["dim_feedforward"], dropout=cfg["dropout"],
            activation=cfg["activation"], batch_first=True, norm_first=False)
        self.encoder = nn.TransformerEncoder(
            layer, num_layers=cfg["num_layers"], enable_nested_tensor=False)
        hidden = cfg.get("projection_hidden_dim") or cfg["d_model"]
        self.projection = nn.Sequential(
            nn.Linear(cfg["d_model"], hidden),
            nn.ReLU(),
            nn.Dropout(cfg["dropout"]),
            nn.Linear(hidden, cfg["out_dim"])
        )

    def forward(self, x, pad):
        x = self.encoder(x, src_key_padding_mask=pad)
        x = x.masked_fill(pad.unsqueeze(-1), 0.0)
        pooled = x.sum(1) / torch.logical_not(pad).sum(1, keepdim=True)
        return self.projection(pooled)


@lru_cache(maxsize=None)
def _load_lobster(backbone, revision, device, cache_dir):
    cdir = cache_dir or None
    vocab_path = hf_hub_download(
        backbone, "vocab.txt", revision=revision, cache_dir=cdir)
    cfg_path = hf_hub_download(
        backbone, "config.json", revision=revision, cache_dir=cdir)
    bin_path = hf_hub_download(
        backbone, "pytorch_model.bin", revision=revision, cache_dir=cdir)
    with open(cfg_path) as handle:
        cfg_d = json.load(handle)
    tok = EsmTokenizer(vocab_file=vocab_path)
    cfg = EsmConfig(
        vocab_size=cfg_d["vocab_size"],
        mask_token_id=cfg_d["mask_token_id"],
        pad_token_id=cfg_d["pad_token_id"],
        hidden_size=cfg_d["hidden_size"],
        num_hidden_layers=cfg_d["num_hidden_layers"],
        num_attention_heads=cfg_d["num_attention_heads"],
        intermediate_size=cfg_d["intermediate_size"],
        hidden_dropout_prob=cfg_d["hidden_dropout_prob"],
        attention_probs_dropout_prob=cfg_d["attention_probs_dropout_prob"],
        max_position_embeddings=cfg_d["max_position_embeddings"],
        initializer_range=cfg_d["initializer_range"],
        layer_norm_eps=cfg_d["layer_norm_eps"],
        position_embedding_type=cfg_d["position_embedding_type"],
        emb_layer_norm_before=bool(cfg_d["emb_layer_norm_before"]),
        token_dropout=cfg_d["token_dropout"],
    )
    mdl = EsmModel(cfg, add_pooling_layer=False)
    raw = torch.load(bin_path, map_location="cpu", weights_only=True)
    mapped = {
        k[7:]: v for k, v in raw.items()
        if k.startswith("LMBase.") and k != "LMBase.embeddings.position_ids"
    }
    expected_missing = _lobster_expected_missing(cfg_d)
    missing = {name for name, _ in mdl.named_parameters() if name not in mapped}
    if missing != expected_missing:
        unexpected = sorted(missing - expected_missing)
        raise RuntimeError(
            "Lobster checkpoint missing unexpected parameter(s): {}".format(
                ", ".join(unexpected) if unexpected else "mismatch with expected bias set"
            )
        )
    for name, param in mdl.named_parameters():
        if name in expected_missing:
            mapped[name] = torch.zeros_like(param)
    mdl.load_state_dict(mapped, strict=True)
    return tok, mdl.eval().to(device)


@lru_cache(maxsize=None)
def _load_tmvec2_head(repo, revision, device, cache_dir):
    cdir = cache_dir or None
    p_path = hf_hub_download(
        repo, "params.json", revision=revision, cache_dir=cdir)
    with open(p_path) as handle:
        cfg = json.load(handle)
    ckpt = hf_hub_download(
        repo, "tmvec-2.ckpt", revision=revision, cache_dir=cdir)
    state = torch.load(ckpt, map_location="cpu", weights_only=True)["state_dict"]
    head = _TMVec2Head(cfg)
    head.load_state_dict(state, strict=True)
    return head.eval().to(device)


def _clear_model_caches(device=None):
    for loader in (_load_lobster, _load_tmvec2_head):
        loader.cache_clear()
    gc.collect()
    if device and device != "cpu":
        getattr(torch, device).empty_cache()


def _reset_corrupt_rope(model):
    """Reset HuggingFace RotaryEmbedding caches left inconsistent after an OOM."""
    for mod in model.modules():
        cached_len = getattr(mod, "_seq_len_cached", None)
        if cached_len is not None:
            cos = getattr(mod, "_cos_cached", None)
            sin = getattr(mod, "_sin_cached", None)
            if (cos is None or sin is None
                    or cos.shape[-2] != cached_len
                    or sin.shape[-2] != cached_len):
                mod._seq_len_cached = None


def _encode_lobster_states(seqs, device, backbone, revision, cache_dir):
    tok, body = _load_lobster(backbone, revision, device, cache_dir)
    _reset_corrupt_rope(body)
    # Replace X explicitly so contiguous runs (e.g. XXXXX) map to one <unk> per
    # residue rather than collapsing into a single OOV token.
    enc = tok([s.replace("X", "<unk>") for s in seqs],
              padding=True, return_tensors="pt")
    ids, attn = enc["input_ids"].to(device), enc["attention_mask"].to(device)
    h = body(input_ids=ids, attention_mask=attn).last_hidden_state.float()
    return h, attn


def _run_tmvec2(seqs, device, backbone, revision, head, cache_dir):
    h, attn = _encode_lobster_states(seqs, device, backbone, revision, cache_dir)
    return head(h, attn == 0)


def _run_lobster(seqs, device, backbone, revision, cache_dir):
    h, attn = _encode_lobster_states(seqs, device, backbone, revision, cache_dir)
    # Exclude BOS (<cls>) and EOS (<eos>) tokens when mean-pooling residues.
    lens = (attn.sum(1) - 2).tolist()
    out = torch.empty((len(lens), h.shape[2]), dtype=torch.float32, device=device)
    for i, n in enumerate(lens):
        out[i] = h[i, 1:1 + n].mean(0)
    return out


def _batches(lengths, batch_size):
    """Yield (start, stop) index pairs partitioning the sequences in order."""
    if not lengths:
        return
    start, longest = 0, 0
    for i, n in enumerate(lengths):
        widest = max(longest, n)
        if i > start and (i - start + 1 > batch_size
                          or (i - start + 1) * widest > 16384):
            yield start, i
            start, longest = i, n
        else:
            longest = widest
    yield start, len(lengths)


def _is_oom(error):
    msg = str(error).lower()
    return (isinstance(error, MemoryError)
            or "out of memory" in msg
            or "allocate memory" in msg
            or "invalid buffer size" in msg)


def _run_with_oom_retry(batch, run_ref, on_cpu_fallback, empty_cache):
    """Run one batch, exiting the except frame before freeing memory and retrying."""
    oom = False
    try:
        return [run_ref[0](batch).cpu().numpy()]
    except (RuntimeError, MemoryError) as error:
        if not _is_oom(error):
            raise
        oom = True
    if oom:
        gc.collect()
        empty_cache()
        if len(batch) == 1:
            return [on_cpu_fallback(batch).cpu().numpy()]
        middle = len(batch) // 2
        return (
            _run_with_oom_retry(batch[:middle], run_ref, on_cpu_fallback, empty_cache)
            + _run_with_oom_retry(batch[middle:], run_ref, on_cpu_fallback, empty_cache)
        )


@torch.no_grad()
def embed(
    seqs, spec_json, weights, device, batch_size,
    cache_dir="", ids=None, progress=False,
):
    """Embed a list of amino-acid strings into L2-normalised float64 rows."""
    spec = json.loads(spec_json) if isinstance(spec_json, str) else dict(spec_json)
    head, backbone = spec["head"], spec["backbone"]
    for key in ("backbone_revision", "head_revision"):
        if key in spec and not re.fullmatch(r"[0-9a-f]{40}", spec[key]):
            raise ValueError("{} must be an immutable commit SHA".format(key))
    revision = spec["backbone_revision"]
    if head == "tmvec2" and "head_revision" not in spec:
        raise ValueError("tmvec2 requires a pinned head_revision")
    seqs = list(seqs)
    ids = list(ids) if ids is not None else None
    batch_size = int(batch_size)
    cdir = str(cache_dir or "")
    if cdir:
        os.makedirs(cdir, exist_ok=True)
    device = resolve_device(device)
    notes = []

    def add_note(msg):
        if msg not in notes:
            notes.append(msg)

    def make_run(dev):
        if head == "tmvec2":
            top = _load_tmvec2_head(weights, spec["head_revision"], dev, cdir)
            _load_lobster(backbone, revision, dev, cdir)
            return lambda batch: _run_tmvec2(
                batch, dev, backbone, revision, top, cdir)
        if head == "lobster":
            _load_lobster(backbone, revision, dev, cdir)
            return lambda batch: _run_lobster(
                batch, dev, backbone, revision, cdir)
        raise ValueError("unknown head type '{}'".format(head))

    load_oom = False
    try:
        run_ref = [make_run(device)]
    except (RuntimeError, MemoryError) as error:
        if not _is_oom(error) or device == "cpu":
            raise
        load_oom = True
    if load_oom:
        _clear_model_caches(device)
        add_note(
            "model does not fit in {} memory; embedding on the CPU instead, "
            "which is much slower".format(device))
        device = "cpu"
        run_ref = [make_run("cpu")]

    def empty_cache():
        if device != "cpu":
            getattr(torch, device).empty_cache()

    def fallback_to_cpu(batch):
        nonlocal device
        if device == "cpu":
            raise MemoryError(
                "a {}-residue sequence does not fit in host memory "
                "even in a batch of 1".format(len(batch[0])))
        add_note(
            "a {}-residue sequence does not fit in {} memory; "
            "switching to CPU for it and remaining batches, which is much slower"
            .format(len(batch[0]), device))
        old_dev = device
        run_ref[0] = None
        _clear_model_caches(old_dev)
        device = "cpu"
        try:
            run_ref[0] = make_run("cpu")
            return run_ref[0](batch)
        except (RuntimeError, MemoryError) as cpu_err:
            if _is_oom(cpu_err):
                raise MemoryError(
                    "a {}-residue sequence does not fit in host memory "
                    "even in a batch of 1".format(len(batch[0]))) from None
            raise

    order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
    ordered = [seqs[i] for i in order]
    lengths = [len(s) for s in ordered]

    pieces = []
    with tqdm(total=len(ordered), disable=not progress, unit="seq") as pbar:
        for start, stop in _batches(lengths, batch_size):
            pieces.extend(_run_with_oom_retry(
                ordered[start:stop], run_ref, fallback_to_cpu, empty_cache
            ))
            empty_cache()
            pbar.update(stop - start)

    out = np.concatenate(pieces).astype(np.float64, copy=False)
    inv = np.empty(len(order), dtype=np.intp)
    inv[order] = np.arange(len(order))
    out = out[inv]
    norms = np.linalg.norm(out, axis=1, keepdims=True)
    bad = np.where(~np.isfinite(norms[:, 0]) | (norms[:, 0] == 0))[0]
    if len(bad):
        idx0 = int(bad[0])
        who = (
            "'{}' (sequence {})".format(ids[idx0], idx0 + 1)
            if ids is not None and idx0 < len(ids)
            else "sequence {}".format(idx0 + 1)
        )
        raise RuntimeError(
            "Embedding row for {} has zero or non-finite norm.".format(who)
        )
    out = out / norms
    return {"embeddings": out, "warnings": notes}


def _run_cli(argv):
    if len(argv) != 7 or argv[1] != "--request" or argv[3] != "--output" or argv[5] != "--meta":
        raise SystemExit(
            "Usage: embedome_embed.py --request <req.json> --output <out.bin> --meta <meta.json>"
        )
    req_path, out_path, meta_path = argv[2], argv[4], argv[6]
    try:
        with open(req_path, encoding="utf-8") as handle:
            req = json.load(handle)
        res = embed(
            seqs=req["seqs"],
            spec_json=req["spec"],
            weights=req["weights"],
            device=req["device"],
            batch_size=req["batch_size"],
            cache_dir=req.get("cache_dir", ""),
            ids=req.get("ids"),
            progress=bool(req.get("progress", False)),
        )
        emb = res["embeddings"]
        np.ascontiguousarray(emb.T, dtype="<f8").tofile(out_path)
        meta = {
            "ok": True,
            "nrow": int(emb.shape[0]),
            "ncol": int(emb.shape[1]),
            "warnings": list(res["warnings"]),
        }
        with open(meta_path, "w", encoding="utf-8") as handle:
            json.dump(meta, handle)
    except Exception as exc:
        with open(meta_path, "w", encoding="utf-8") as handle:
            json.dump({"ok": False, "error": str(exc)}, handle)
        sys.exit(1)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        _run_cli(sys.argv)
        sys.exit(0)

    import tempfile
    import weakref

    assert list(_batches([10] * 17, 16)) == [(0, 16), (16, 17)]
    assert list(_batches([10] * 5, 2)) == [(0, 2), (2, 4), (4, 5)]
    assert list(_batches([9000, 9000], 16)) == [(0, 1), (1, 2)]
    assert list(_batches([50000], 16)) == [(0, 1)]
    assert list(_batches([], 16)) == []
    assert _is_oom(MemoryError())
    assert _is_oom(RuntimeError("CUDA out of memory."))
    assert _is_oom(RuntimeError("Invalid buffer size: 17.50 GB"))
    assert not _is_oom(RuntimeError("shape mismatch"))

    held = []
    alive_on_retry = []

    class _Box:
        pass

    def _flaky_run(batch):
        if len(batch) > 1:
            box = _Box()
            held.append(weakref.ref(box))
            raise RuntimeError("CUDA out of memory.")
        alive_on_retry.append(held[0]() is not None)
        return torch.ones((1, 2), dtype=torch.float32)

    out = _run_with_oom_retry(["AA", "BB"], [_flaky_run], None, lambda: None)
    assert len(out) == 2
    assert alive_on_retry == [False, False]

    zero_vec = np.array([[1.0, 0.0], [0.0, 0.0]], dtype=np.float64)
    z_norms = np.linalg.norm(zero_vec, axis=1, keepdims=True)
    assert list(np.where(~np.isfinite(z_norms[:, 0]) | (z_norms[:, 0] == 0))[0]) == [1]

    sample_mat = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], dtype=np.float64)
    with tempfile.NamedTemporaryFile(delete=False) as tf:
        bin_name = tf.name
    try:
        np.ascontiguousarray(sample_mat.T, dtype="<f8").tofile(bin_name)
        flat = np.fromfile(bin_name, dtype="<f8")
        assert list(flat) == [1.0, 4.0, 2.0, 5.0, 3.0, 6.0]
    finally:
        os.unlink(bin_name)

    dummy = nn.Module()
    dummy._seq_len_cached = 1188
    dummy._cos_cached = torch.zeros(1, 1, 1158, 4)
    dummy._sin_cached = torch.zeros(1, 1, 1158, 4)
    _reset_corrupt_rope(dummy)
    assert dummy._seq_len_cached is None
    cfg_24m = {
        "num_hidden_layers": 10, "query_bias": False, "key_bias": False,
        "value_bias": False, "intermediate_bias": False,
    }
    cfg_150m = dict(cfg_24m, num_hidden_layers=27)
    assert len(_lobster_expected_missing(cfg_24m)) == 42
    assert len(_lobster_expected_missing(cfg_150m)) == 110
    print("ok")
