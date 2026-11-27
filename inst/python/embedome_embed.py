"""Protein-embedding backend for the embedome R package.

Called from R through reticulate inside a basilisk environment; `embed()` is the
only entry point. Supports three structure-calibrated TM-Vec architectures
(`tmvec1-large` over ProtT5-XL, `tmvec2` over Lobster-24M, and the standalone
BiLSTM student `tmvec2s`) alongside mean-pooled `esm2` sequence language models,
returning one L2-normalised row per sequence.
"""

import gc
import json
import os
import re
import warnings
from functools import lru_cache

# Must precede the torch import: on macOS a second OpenMP runtime in the process
# aborts at load time, and MPS fallback lets packed BiLSTM ops run seamlessly.
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")

import numpy as np  # noqa: E402
import torch  # noqa: E402
import torch.nn.functional as F  # noqa: E402
from huggingface_hub import hf_hub_download  # noqa: E402
from torch import nn  # noqa: E402
from transformers import (  # noqa: E402
    EsmConfig, EsmModel, EsmTokenizer, T5EncoderModel, T5Tokenizer
)

_STUDENT_AA = "ACDEFGHIKLMNPQRSTVWYXUBZ"
_STUDENT_IDX = {aa: i + 2 for i, aa in enumerate(_STUDENT_AA)}


def _np2_scalar(*args):
    """NumPy 2.x -> 1.26 scalar shim for PyTorch weights_only=True unpickling."""
    return np.core.multiarray.scalar(*args)


_np2_scalar.__module__ = "numpy._core.multiarray"
_np2_scalar.__name__ = "scalar"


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


class _TMVecHead(nn.Module):
    """TM-Vec 1 transformer head over frozen ProtT5 per-residue states."""

    def __init__(self, cfg):
        super().__init__()
        layer = nn.TransformerEncoderLayer(
            d_model=cfg["d_model"], nhead=cfg["nhead"],
            dim_feedforward=cfg["dim_feedforward"], dropout=cfg["dropout"],
            activation=cfg["activation"], batch_first=True)
        self.encoder = nn.TransformerEncoder(
            layer, num_layers=cfg["num_layers"], enable_nested_tensor=False)
        self.mlp = nn.Linear(cfg["d_model"], cfg["out_dim"])

    def forward(self, x, pad):
        x = self.encoder(x, src_key_padding_mask=pad)
        x = x.masked_fill(pad.unsqueeze(-1), 0.0)
        return self.mlp(x.sum(1) / torch.logical_not(pad).sum(1, keepdim=True))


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


class _TMVec2Student(nn.Module):
    """TM-Vec 2s standalone 2-layer BiLSTM + attention-pooling encoder."""

    def __init__(self):
        super().__init__()
        self.embedding = nn.Embedding(26, 128, padding_idx=0)
        self.lstm = nn.LSTM(
            128, 256, 2, batch_first=True, bidirectional=True, dropout=0.1
        )
        self.attention = nn.Linear(512, 1)
        self.output_proj = nn.Sequential(nn.Linear(512, 512))
        self.norm = nn.LayerNorm(512)

    def forward(self, x, lengths):
        mask = x != 0
        emb = self.embedding(x)
        packed = nn.utils.rnn.pack_padded_sequence(
            emb, lengths.cpu(), batch_first=True, enforce_sorted=False
        )
        lstm_out, _ = nn.utils.rnn.pad_packed_sequence(
            self.lstm(packed)[0], batch_first=True, total_length=x.size(1)
        )
        scores = self.attention(lstm_out).squeeze(-1).masked_fill(
            ~mask, float("-inf")
        )
        weights = F.softmax(scores, dim=1)
        pooled = (lstm_out * weights.unsqueeze(-1)).sum(1)
        return self.norm(self.output_proj(pooled))


@lru_cache(maxsize=None)
def _load_prott5(backbone, revision, device, cache_dir):
    kw = {"revision": revision}
    if cache_dir:
        kw["cache_dir"] = cache_dir
    tok = T5Tokenizer.from_pretrained(backbone, do_lower_case=False, **kw)
    return tok, T5EncoderModel.from_pretrained(backbone, **kw).eval().to(device)


@lru_cache(maxsize=None)
def _load_tmvec1_large(weights, device, cfg_json):
    cfg = json.loads(cfg_json)
    state = torch.load(weights, map_location="cpu", weights_only=True)["state_dict"]
    head = _TMVecHead(cfg)
    head.load_state_dict(state, strict=True)
    return head.eval().to(device)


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
    for name, param in mdl.named_parameters():
        if name not in mapped and (
            name.endswith(".bias") or name.startswith("contact_head.")
        ):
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


@lru_cache(maxsize=None)
def _load_tmvec2s(backbone, revision, device, cache_dir):
    cdir = cache_dir or None
    pt_path = hf_hub_download(
        backbone, "tmvec2_student.pt", revision=revision, cache_dir=cdir)
    with torch.serialization.safe_globals([
        _np2_scalar, np.dtype, type(np.dtype("float64")), type(np.dtype("float32"))
    ]):
        ckpt = torch.load(pt_path, map_location="cpu", weights_only=True)
    raw = ckpt["model_state_dict"]
    state = {
        (k[12:] if k.startswith("seq_encoder.") else k): v
        for k, v in raw.items()
    }
    mdl = _TMVec2Student()
    mdl.load_state_dict(state, strict=True)
    return mdl.eval().to(device)


@lru_cache(maxsize=None)
def _load_esm2(backbone, revision, device, cache_dir):
    kw = {"revision": revision}
    if cache_dir:
        kw["cache_dir"] = cache_dir
    tok = EsmTokenizer.from_pretrained(backbone, **kw)
    mdl = EsmModel.from_pretrained(
        backbone, add_pooling_layer=False, **kw
    ).eval().to(device)
    return tok, mdl


def _run_tmvec1(seqs, device, backbone, revision, head, cache_dir):
    tok, body = _load_prott5(backbone, revision, device, cache_dir)
    enc = tok([" ".join(re.sub(r"[UZOB]", "X", s)) for s in seqs],
              padding=True, return_tensors="pt")
    ids, attn = enc["input_ids"].to(device), enc["attention_mask"].to(device)
    h = body(input_ids=ids, attention_mask=attn).last_hidden_state
    lens = (attn.sum(1) - 1).tolist()
    width = int(max(lens))
    x = torch.zeros(len(lens), width, h.shape[2], device=device)
    pad = torch.ones(len(lens), width, dtype=torch.bool, device=device)
    for i, n in enumerate(lens):
        x[i, :n] = h[i, :n].float()
        pad[i, :n] = False
    return head(x, pad)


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


def _run_tmvec2(seqs, device, backbone, revision, head, cache_dir):
    tok, body = _load_lobster(backbone, revision, device, cache_dir)
    _reset_corrupt_rope(body)
    enc = tok([s.replace("X", "<unk>") for s in seqs],
              padding=True, return_tensors="pt")
    ids, attn = enc["input_ids"].to(device), enc["attention_mask"].to(device)
    h = body(input_ids=ids, attention_mask=attn).last_hidden_state.float()
    return head(h, attn == 0)


def _run_tmvec2s(seqs, device, backbone, revision, cache_dir):
    mdl = _load_tmvec2s(backbone, revision, device, cache_dir)
    lens = [len(s) for s in seqs]
    width = max(lens)
    x = torch.zeros((len(seqs), width), dtype=torch.long, device=device)
    for i, s in enumerate(seqs):
        x[i, :len(s)] = torch.tensor(
            [_STUDENT_IDX.get(c, 1) for c in s], dtype=torch.long, device=device
        )
    return mdl(x, torch.tensor(lens, dtype=torch.long))


def _run_esm2(seqs, device, backbone, revision, cache_dir):
    tok, body = _load_esm2(backbone, revision, device, cache_dir)
    _reset_corrupt_rope(body)
    enc = tok(seqs, padding=True, return_tensors="pt")
    ids, attn = enc["input_ids"].to(device), enc["attention_mask"].to(device)
    h = body(input_ids=ids, attention_mask=attn).last_hidden_state
    lens = (attn.sum(1) - 2).tolist()
    out = torch.empty((len(lens), h.shape[2]), dtype=torch.float32, device=device)
    for i, n in enumerate(lens):
        out[i] = h[i, 1:1 + n].float().mean(0)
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
    return (isinstance(error, MemoryError)
            or "out of memory" in str(error).lower()
            or "allocate memory" in str(error).lower())


@torch.no_grad()
def embed(seqs, spec_json, weights, device, batch_size, cache_dir=""):
    """Embed a list of amino-acid strings into one L2-normalised row each."""
    spec = json.loads(spec_json)
    head, backbone = spec["head"], spec["backbone"]
    for key in ("backbone_revision", "head_revision"):
        if key in spec and not re.fullmatch(r"[0-9a-f]{40}", spec[key]):
            raise ValueError("{} must be an immutable commit SHA".format(key))
    revision = spec["backbone_revision"]
    if head == "tmvec2" and "head_revision" not in spec:
        raise ValueError("tmvec2 requires a pinned head_revision")
    seqs = list(seqs)
    batch_size = int(batch_size)
    cdir = str(cache_dir or "")
    if cdir:
        os.makedirs(cdir, exist_ok=True)
    device = resolve_device(device)

    def make_run(dev):
        if head == "tmvec1-large":
            top = _load_tmvec1_large(weights, dev, json.dumps(spec["config"]))
            _load_prott5(backbone, revision, dev, cdir)
            return lambda batch: _run_tmvec1(
                batch, dev, backbone, revision, top, cdir)
        if head == "tmvec2":
            top = _load_tmvec2_head(weights, spec["head_revision"], dev, cdir)
            _load_lobster(backbone, revision, dev, cdir)
            return lambda batch: _run_tmvec2(
                batch, dev, backbone, revision, top, cdir)
        if head == "tmvec2s":
            _load_tmvec2s(backbone, revision, dev, cdir)
            return lambda batch: _run_tmvec2s(batch, dev, backbone, revision, cdir)
        if head == "esm2":
            _load_esm2(backbone, revision, dev, cdir)
            return lambda batch: _run_esm2(batch, dev, backbone, revision, cdir)
        raise ValueError("unknown head type '{}'".format(head))

    run = make_run(device)

    order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
    ordered = [seqs[i] for i in order]
    lengths = [len(s) for s in ordered]

    def run_batch(batch):
        try:
            return [run(batch).cpu().numpy()]
        except (RuntimeError, MemoryError) as error:
            if not _is_oom(error):
                raise
            if device != "cpu":
                gc.collect()
                getattr(torch, device).empty_cache()
            if len(batch) == 1:
                if device == "cpu":
                    raise MemoryError(
                        "a {}-residue sequence does not fit in host memory "
                        "even in a batch of 1".format(
                            len(batch[0]))) from error
                warnings.warn(
                    "a {}-residue sequence does not fit in {} memory; "
                    "embedding it on the CPU instead, which is much slower"
                    .format(len(batch[0]), device))
                return [make_run("cpu")(batch).cpu().numpy()]
            middle = len(batch) // 2
            return run_batch(batch[:middle]) + run_batch(batch[middle:])

    pieces = []
    for start, stop in _batches(lengths, batch_size):
        pieces.extend(run_batch(ordered[start:stop]))
        if device != "cpu":
            getattr(torch, device).empty_cache()

    out = np.concatenate(pieces)
    inv = np.empty(len(order), dtype=np.intp)
    inv[order] = np.arange(len(order))
    out = out[inv]
    return out / np.linalg.norm(out, axis=1, keepdims=True)


if __name__ == "__main__":
    assert list(_batches([10] * 17, 16)) == [(0, 16), (16, 17)]
    assert list(_batches([10] * 5, 2)) == [(0, 2), (2, 4), (4, 5)]
    assert list(_batches([9000, 9000], 16)) == [(0, 1), (1, 2)]
    assert list(_batches([50000], 16)) == [(0, 1)]
    assert list(_batches([], 16)) == []
    assert _is_oom(MemoryError())
    assert _is_oom(RuntimeError("CUDA out of memory."))
    assert not _is_oom(RuntimeError("shape mismatch"))
    dummy = nn.Module()
    dummy._seq_len_cached = 1188
    dummy._cos_cached = torch.zeros(1, 1, 1158, 4)
    dummy._sin_cached = torch.zeros(1, 1, 1158, 4)
    _reset_corrupt_rope(dummy)
    assert dummy._seq_len_cached is None
    print("ok")
