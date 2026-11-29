# The Python side of embed_proteins() lives in a basilisk-managed virtual
# environment rather than in whatever Python reticulate happens to find. Every
# version is pinned, so the stack Bioconductor's build machines install is the
# stack a user gets, and it cannot be perturbed by the rest of their system.
#
# Bumping any pin here changes the embeddings, so treat it as a version bump of
# the ground metric, not as routine maintenance: the embeddings stored in
# data/simulate_cog.rda were produced by the stack below. Model weights are
# pinned separately, to commit revisions in inst/extdata/models.json.
#
# basilisk is also why DESCRIPTION sets `StagedInstall: no`: its environments
# cannot carry a staged install path. R CMD check's NOTE about it is expected.
#
# This file is sourced standalone by configureBasiliskEnv() from ./configure,
# so it must not assume the rest of the package is loaded. There is
# deliberately no configure.win: R runs it through sh, which Windows has only
# with Rtools or git, so it made a GitHub install fail on a bare Windows
# machine. `embedome_env` carries no leading dot on purpose:
# configureBasiliskEnv() collects environments with ls(), which skips
# dot-prefixed names, and would silently build nothing.
#
# One environment, not one per model: every entry in inst/extdata/models.json
# runs on these pins. Split only when a model needs pins that genuinely cannot
# coexist with these -- configure builds every environment declared here, so an
# extra one costs another multi-GB torch on the Bioconductor builders.
# 3.11.9 is the last 3.11 release with a python.org Windows installer, which
# basilisk's pyenv route needs there; 3.11.10+ are source-only.
embedome_python <- "3.11.9"

embedome_env <- basilisk::BasiliskEnvironment(
    envname = "embedome-embed",
    pkgname = "embedome",
    packages = paste0("python=", embedome_python),
    pip = c(
        "torch==2.6.0",
        "transformers==4.46.3",
        "safetensors==0.4.5",
        "huggingface_hub==0.26.5",
        "numpy==1.26.4",
        # Rostlab/prot_t5_xl_uniref50 ships only a SentencePiece
        # `spiece.model`, so transformers has to convert it into a fast
        # tokenizer at load time and needs both of these to do it. Without
        # protobuf the conversion silently falls back to a TikToken extractor
        # and dies on a file that is not one.
        "sentencepiece==0.2.0",
        "protobuf==5.29.1"
    )
)

.check_platform <- function() {
    info <- Sys.info()
    if (identical(info[["sysname"]], "Darwin") &&
        identical(info[["machine"]], "x86_64")) {
        stop(
            "embed_proteins() requires PyTorch >= 2.6, which does not ship ",
            "prebuilt wheels for Intel macOS (x86_64). Run embedding on ",
            "Apple Silicon, Linux, or Windows, or attach precomputed ",
            "embeddings via S4Vectors::mcols(x)$embedding <- Z.",
            call. = FALSE
        )
    }
    invisible()
}

# basilisk >= 1.22 builds the environment on a Python from pyenv, which needs
# git on every OS and compiles Python from source on macOS and Linux. A uv
# standalone build needs neither (reticulate fetches uv itself), so hand one to
# basilisk through its documented BASILISK_CUSTOM_PYTHON_* override before the
# environment is first built. An override already set (e.g. by an admin) wins;
# if uv fails, basilisk falls back to pyenv.
.standalone_python <- function() {
    var <- paste0(
        "BASILISK_CUSTOM_PYTHON_",
        gsub(".", "_", embedome_python, fixed = TRUE)
    )
    built <- file.path(
        basilisk::getExternalDir(), "embedome",
        utils::packageVersion("embedome"), "embedome-embed"
    )
    if (nzchar(Sys.getenv(var)) || basilisk::useSystemDir() ||
        file.exists(built)) {
        return(invisible())
    }
    cmd <- shQuote("import sys; print(sys._base_executable)")
    py <- tryCatch(
        reticulate::uv_run_tool(
            "python", c("-c", cmd),
            python_version = embedome_python, stdout = TRUE
        ),
        error = identity, warning = identity
    )
    why <- NULL
    if (inherits(py, "condition")) {
        why <- conditionMessage(py)
        py <- character()
    }
    py <- trimws(py)
    py <- py[nzchar(py)]
    py <- utils::tail(py, 1L)
    if (length(py) && file.exists(py)) {
        do.call(Sys.setenv, stats::setNames(list(py), var))
    } else {
        # Otherwise the user sees only pyenv's "requires git", which hides the
        # real cause (on Linux, usually no curl or wget for uv's installer).
        message(
            "Could not get a standalone Python through uv",
            if (length(why)) c(" (", why, ")"),
            "; falling back to basilisk's pyenv, which needs git."
        )
    }
    invisible()
}

# On Linux, R linked against OpenBLAS >= 0.3.26 exposes cblas_sgemm_batch in
# the global ELF symbol table, hijacking PyTorch's statically linked Intel MKL
# cblas_sgemm_batch inside libtorch_cpu.so and segfaulting batched attention
# matmuls. Preloading libtorch_cpu.so into the isolated PSOCK worker process
# (via a temporary LD_PRELOAD restored right after spawn) prevents interposition
# without affecting the parent R session.
.start_embed_worker <- function(sysname = Sys.info()[["sysname"]]) {
    if (identical(sysname, "Linux")) {
        envpath <- basilisk::obtainEnvironmentPath(embedome_env)
        libs <- if (nzchar(envpath)) {
            Sys.glob(file.path(
                envpath, "lib*", "python*", "site-packages",
                "torch", "lib", "libtorch_cpu.so"
            ))
        }
        if (length(libs)) {
            old <- Sys.getenv("LD_PRELOAD", unset = NA_character_)
            on.exit(
                if (is.na(old)) {
                    Sys.unsetenv("LD_PRELOAD")
                } else {
                    Sys.setenv(LD_PRELOAD = old)
                },
                add = TRUE
            )
            preload <- if (!is.na(old) && nzchar(old)) {
                paste(libs[[1L]], old, sep = ":")
            } else {
                libs[[1L]]
            }
            Sys.setenv(LD_PRELOAD = preload)
        }
    }
    basilisk::basiliskStart(embedome_env, fork = FALSE, shared = FALSE)
}
