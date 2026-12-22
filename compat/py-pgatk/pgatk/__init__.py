"""Final Python compatibility bridge for pgatk.

The implementation moved to the Rust ``pgatk`` binary. This module exists only
so that old Python imports fail with an actionable message instead of silently
running an unmaintained implementation.
"""

__version__ = "0.0.28"


def __getattr__(name):
    raise RuntimeError(
        "pgatk's Python API was removed. Install the Rust pgatk binary "
        "(Docker ghcr.io/bigbio/pgatk, a GitHub release binary, or "
        "`cargo install --path rust/crates/pgatk --locked`). Decoy generation "
        "moved to `andes database` and spectrumAI moved to `onsite variant`. "
        f"Attempted to access pgatk.{name}."
    )
