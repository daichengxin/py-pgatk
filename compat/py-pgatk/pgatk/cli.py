"""Console bridge that forwards active commands to the Rust pgatk binary."""

import os
import shutil
import sys

_REMOVED = {
    "generate-database": (
        "decoy generation moved to `andes database` in bigbio/andes "
        "(use --decoy-strategy protein-reverse|protein-shuffle|decoypyrat|pgdbdeep)"
    ),
    "generate-decoy": (
        "decoy generation moved to `andes database` in bigbio/andes "
        "(use --decoy-strategy protein-reverse|protein-shuffle|decoypyrat|pgdbdeep)"
    ),
    "spectrumai": (
        "spectrum-based variant validation moved to `onsite variant` in bigbio/onsite"
    ),
}


def _find_binary():
    override = os.environ.get("PGATK_BIN")
    if override:
        if os.path.isfile(override) and os.access(override, os.X_OK):
            return override
        raise SystemExit(f"pgatk bridge: PGATK_BIN={override!r} is not executable")
    me = os.path.realpath(sys.argv[0]) if sys.argv else ""
    for candidate in ("pgatk", "pgatk-rs"):
        resolved = shutil.which(candidate)
        if resolved and os.path.realpath(resolved) != me:
            return resolved
    raise SystemExit(
        "pgatk bridge: the Rust `pgatk` binary was not found on PATH. Install "
        "it from ghcr.io/bigbio/pgatk, a GitHub release, or "
        "`cargo install --path rust/crates/pgatk --locked`, or set PGATK_BIN."
    )


def main():
    args = sys.argv[1:]
    command = args[0] if args else None
    if command in _REMOVED:
        print(
            f"pgatk bridge: command `{command}` was removed from pgatk; "
            f"{_REMOVED[command]}.",
            file=sys.stderr,
        )
        raise SystemExit(2)
    binary = _find_binary()
    os.execv(binary, [binary, *args])


if __name__ == "__main__":
    main()
