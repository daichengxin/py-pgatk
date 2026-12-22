# Final Python compatibility bridge (`pgatk` 0.0.28)

This directory is **not** part of the Rust runtime or Docker image. It is the
source for the final frozen Python release whose only job is to make pinned
Python pipelines fail loudly with migration pointers instead of staying on the
old implementation:

- Active commands are forwarded to the Rust `pgatk` binary (`PGATK_BIN` or
  `pgatk` on `PATH`).
- Removed commands (`generate-database`, `generate-decoy`, `spectrumai`) exit
  with a clear pointer to `andes database` or `onsite variant`.
- `import pgatk` raises an actionable error pointing at the Rust installation.

Build the final bridge wheel only when retiring the PyPI project:

```bash
cd compat/py-pgatk
python -m build
```
