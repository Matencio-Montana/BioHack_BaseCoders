# Project instructions

## Code style
- Keep comments to a minimum. Only comment the non-obvious *why* (a biological assumption, a workaround, a threshold choice). Never restate what the code does.
- No banner/section-divider comments, no docstrings on small obvious functions, no commented-out code.
- Prefer clear variable and function names over explanatory comments.

## Environment
- Python venv: `.venv` (Windows: `.venv\Scripts\python.exe`). Install with `pip install -r requirements.txt`; see `README_install.md`.
- The raw data `IBDverse_TI_atlas_300k_cells.h5ad` (2.1 GB) must never be modified. Open it with `backed="r"`.
