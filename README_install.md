# Installation guide

Setup for the Helical IBD target-discovery hackathon. Follow the section for your machine, then do the common steps at the end.

## 0. Prerequisites

- **Python 3.12** (3.11 also works). Check with `python --version` (Windows) or `python3 --version` (macOS/Linux).
- **Git**.
- About **4 GB of free disk** for the virtual environment, plus 2.1 GB for the data file.
- **16 GB RAM** recommended. The `.h5ad` file is 2.1 GB, so open it in backed mode (see section 5).

## 1. Get the code and the data

```bash
git clone <repo-url> BioHack
cd BioHack
```

The data file `IBDverse_TI_atlas_300k_cells.h5ad` is **not in git** because of its size. Get it from the team's shared drive and put it in the project root, next to `README.md`.

## 2. Create a virtual environment and install packages

Each platform installs PyTorch differently. Pick the block for your machine.

### macOS (Apple Silicon M1–M4 or Intel)

The standard PyTorch wheel on macOS already supports the Apple GPU (the `mps` backend) on Apple Silicon.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

Intel Macs run on CPU. The same commands work.

### Linux with an NVIDIA GPU

The standard PyTorch wheel on Linux is already built with CUDA.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

### Windows with an NVIDIA GPU

On Windows, PyPI only ships the CPU build of PyTorch, so install the CUDA build **first**, then the rest.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install torch --index-url https://download.pytorch.org/whl/cu126
pip install -r requirements.txt
```

- `cu126` supports older cards (Pascal, e.g. GTX 10xx / MX350). For a recent card (RTX 30xx/40xx/50xx) you can use `cu128` instead.
- Check your driver with `nvidia-smi`. The driver must support the CUDA version you pick.
- If PowerShell blocks `Activate.ps1`, run `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` once.
- **Low space on C:?** Run `$env:PIP_CACHE_DIR = "D:\pip-cache"` before `pip install` so the cache goes to another drive.

### CPU only (any OS, no GPU)

```bash
python -m venv .venv
# macOS/Linux: source .venv/bin/activate
# Windows:     .\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install torch --index-url https://download.pytorch.org/whl/cpu
pip install -r requirements.txt
```

On Windows and macOS, a plain `pip install -r requirements.txt` already gives a CPU build. The explicit CPU index matters mainly on Linux, where it avoids downloading about 2 GB of CUDA libraries.

## 3. Check which device PyTorch uses

```bash
python src/device.py
```

Expected output, depending on your machine:

| Machine | Output |
|---|---|
| NVIDIA GPU (Windows/Linux) | `torch 2.x.x+cu126 -> cuda` followed by the GPU name |
| Apple Silicon Mac | `torch 2.x.x -> mps` |
| No GPU / Intel Mac | `torch 2.x.x -> cpu` |

Getting `cpu` on an NVIDIA machine means you installed the CPU wheel. Reinstall it:

```bash
pip uninstall -y torch
pip install torch --index-url https://download.pytorch.org/whl/cu126
```

In code, always pick the device through the helper so the same script runs on every machine:

```python
from src.device import get_device

device = get_device()          # cuda -> mps -> cpu
model = model.to(device)
x = x.to(device)
```

**Mac note:** a few PyTorch operations are not implemented on `mps`. If you hit `NotImplementedError ... mps`, run with CPU fallback for those operations:

```bash
PYTORCH_ENABLE_MPS_FALLBACK=1 python your_script.py
```

## 4. Jupyter

```bash
python -m ipykernel install --user --name biohack --display-name "BioHack (.venv)"
jupyter lab
```

Then pick the **BioHack (.venv)** kernel in your notebook. In VS Code, select the `.venv` interpreter instead.

## 5. Quick data check

```python
import anndata as ad

adata = ad.read_h5ad("IBDverse_TI_atlas_300k_cells.h5ad", backed="r")  # does not load X into RAM
print(adata)
print(adata.obs["condition"].value_counts())
print(adata.obs["label"].value_counts().head(20))
```

To work on a subset in memory, for example the focus cell types:

```python
focus = adata.obs["label"].str.contains("Fibroblasts|Macrophages|Monocytes")
sub = adata[focus].to_memory()
```

## 6. Helical platform (foundation models via Claude)

The foundation models (Geneformer, etc.) run on **Helical's GPUs**, not on your machine. You call them from Claude Code through the Helical MCP plugin. The `helical` Python package is not needed.

1. Create an account at https://console.helical.bio.
2. Install the plugin (in a terminal, or inside Claude Code prefix with `/`):
   ```bash
   claude plugin marketplace add helicalAI/heli-plugin#main
   claude plugin install helical-platform@helical-marketplace
   ```
   On Windows with the VS Code extension, `claude` may not be on your PATH. The binary is at
   `%USERPROFILE%\.vscode\extensions\anthropic.claude-code-<version>-win32-x64\resources\native-binary\claude.exe`.
3. Restart Claude Code (in VS Code: `Ctrl+Shift+P` → **Developer: Reload Window**).
4. In a new Claude Code conversation, type `/mcp`, select `plugin:helical-platform:helical` → **Authenticate**, and sign in in the browser.
5. Check it works by asking Claude: *"Am I connected, and how much credit do I have?"*

Every run is priced first and only starts after you approve it. Check model costs with `listModels` before embedding many cells.

## Troubleshooting

| Problem | Fix |
|---|---|
| `python` not found on macOS | Use `python3`, or install it with `brew install python@3.12` |
| `pip install` fails building `leidenalg` / `python-igraph` | Upgrade pip (`python -m pip install --upgrade pip`) so it picks prebuilt wheels; make sure you are on Python 3.11 or 3.12 |
| `MemoryError` when reading the `.h5ad` | Open it with `backed="r"` and subset before `.to_memory()` |
| `torch.cuda.is_available()` is `False` on NVIDIA | You have the CPU wheel or your driver is too old; see section 3 |
| Helical tools missing in Claude | Restart Claude Code, then authenticate with `/mcp` |
| Helical `402 insufficient_balance` | Top up credits in the console |
