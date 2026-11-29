# Running GPU work on a Nebius VM, driven from Claude Code (option A)

**Readers:** Montana (part 1, one-time setup) and any Claude Code session, on any Claude account (parts 2 to 4).

**Principle:** Claude Code runs on the Windows PC in `D:\BioHack`. It writes code in the repo, copies it to the VM with `scp`, runs it with `ssh`, and copies the results back. The VM only knows the SSH key, so any Claude account logged in on this PC can drive it.

**Launch line for a new session:**
> Exécute prompts/nebius_gpu.md. Task: <task>. Deadline: <HH:MM London>.

## Part 1. One-time setup (human, about 15 min)

### 1.1 Dedicated SSH key, no passphrase

A passphrase would block Claude, which cannot type it. Run this in **Git Bash**:

```
ssh-keygen -t ed25519 -f ~/.ssh/id_nebius -N "" -C "nebius-biohack"
cat ~/.ssh/id_nebius.pub
```

In Windows PowerShell 5.1, `-N ""` fails ("option requires an argument -- N"), because PowerShell drops empty arguments. Use Git Bash, or write `-N '""'` in PowerShell.

Done on 2026-11-29: `~/.ssh/id_nebius` exists on this PC.

Copy the printed line (`ssh-ed25519 AAAA…`). It is the public key and is safe to paste into the console.

### 1.2 Create the VM

At [console.nebius.com](https://console.nebius.com), go to **Compute → Virtual machines → Create**:

| Field | Value |
|---|---|
| Platform / preset | 1 GPU (H100 or L40S); one GPU is enough |
| Image | Ubuntu **with CUDA drivers** |
| Boot disk | ~200 GB |
| Network | **public IP** enabled |
| Access | username `montana` + the public key from 1.1 |

If creation fails with a quota error, the project has no GPU quota in that region: request it in the console, or try another region.

Note the **public IP** once the VM is running.

### 1.3 SSH alias

Append to `~/.ssh/config` (`C:\Users\<you>\.ssh\config`):

```
Host nebius
    HostName <PUBLIC IP>
    User montana
    IdentityFile ~/.ssh/id_nebius
    StrictHostKeyChecking accept-new
    ServerAliveInterval 30
```

Test from a terminal:

```
ssh -o BatchMode=yes nebius nvidia-smi
```

It must print the GPU table without asking for anything.

### 1.4 Let Claude Code run SSH commands without prompting

This step is optional. Without it, Auto mode may ask before each `ssh`/`scp`. Add to `D:\BioHack\.claude\settings.local.json` (local to this PC, not committed):

```json
{
  "permissions": {
    "allow": [
      "Bash(ssh nebius:*)",
      "Bash(ssh -o BatchMode=yes nebius:*)",
      "Bash(scp:*)"
    ]
  }
}
```

If the file already exists, merge the `allow` entries into it rather than replacing it.

### 1.5 Cost control

The VM is billed by the hour. **Stop it in the console when the work is done.** Claude never stops or deletes it.

## Part 2. Switching Claude account

1. In Claude Code, run `/logout`, then `/login` with the other account.
2. **Helical** (only if the task uses the Helical MCP platform, not needed for local GPU work): `/mcp` → `plugin:helical-platform:helical` → **Authenticate**. Use the Helical account that holds the credits and the fine-tuned model `gf12L_IBD_withinCD_fibromacro_4class`.
3. Open a **new conversation** and send the launch line at the top of this file.

Nothing else moves. The key, the SSH alias, the repo, this file and `NEBIUS_PROGRESS.md` all live on this PC.

## Part 3. Instructions for the Claude session

### 3.1 Read first

1. This file, entirely.
2. `NEBIUS_PROGRESS.md` at the repo root, if it exists. **If it exists, you are resuming:** skip what is done, continue from its "Next action", and never re-run a finished job.
3. `.claude/CLAUDE.md`: code style and environment.
4. `prompts/ranking_v2_pipeline.md`: the seven-question design, scoring constraints and design rules (binding).
5. `out/DataAnalysis/README.md`: binding EDA findings (donor-level stats, within-Crohn's contrast, ambient RNA, QC).

### 3.2 Check the connection

```
ssh -o BatchMode=yes -o ConnectTimeout=15 nebius "nvidia-smi && df -h ~ && free -g"
```

- **If it fails:** stop and write the exact error in `NEBIUS_PROGRESS.md`. Do not try other hosts or keys.
- **Always pass `-o BatchMode=yes` to `ssh` and `scp`,** so no command can hang on a prompt.

### 3.3 Environment on the VM (only if `~/miniconda3/envs/helical` is missing)

```
ssh nebius 'bash -s' <<'EOF'
set -e
cd ~
[ -d miniconda3 ] || { wget -q https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O mc.sh && bash mc.sh -b -p ~/miniconda3; }
source ~/miniconda3/bin/activate
conda create -y -n helical python=3.11
conda activate helical
pip install torch --index-url https://download.pytorch.org/whl/cu124
pip install helical scanpy anndata pandas pyarrow
python -c "import torch; print(torch.cuda.is_available(), torch.cuda.get_device_name(0))"
EOF
```

- **CUDA version:** pick the PyTorch CUDA wheel (`cu124`, `cu128`…) that the `nvidia-smi` CUDA version supports.
- **If `torch.cuda.is_available()` is False,** fix it before running anything else.
- **Prefix for later commands:** `source ~/miniconda3/bin/activate helical &&`.

### 3.4 Layout and data

| Where | What |
|---|---|
| repo `src/gpu/` (local, versioned) | all code for the VM: numbered scripts, minimal comments |
| VM `~/work/` | copy of `src/gpu/`, refreshed with `scp -r src/gpu nebius:~/work/` |
| VM `~/data/` | input data, read-only copies |
| VM `~/out/` | job outputs and logs |
| repo `out/NebiusGPU/` (git-ignored) | results copied back |

**Data rules:**
- **Copy only what the task needs.** Usually `out/DataAnalysis/data/focus_subset.h5ad` (raw counts in `layers['counts']`, Ensembl IDs in `var['gene_ids']`), `q3_substates.parquet`, `out/Ranking/pseudobulk/*.csv`, or `out/RankingV2/helical/screen_input.h5ad`.
- **The raw atlas `IBDverse_TI_atlas_300k_cells.h5ad` (2.1 GB) is never modified.** Copy it only if the task truly needs non-focus cells, and open it with `backed="r"`.
- **Never copy credentials,** `.env` files or `.claude/` to the VM.

### 3.5 Running jobs

- **Long jobs:** run detached, each with its own log:
  ```
  ssh nebius "cd ~/work && source ~/miniconda3/bin/activate helical && nohup python gpu/NN_name.py > ~/out/NN_name.log 2>&1 & echo \$!"
  ```
- **Record the PID and the start time** in `NEBIUS_PROGRESS.md` immediately.
- **Monitor:** `ssh nebius "tail -n 20 ~/out/NN_name.log; nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv"`. Use the Monitor tool with an until-loop rather than repeated sleeps.
- **Bring results back:**
  ```
  scp -o BatchMode=yes -r nebius:~/out/<files> out/NebiusGPU/
  ```
- **Before every job:**
  - seed 0;
  - write the device (`cuda`) and the batch size to the log;
  - on an out-of-memory error, halve the batch size once, then stop and record.

### 3.6 Science rules (from the EDA and the spec)

- **Donor is the unit:** split train and test by donor, and average per donor before averaging across donors.
- **Confound:** Healthy vs Crohn's mirrors sample series (Cramér's V 0.94), so every model result must also hold for **CD_uninflamed vs CD_inflamed**. A model that separates only Healthy vs inflamed has learned the series; report it.
- **QC:** keep cells with `n_genes_by_counts >= 200` and `pct_counts_mt <= 25`. Drop donors `IBDverse-1-A98723092B1FB1` and `IBDverse-1-8D29C5BD7C12C7`, and `contam:`/`lowQ:` sub-clusters.
- **Known targets** (TNF, JAK1, OSMR, IL23A, IL1B, TNFSF15…) are **reported as controls, never used to choose a model, a setting or a threshold.**
- **Knockout screens:** candidates come from a generic, written rule; use expression-matched null genes; flag low-power genes (< 10 expressing cells).

### 3.7 Never

- Stop, delete or resize the VM, or touch other Nebius resources.
- Push to `main` or to a teammate's branch.
- Submit anything to the hackathon.
- Invent a number. Write `[TBD]` when a value is missing.

### 3.8 Progress file: `NEBIUS_PROGRESS.md` (repo root, kept current)

```
| Step | Status | Started | Output / notes |
Jobs: PID, command, log path, start time
Key numbers
Next action: <exact command or step>
```

- **Update it before and after every step.**
- **Commit it with the code after each finished step,** on the current branch (not `main`). Push only if the user asked for pushes in this session.

## Part 4. Task for this run

The launch line gives the task. If it does not, use the first item below that the user confirms:

1. **Clean held-out test of the within-Crohn's fine-tuned model.** Train-donor centroids or a classifier, evaluated on unseen donors for inflamed vs uninflamed. Report it next to zero-shot Geneformer and scGPT.
2. **Wider knockout screen.** All candidates from the Q3 rule in `prompts/ranking_v2_pipeline.md`, both compartments, more cells per gene, Geneformer **and** scGPT, consensus z against nulls. Output `out/NebiusGPU/ko_scores.csv` (`gene, cell_type, model, ko_z, low_power, n_cells, n_donors`).
3. **Gene embeddings** from the foundation models, for the Q6 diversity step.

**Note on models:** the fine-tuned model from the Helical platform lives on the Helical account, not on the VM. On the VM, use the `helical` package's public checkpoints, or fine-tune again locally with the same settings (CD_uninflamed vs CD_inflamed, 4 classes fibro/macro × uninflamed/inflamed, 2 epochs, lr 1e-4, batch 16, 2 trainable layers, weight decay 0.01, seed 42).
