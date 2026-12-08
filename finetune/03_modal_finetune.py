#!/usr/bin/env python3
"""03 - Modal app for the ZIKV Protenix fine-tune.

Usage:
    modal run 03_modal_finetune.py::smoke               # 50 steps, reports s/step and peak memory
    modal run 03_modal_finetune.py::train --fold 0
    modal run 03_modal_finetune.py::train --fold 1

Data (bioassembly pickles, indices CSV, MSAs, CCD cache, base checkpoint) must already be in the
`zikv-protenix` volume - upload with `modal volume put zikv-protenix <local> <remote>`.
Costed at ~4.8 s/step on A100-80GB; the smoke test exists to replace that estimate with a measurement.
"""
import modal

GPU   = "A100-80GB"
STEPS = 4000
BASE  = "protenix_base_20250630_v1.0.0"

image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "wget", "kalign", "hmmer")
    .pip_install("protenix==2.0.0")
)
vol = modal.Volume.from_name("zikv-protenix", create_if_missing=True)
app = modal.App("zikv-protenix-finetune", image=image)

ROOT = "/data"
COMMON = dict(volumes={ROOT: vol}, gpu=GPU, timeout=60 * 60 * 10)


def _cmd(fold: int, steps: int, run_name: str):
    """Training command. The dataset name must match the entry registered in the Protenix data
    config for our bioassembly dir (README gap 1) - verify during the smoke test."""
    ds = "zikv_protease"
    return [
        "python3", "/root/Protenix/runner/train.py",
        "--model_name", BASE,
        "--run_name", run_name,
        "--seed", "42",
        "--base_dir", f"{ROOT}/output",
        "--dtype", "bf16",
        "--use_wandb", "false",
        "--diffusion_batch_size", "48",
        "--train_crop_size", "384",          # no-op: our systems are ~250 tokens
        "--max_steps", str(steps),
        "--warmup_steps", "100",
        "--lr", "2e-4",                      # demo uses 1e-3; too hot for 140 near-identical complexes
        "--ema_decay", "0.999",
        "--eval_interval", "250",
        "--checkpoint_interval", "250",
        "--log_interval", "25",
        "--model.N_cycle", "4",
        "--sample_diffusion.N_step", "20",
        "--load_checkpoint_path", f"{ROOT}/checkpoint/{BASE}.pt",
        "--load_ema_checkpoint_path", f"{ROOT}/checkpoint/{BASE}.pt",
        "--data.train_sets", ds,
        f"--data.{ds}.base_info.pdb_list", f"{ROOT}/folds/fold{fold}_train_pdbs.txt",
    ]


def _run(cmd):
    import subprocess, time, torch
    t0 = time.time()
    subprocess.run(cmd, check=True, cwd="/root/Protenix",
                   env={"PROTENIX_ROOT_DIR": ROOT, "PYTHONPATH": "/root/Protenix", "PATH": "/usr/bin:/bin:/usr/local/bin"})
    peak = torch.cuda.max_memory_allocated() / 2**30
    return time.time() - t0, peak


@app.function(**COMMON)
def smoke():
    """50 steps. Replaces the extrapolated 4.8 s/step and ~20 GB with measurements."""
    el, peak = _run(_cmd(fold=0, steps=50, run_name="smoke"))
    print(f"SMOKE: {el:.0f}s wall for 50 steps = {el/50:.2f} s/step | peak {peak:.1f} GiB")
    print(f"projected {STEPS} steps x 2 folds = {2*STEPS*el/50/3600:.1f} GPU-h")
    vol.commit()


@app.function(**COMMON)
def train(fold: int = 0):
    el, peak = _run(_cmd(fold, STEPS, f"zikv_ft_fold{fold}"))
    print(f"fold {fold}: {el/3600:.2f} GPU-h | {el/STEPS:.2f} s/step | peak {peak:.1f} GiB")
    vol.commit()
