#!/usr/bin/env python3
"""
train_cnn_m_force_v2.py

Train the 1D CNN that predicts m_force (m_stress) one step ahead, with three
changes aimed at accurate free-running (long-horizon) prediction:

  1. Rollout curriculum: training rolls the model out over progressively
     longer horizons (default 3 -> 10 -> 30 -> 100 -> 300 steps). Each stage
     starts from the best weights so far. Gradients are clipped.
  2. Model selection by free-running error: after every epoch the model is run
     freely through the validation data (seeded with two actual values at the
     start of each run, then fed its own predictions) and the weights with
     the lowest free-running RMSE are kept.
  3. Input-noise injection: during training, Gaussian noise is added to the
     past forces given to the model, so it learns to correct small errors
     instead of amplifying them.

The model and its ONNX interface are unchanged from train_cnn_m_force.py:

One model step predicts m_force at i+1 from a window of two time points:
    position 0:  covariates at i,    m_force at i-1
    position 1:  covariates at i+1,  m_force at i
    covariates = m_length, hs_pCa, a_k_on, m_kinetics_1_1_1_1

ONNX input N x 10, in this column order:
    [m_length(i),   hs_pCa(i),   a_k_on(i),   m_kinetics_1_1_1_1(i),   m_force(i-1),
     m_length(i+1), hs_pCa(i+1), a_k_on(i+1), m_kinetics_1_1_1_1(i+1), m_force(i)]
output N x 1 = m_force(i+1). Raw (unscaled) values in and out.

Data split (by rows, chronological): the last 20% is the test set, the 10%
before it is validation, and the rest is training.

Time gaps: long gaps (> 5 missing steps) separate runs. In free-running
evaluation, short gaps (a few missing rows) are bridged by linear
interpolation of the covariates; training windows never cross a gap.

Usage:
    python train_cnn_m_force_v2.py clean_m.txt
    python train_cnn_m_force_v2.py clean_m.txt --init cnn_m_force.pt --stages 10,30,100,300

Requirements: numpy, pandas, torch; onnx (+ onnxscript for newer PyTorch)
and onnxruntime for the ONNX export/check.
"""

import argparse
import json
import sys
import time as clock

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

COVARIATES = ["m_length", "hs_pCa", "a_k_on", "m_kinetics_1_1_1_1"]
N_COV = len(COVARIATES)
N_CH = N_COV + 1            # channels per time point: 4 covariates + lagged force
WINDOW = 2                  # time points per model step
MAX_FILL = 5                # gaps of up to this many missing rows are bridged
BLOWUP = 10.0               # free-run predictions are clipped to +/- BLOWUP * max|F|


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load(path, target):
    df = pd.read_csv(path, sep="\t")
    if target not in df.columns and "m_stress" in df.columns:
        print(f"Column '{target}' not found; using 'm_stress' as the force column")
        target = "m_stress"
    missing = [c for c in COVARIATES + [target, "time"] if c not in df.columns]
    if missing:
        sys.exit(f"Missing columns: {missing}. Available: {list(df.columns)}")
    cov = df[COVARIATES].to_numpy(np.float64)
    force = df[target].to_numpy(np.float64)
    time = df["time"].to_numpy(np.float64)
    if np.isnan(cov).any() or np.isnan(force).any():
        sys.exit("The data contain NaNs; please remove or fill them first.")
    return cov, force, time, target


def step_ok(time):
    """ok[k] is True if row k -> k+1 is exactly one time step."""
    dt = np.diff(time)
    step = np.median(dt)
    return np.abs(dt - step) < 1e-6 * max(1.0, abs(step)) + 1e-12, step


def valid_starts(ok, lo, hi, span):
    """First rows s in [lo, hi) such that rows s..s+span-1 lie in [lo, hi) with no gaps."""
    if hi - lo < span:
        return np.empty(0, np.int64)
    win = np.lib.stride_tricks.sliding_window_view(ok[lo:hi - 1], span - 1).all(axis=1)
    return np.flatnonzero(win).astype(np.int64) + lo


def free_run_segments(time, cov, step, lo, hi):
    """
    Split rows [lo, hi) into runs at long gaps and put each run on a uniform
    time grid, filling short gaps by linear interpolation of the covariates.
    Returns a list of (grid_cov (L, 4), grid_row (L,)), grid_row = -1 at filled rows.
    """
    t = time[lo:hi]
    breaks = np.flatnonzero(np.diff(t) > (MAX_FILL + 0.5) * step) + 1
    edges = np.concatenate([[0], breaks, [len(t)]]) + lo
    segs = []
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a < 3:
            continue
        k = np.rint((time[a:b] - time[a]) / step).astype(int)
        grid_t = time[a] + step * np.arange(k[-1] + 1)
        g_cov = np.column_stack([np.interp(grid_t, time[a:b], cov[a:b, c]) for c in range(N_COV)])
        g_row = np.full(len(grid_t), -1)
        g_row[k] = np.arange(a, b)
        segs.append((g_cov.astype(np.float32), g_row))
    return segs


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
class ForceCNN(nn.Module):
    """
    One prediction step. Input (N, 10) raw values; output (N, 1) raw m_force at i+1.
    Internally: standardize -> (N, 5 channels, 2 time points) -> Conv1d stack
    -> dense head -> standardized change, added back to F(i).
    """

    def __init__(self, ch_mean, ch_std, delta_std, n_filters=32, n_hidden=64):
        super().__init__()
        self.register_buffer("ch_mean", torch.as_tensor(ch_mean, dtype=torch.float32).view(1, N_CH, 1))
        self.register_buffer("ch_std", torch.as_tensor(ch_std, dtype=torch.float32).view(1, N_CH, 1))
        self.register_buffer("delta_std", torch.tensor(float(delta_std), dtype=torch.float32))

        self.features = nn.Sequential(
            nn.Conv1d(N_CH, n_filters, kernel_size=2, padding=1),   # length 2 -> 3
            nn.ReLU(),
            nn.Conv1d(n_filters, n_filters, kernel_size=2),         # length 3 -> 2
            nn.ReLU(),
        )
        self.head = nn.Sequential(
            nn.Flatten(),
            nn.Linear(n_filters * WINDOW, n_hidden),
            nn.ReLU(),
            nn.Linear(n_hidden, 1),
        )

    def forward(self, x):                                   # x: (N, 10)
        seq = x.view(-1, WINDOW, N_CH).transpose(1, 2)      # (N, 5, 2): channels x time
        last_force = seq[:, N_COV, WINDOW - 1:WINDOW]       # F(i), shape (N, 1)
        z = (seq - self.ch_mean) / self.ch_std
        delta = self.head(self.features(z))
        return last_force + delta * self.delta_std


def step_input(cov_a, f_a, cov_b, f_b):
    return torch.cat([cov_a, f_a.unsqueeze(1), cov_b, f_b.unsqueeze(1)], dim=1)


def rollout(model, cov_seq, force_seq, n_steps, noise_std=0.0):
    """
    cov_seq (B, n_steps+2, 4), force_seq (B, n_steps+2) for rows i-1 .. i+n_steps.
    Seeds with the true F(i-1), F(i); then feeds predictions back.
    Returns predictions (B, n_steps) for rows i+1 .. i+n_steps.
    If noise_std > 0, Gaussian noise is added to the two force inputs of every step.
    """
    f_prev2, f_prev1 = force_seq[:, 0], force_seq[:, 1]
    preds = []
    for k in range(n_steps):
        if noise_std > 0:
            a = f_prev2 + noise_std * torch.randn_like(f_prev2)
            b = f_prev1 + noise_std * torch.randn_like(f_prev1)
        else:
            a, b = f_prev2, f_prev1
        p = model(step_input(cov_seq[:, k], a, cov_seq[:, k + 1], b)).squeeze(1)
        preds.append(p)
        f_prev2, f_prev1 = f_prev1, p
    return torch.stack(preds, dim=1)


@torch.no_grad()
def free_run(model, segs, force):
    """
    Free-running prediction over each segment (all segments stepped together).
    Returns a list of predicted force arrays on each segment's grid.
    """
    model.eval()
    lengths = np.array([len(g) for g, _ in segs])
    n_max, n_seg = lengths.max(), len(segs)
    G = torch.zeros(n_seg, n_max, N_COV)
    P = torch.full((n_seg, n_max), float("nan"))
    for s, (g_cov, g_row) in enumerate(segs):
        G[s, :len(g_cov)] = torch.from_numpy(g_cov)
        P[s, 0], P[s, 1] = float(force[g_row[0]]), float(force[g_row[1]])
    clip = BLOWUP * float(np.max(np.abs(force)))
    lengths_t = torch.from_numpy(lengths)
    for k in range(1, n_max - 1):
        act = torch.nonzero(k + 1 < lengths_t).squeeze(1)
        x = step_input(G[act, k], P[act, k - 1], G[act, k + 1], P[act, k])
        P[act, k + 1] = model(x).squeeze(1).clamp(-clip, clip)   # clip so a blow-up stays finite
    return [P[s, :lengths[s]].numpy() for s in range(n_seg)]


def free_run_error(model, segs, force):
    """RMSE of the free-running prediction at real (non-filled, non-seed) rows."""
    preds = free_run(model, segs, force)
    err = []
    for p, (_, g_row) in zip(preds, segs):
        keep = g_row >= 0
        keep[:2] = False
        err.append(p[keep] - force[g_row[keep]])
    err = np.concatenate(err)
    return float(np.sqrt(np.mean(err ** 2))), preds


# ---------------------------------------------------------------------------
# Training
# ---------------------------------------------------------------------------
def train_stage(model, n_steps, starts, cov_t, force_t, val_segs, force, f_std, args, best):
    """One curriculum stage with rollout length n_steps. Returns the updated global best."""
    span = n_steps + 2
    offsets = torch.arange(span)
    n_per_epoch = max(args.batch, min(len(starts), args.steps_per_epoch // n_steps))
    opt = torch.optim.Adam(model.parameters(), lr=args.lr if n_steps <= 3 else args.lr * args.stage_lr)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, factor=0.5, patience=max(1, args.patience // 3))
    noise_std = args.noise * f_std
    starts_t = torch.from_numpy(starts)

    print(f"\nStage: rollout {n_steps} steps, {len(starts)} windows, "
          f"{n_per_epoch} windows/epoch, lr {opt.param_groups[0]['lr']:.1e}", flush=True)
    stage_best, wait = np.inf, 0
    for epoch in range(1, args.epochs_per_stage + 1):
        t0 = clock.time()
        model.train()
        pick = starts_t[torch.randperm(len(starts_t))[:n_per_epoch]]
        total, n_done = 0.0, 0
        for k in range(0, len(pick), args.batch):
            idx = pick[k:k + args.batch, None] + offsets[None, :]        # (B, span) row indices
            c, f = cov_t[idx], force_t[idx]
            pred = rollout(model, c, f, n_steps, noise_std)
            loss = torch.mean(((pred - f[:, 2:]) / f_std) ** 2)
            if not torch.isfinite(loss):
                continue                                                  # skip a blown-up batch
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), args.clip)
            opt.step()
            total += loss.item() * len(idx)
            n_done += len(idx)

        val_rmse, _ = free_run_error(model, val_segs, force)
        sched.step(val_rmse)
        if val_rmse < best["rmse"]:
            best.update(rmse=val_rmse, stage=n_steps, epoch=epoch,
                        state={k: v.clone() for k, v in model.state_dict().items()})
        if val_rmse < stage_best - 1e-6:
            stage_best, wait = val_rmse, 0
        else:
            wait += 1

        print(f"  epoch {epoch:3d}  train loss {total / max(n_done, 1):.5f}  "
              f"val free-run RMSE {val_rmse:9.2f}  (best {best['rmse']:.2f})  "
              f"lr {opt.param_groups[0]['lr']:.1e}  {clock.time() - t0:.1f}s", flush=True)
        if wait >= args.patience:
            print(f"  stage stopped early at epoch {epoch}")
            break

    model.load_state_dict(best["state"])       # next stage starts from the best so far
    return best


# ---------------------------------------------------------------------------
# ONNX export
# ---------------------------------------------------------------------------
def export_onnx(model, path, max_ir=9):
    import onnx

    model.eval()
    dummy = torch.zeros(4, WINDOW * N_CH)
    kwargs = dict(input_names=["input"], output_names=["output"])
    try:
        torch.onnx.export(model, (dummy,), path, opset_version=17, dynamo=False,
                          dynamic_axes={"input": {0: "BatchSize"}, "output": {0: "BatchSize"}}, **kwargs)
    except Exception as e1:
        print(f"  classic exporter unavailable ({type(e1).__name__}); using dynamo exporter")
        batch = torch.export.Dim("BatchSize", min=1)
        torch.onnx.export(model, (dummy,), path, opset_version=18, dynamo=True,
                          dynamic_shapes={"x": {0: batch}}, external_data=False, **kwargs)
    m = onnx.load(path)
    if m.ir_version > max_ir:
        m.ir_version = max_ir
    onnx.checker.check_model(m)
    onnx.save(m, path)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", help="tab-delimited file with a header row")
    ap.add_argument("--target", default="m_force", help="force column to predict")
    ap.add_argument("--out", default="cnn_m_force_v2", help="output name prefix")
    ap.add_argument("--init", help="start from the weights in this .pt file (from either training script)")
    ap.add_argument("--stages", default="3,10,30,100,300", help="rollout lengths, comma separated")
    ap.add_argument("--epochs-per-stage", type=int, default=40)
    ap.add_argument("--patience", type=int, default=10, help="epochs without improvement before a stage ends")
    ap.add_argument("--steps-per-epoch", type=int, default=300_000,
                    help="windows x rollout steps per epoch (keeps epoch time similar across stages)")
    ap.add_argument("--batch", type=int, default=256)
    ap.add_argument("--lr", type=float, default=1e-3, help="learning rate for the 3-step stage")
    ap.add_argument("--stage-lr", type=float, default=0.3, help="lr multiplier for the longer stages")
    ap.add_argument("--clip", type=float, default=1.0, help="gradient-norm clip")
    ap.add_argument("--noise", type=float, default=0.02, help="input-force noise, fraction of the force std")
    ap.add_argument("--test-fraction", type=float, default=0.2)
    ap.add_argument("--val-fraction", type=float, default=0.1, help="fraction of all rows, before the test set")
    ap.add_argument("--filters", type=int, default=32)
    ap.add_argument("--hidden", type=int, default=64)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-onnx", action="store_true")
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    cov, force, time, target = load(args.data, args.target)
    ok, step = step_ok(time)
    n = len(force)

    # Chronological split by rows
    r_te = int(round(n * (1 - args.test_fraction)))
    r_va = int(round(n * (1 - args.test_fraction - args.val_fraction)))
    print(f"{n} rows: train 0-{r_va - 1}, validation {r_va}-{r_te - 1}, test {r_te}-{n - 1}")

    val_segs = free_run_segments(time, cov, step, r_va, r_te)
    test_segs = free_run_segments(time, cov, step, r_te, n)
    print(f"free-running segments: validation {len(val_segs)}, test {len(test_segs)}")

    # Scaling constants from training rows (unchanged if starting from --init)
    tr_ok = ok[:r_va - 1]
    ch = np.column_stack([cov[:r_va], force[:r_va]])
    ch_mean, ch_std = ch.mean(axis=0), ch.std(axis=0)
    ch_std[ch_std == 0] = 1.0
    delta_std = float(np.std(np.diff(force[:r_va])[tr_ok])) or 1.0

    model = ForceCNN(ch_mean, ch_std, delta_std, args.filters, args.hidden)
    if args.init:
        ckpt = torch.load(args.init, map_location="cpu")
        model = ForceCNN(ch_mean, ch_std, delta_std, ckpt.get("filters", args.filters),
                         ckpt.get("hidden", args.hidden))
        model.load_state_dict(ckpt["state_dict"])
        print(f"initialized from {args.init}")
    f_std = float(model.ch_std.view(-1)[-1])
    print(f"model parameters: {sum(p.numel() for p in model.parameters())}")

    cov_t = torch.from_numpy(cov.astype(np.float32))
    force_t = torch.from_numpy(force.astype(np.float32))

    rmse0, _ = free_run_error(model, val_segs, force)
    print(f"validation free-run RMSE before training: {rmse0:.2f}")
    best = {"rmse": rmse0, "stage": 0, "epoch": 0,
            "state": {k: v.clone() for k, v in model.state_dict().items()}}

    for n_steps in [int(s) for s in args.stages.split(",")]:
        starts = valid_starts(ok, 0, r_va, n_steps + 2)
        best = train_stage(model, n_steps, starts, cov_t, force_t, val_segs, force, f_std, args, best)

    model.load_state_dict(best["state"])
    print(f"\nBest model: rollout stage {best['stage']}, epoch {best['epoch']}, "
          f"validation free-run RMSE {best['rmse']:.2f}")

    # ---- Evaluation -------------------------------------------------------
    print("\nFree-running evaluation (seeded at the start of each run, then fed back):")
    for name, segs in (("validation", val_segs), ("test", test_segs)):
        rmse, _ = free_run_error(model, segs, force)
        rows = np.concatenate([g_row[2:][g_row[2:] >= 0] for _, g_row in segs])
        sd = force[rows].std()
        print(f"  {name:10s} RMSE {rmse:9.2f}   R^2 {1 - rmse ** 2 / sd ** 2:7.4f}")

    print("\nShort-horizon check on test windows (true seed, then fed back):")
    for n_steps in (1, 3, 10, 100):
        starts = valid_starts(ok, r_te, n, n_steps + 2)
        idx = torch.from_numpy(starts)[:, None] + torch.arange(n_steps + 2)[None, :]
        with torch.no_grad():
            model.eval()
            p = rollout(model, cov_t[idx], force_t[idx], n_steps)[:, -1].numpy()
        y = force[starts + n_steps + 1]
        rmse = np.sqrt(np.mean((p - y) ** 2))
        print(f"  {n_steps:4d} steps ahead: RMSE {rmse:9.2f}")

    # ---- Save ------------------------------------------------------------
    torch.save({"state_dict": model.state_dict(), "filters": args.filters, "hidden": args.hidden},
               f"{args.out}.pt")
    info = {
        "input_order": [f"{c}(i)" for c in COVARIATES] + [f"{target}(i-1)"]
                       + [f"{c}(i+1)" for c in COVARIATES] + [f"{target}(i)"],
        "output": f"{target}(i+1)",
        "rollout_stages": [int(s) for s in args.stages.split(",")],
        "best_stage": best["stage"],
        "validation_free_run_rmse": best["rmse"],
    }
    with open(f"{args.out}.json", "w") as fh:
        json.dump(info, fh, indent=2)
    print(f"\nSaved {args.out}.pt and {args.out}.json")

    if not args.no_onnx:
        path = f"{args.out}.onnx"
        export_onnx(model, path)
        print(f"Saved {path}")
        try:
            import onnxruntime as ort
            sess = ort.InferenceSession(path, providers=["CPUExecutionProvider"])
            x = np.column_stack([cov[r_te:r_te + 1000], force[r_te - 1:r_te + 999],
                                 cov[r_te + 1:r_te + 1001], force[r_te:r_te + 1000]]).astype(np.float32)
            with torch.no_grad():
                ref = model(torch.from_numpy(x)).numpy()
            diff = np.max(np.abs(sess.run(None, {"input": x})[0] - ref))
            print(f"ONNX Runtime check: max |difference| vs PyTorch = {diff:.3g}")
        except ImportError:
            print("onnxruntime not installed; skipped ONNX check")


if __name__ == "__main__":
    main()
