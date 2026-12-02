#!/usr/bin/env python3
"""
train_cnn_m_force.py

Train a 1D CNN that predicts m_force one step ahead, trained with a 3-step
rollout, and export it to ONNX.

One model step predicts m_force at i+1 from a window of two time points:

    position 0:  covariates at i,    m_force at i-1
    position 1:  covariates at i+1,  m_force at i

    covariates = m_length, hs_pCa, a_k_on, m_kinetics_1_1_1_1

Rollout (training and evaluation), for each sample:
    step 1: true F(i-1), true F(i)  + cov(i),   cov(i+1) -> F^(i+1)
    step 2: true F(i),   F^(i+1)    + cov(i+1), cov(i+2) -> F^(i+2)
    step 3: F^(i+1),     F^(i+2)    + cov(i+2), cov(i+3) -> F^(i+3)
so the prediction at i+3 is based only on the predicted forces at i+1 and i+2.
The loss is the mean squared (scaled) error over all three predictions.

Exported ONNX model (one step), input N x 10 in this column order:
    [m_length(i),   hs_pCa(i),   a_k_on(i),   m_kinetics_1_1_1_1(i),   m_force(i-1),
     m_length(i+1), hs_pCa(i+1), a_k_on(i+1), m_kinetics_1_1_1_1(i+1), m_force(i)]
output N x 1 = m_force(i+1). Raw (unscaled) values in and out; scaling is
inside the model.

The force column is set with --target (default m_force). If that column is
missing and the file has m_stress instead, m_stress is used.

Usage:
    python train_cnn_m_force.py clean_m.txt
    python train_cnn_m_force.py clean_m.txt --epochs 500 --out cnn_m_force

Requirements: numpy, pandas, torch; onnx (+ onnxscript for newer PyTorch)
and onnxruntime for the ONNX export/check.
"""

import argparse
import json
import sys

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

COVARIATES = ["m_length", "hs_pCa", "a_k_on", "m_kinetics_1_1_1_1"]
N_COV = len(COVARIATES)
N_CH = N_COV + 1            # channels per time point: 4 covariates + lagged force
WINDOW = 2                  # time points per model step
ROLLOUT = 3                 # predictions at i+1, i+2, i+3
SPAN = ROLLOUT + 2          # rows needed per sample: i-1 .. i+3


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load(path, target):
    df = pd.read_csv(path, sep="\t")
    if target not in df.columns and "m_stress" in df.columns:
        print(f"Column '{target}' not found; using 'm_stress' as the force column")
        target = "m_stress"
    missing = [c for c in COVARIATES + [target] if c not in df.columns]
    if missing:
        sys.exit(f"Missing columns: {missing}. Available: {list(df.columns)}")
    cov = df[COVARIATES].to_numpy(np.float64)
    force = df[target].to_numpy(np.float64)
    time = df["time"].to_numpy(np.float64) if "time" in df.columns else None
    return cov, force, time, target


def valid_starts(n_rows, time, cov, force):
    """First rows s (= i-1) whose rows s..s+4 are consecutive time steps with no NaNs."""
    ok_row = ~(np.isnan(cov).any(axis=1) | np.isnan(force))
    if time is not None:
        dt = np.diff(time)
        step = np.median(dt)
        ok_step = np.abs(dt - step) < 1e-6 * max(1.0, abs(step)) + 1e-12   # dt[k]: row k -> k+1
    else:
        ok_step = np.ones(n_rows - 1, bool)

    # Vectorized: a window is valid if all SPAN rows and SPAN-1 steps are OK
    row_ok = np.lib.stride_tricks.sliding_window_view(ok_row, SPAN).all(axis=1)
    step_ok = np.lib.stride_tricks.sliding_window_view(ok_step, SPAN - 1).all(axis=1)
    return np.flatnonzero(row_ok & step_ok).astype(np.int64)


def make_samples(starts, cov, force):
    """
    cov_seq  : (S, 5, 4)  covariates at rows i-1 .. i+3 (row i-1 itself is unused)
    force_seq: (S, 5)     m_force at rows i-1 .. i+3 (i-1, i are model inputs;
                          i+1 .. i+3 are the loss targets)
    """
    idx = starts[:, None] + np.arange(SPAN)[None, :]
    return cov[idx].astype(np.float32), force[idx].astype(np.float32)


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
class ForceCNN(nn.Module):
    """
    One prediction step. Input (N, 10) raw values in the column order given in
    the module docstring; output (N, 1) raw m_force at i+1.

    Internally: standardize -> reshape to (N, 5 channels, 2 time points) ->
    Conv1d stack -> dense head. The network predicts the change
    F(i+1) - F(i) in standardized units, which is added back to F(i).
    """

    def __init__(self, ch_mean, ch_std, delta_std, n_filters=32, n_hidden=64):
        super().__init__()
        # Scaling constants stored in the model (exported to ONNX with it)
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
        delta = self.head(self.features(z))                  # standardized change
        return last_force + delta * self.delta_std


def step_input(cov_a, f_a, cov_b, f_b):
    """Build the (N, 10) input from covariates (N,4) and forces (N,) at two time points."""
    return torch.cat([cov_a, f_a.unsqueeze(1), cov_b, f_b.unsqueeze(1)], dim=1)


def rollout(model, cov_seq, force_seq):
    """
    cov_seq (N, 5, 4), force_seq (N, 5) for rows i-1 .. i+3
    -> predictions (N, 3) for i+1, i+2, i+3.
    Only force_seq[:, 0] and force_seq[:, 1] (true F(i-1), F(i)) are used;
    after that the model's own predictions are fed back in.
    """
    f_prev2, f_prev1 = force_seq[:, 0], force_seq[:, 1]
    preds = []
    for k in range(ROLLOUT):                   # predicts row i+1+k (column k+2)
        x = step_input(cov_seq[:, k + 1], f_prev2, cov_seq[:, k + 2], f_prev1)
        p = model(x).squeeze(1)
        preds.append(p)
        f_prev2, f_prev1 = f_prev1, p
    return torch.stack(preds, dim=1)


# ---------------------------------------------------------------------------
# Training / evaluation
# ---------------------------------------------------------------------------
def metrics(y, p):
    r = y - p
    rmse = float(np.sqrt(np.mean(r ** 2)))
    r2 = float(1 - np.sum(r ** 2) / np.sum((y - y.mean()) ** 2))
    return rmse, r2


@torch.no_grad()
def predict_rollout(model, cov_seq, force_seq, batch=8192):
    model.eval()
    out = [rollout(model, torch.from_numpy(cov_seq[k:k + batch]), torch.from_numpy(force_seq[k:k + batch]))
           for k in range(0, len(cov_seq), batch)]
    return torch.cat(out).numpy()


def train(model, tr, va, f_std, epochs, batch, lr, patience, seed):
    torch.manual_seed(seed)
    opt = torch.optim.Adam(model.parameters(), lr=lr)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, factor=0.5, patience=max(1, patience // 3))

    cov_tr, f_tr = map(torch.from_numpy, tr)
    cov_va, f_va = map(torch.from_numpy, va)
    n = len(f_tr)

    def loss_fn(pred, true):              # loss on every rollout step, F(i+1) .. F(i+3)
        return torch.mean(((pred - true[:, 2:]) / f_std) ** 2)

    best, best_state, wait = np.inf, None, 0
    for epoch in range(1, epochs + 1):
        model.train()
        perm = torch.randperm(n)
        total = 0.0
        for k in range(0, n, batch):
            b = perm[k:k + batch]
            loss = loss_fn(rollout(model, cov_tr[b], f_tr[b]), f_tr[b])
            opt.zero_grad()
            loss.backward()
            opt.step()
            total += loss.item() * len(b)

        model.eval()
        with torch.no_grad():
            val = loss_fn(rollout(model, cov_va, f_va), f_va).item()
        sched.step(val)

        if val < best - 1e-7:
            best, wait = val, 0
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
        else:
            wait += 1

        if epoch == 1 or epoch % 10 == 0:
            print(f"  epoch {epoch:4d}  train {total / n:.6f}  val {val:.6f}  "
                  f"lr {opt.param_groups[0]['lr']:.1e}", flush=True)
        if wait >= patience:
            print(f"  early stop at epoch {epoch} (best val {best:.6f})")
            break

    model.load_state_dict(best_state)
    return model


# ---------------------------------------------------------------------------
# ONNX export
# ---------------------------------------------------------------------------
def export_onnx(model, path, max_ir=9):
    import onnx

    model.eval()
    dummy = torch.zeros(4, WINDOW * N_CH)
    kwargs = dict(input_names=["input"], output_names=["output"])
    try:   # classic exporter
        torch.onnx.export(model, (dummy,), path, opset_version=17, dynamo=False,
                          dynamic_axes={"input": {0: "BatchSize"}, "output": {0: "BatchSize"}}, **kwargs)
    except Exception as e1:   # newer PyTorch: dynamo exporter (needs onnxscript)
        print(f"  classic exporter unavailable ({type(e1).__name__}); using dynamo exporter")
        batch = torch.export.Dim("BatchSize", min=1)
        torch.onnx.export(model, (dummy,), path, opset_version=18, dynamo=True,
                          dynamic_shapes={"x": {0: batch}}, external_data=False, **kwargs)

    # Keep the file loadable by older ONNX Runtime versions (IR version <= 9)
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
    ap.add_argument("--out", default="cnn_m_force", help="output name prefix")
    ap.add_argument("--test-fraction", type=float, default=0.2)
    ap.add_argument("--val-fraction", type=float, default=0.1, help="of the training part, for early stopping")
    ap.add_argument("--epochs", type=int, default=300)
    ap.add_argument("--batch", type=int, default=256)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--patience", type=int, default=30)
    ap.add_argument("--filters", type=int, default=32)
    ap.add_argument("--hidden", type=int, default=64)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-onnx", action="store_true")
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    cov, force, time, target = load(args.data, args.target)
    starts = valid_starts(len(force), time, cov, force)
    print(f"{len(force)} rows, {len(starts)} valid {SPAN}-row windows "
          f"({len(force) - SPAN + 1 - len(starts)} skipped at time gaps/NaNs)")

    # Chronological split; drop SPAN-1 starts at each boundary so that train,
    # validation and test windows never share rows.
    n = len(starts)
    n_test = int(round(n * args.test_fraction))
    n_trv = n - n_test
    n_val = int(round(n_trv * args.val_fraction))
    gap = SPAN - 1
    s_tr = starts[: n_trv - n_val - gap]
    s_va = starts[n_trv - n_val: n_trv - gap]
    s_te = starts[n_trv:]
    print(f"windows: train {len(s_tr)}, validation {len(s_va)}, test {len(s_te)} (chronological)")

    tr, va, te = (make_samples(s, cov, force) for s in (s_tr, s_va, s_te))

    # Scaling constants from training rows only
    rows_tr = np.unique(s_tr[:, None] + np.arange(SPAN)[None, :])
    ch = np.column_stack([cov[rows_tr], force[rows_tr]])
    ch_mean, ch_std = ch.mean(axis=0), ch.std(axis=0)
    ch_std[ch_std == 0] = 1.0
    # One-step changes within training windows only (no jumps across time gaps)
    delta_std = float(np.std(np.diff(tr[1], axis=1))) or 1.0
    f_std = float(ch_std[-1])

    model = ForceCNN(ch_mean, ch_std, delta_std, args.filters, args.hidden)
    print(f"model parameters: {sum(p.numel() for p in model.parameters())}")
    model = train(model, tr, va, f_std, args.epochs, args.batch, args.lr, args.patience, args.seed)

    # ---- Evaluation -------------------------------------------------------
    print("\nRollout evaluation (inputs: true F(i-1), F(i); predictions fed back):")
    print(f"  {'set':5s} {'step':6s} {'RMSE':>12s} {'R^2':>8s}   baseline RMSE (F = F(i))")
    for name, (c, f) in (("train", tr), ("val", va), ("test", te)):
        p = predict_rollout(model, c, f)
        for k, lbl in enumerate(["i+1", "i+2", "i+3"]):
            rmse, r2 = metrics(f[:, k + 2], p[:, k])
            base, _ = metrics(f[:, k + 2], f[:, 1])
            print(f"  {name:5s} {lbl:6s} {rmse:12.5g} {r2:8.4f}   {base:12.5g}")

    # ---- Save ------------------------------------------------------------
    torch.save({"state_dict": model.state_dict(),
                "filters": args.filters, "hidden": args.hidden}, f"{args.out}.pt")
    info = {
        "input_order": [f"{c}(i)" for c in COVARIATES] + [f"{target}(i-1)"]
                       + [f"{c}(i+1)" for c in COVARIATES] + [f"{target}(i)"],
        "output": f"{target}(i+1)",
        "rollout_steps": ROLLOUT,
    }
    with open(f"{args.out}.json", "w") as fh:
        json.dump(info, fh, indent=2)
    print(f"\nSaved {args.out}.pt and {args.out}.json")

    if not args.no_onnx:
        path = f"{args.out}.onnx"
        export_onnx(model, path)
        print(f"Saved {path}")
        try:   # check ONNX against PyTorch on a full rollout of the test set
            import onnxruntime as ort
            sess = ort.InferenceSession(path, providers=["CPUExecutionProvider"])
            c, f = te
            f2, f1 = f[:, 0], f[:, 1]
            preds = []
            for k in range(ROLLOUT):
                x = np.column_stack([c[:, k + 1], f2, c[:, k + 2], f1]).astype(np.float32)
                p = sess.run(None, {"input": x})[0].ravel()
                preds.append(p)
                f2, f1 = f1, p
            diff = np.max(np.abs(np.column_stack(preds) - predict_rollout(model, c, f)))
            print(f"ONNX Runtime rollout check (test set): max |difference| vs PyTorch = {diff:.3g}")
        except ImportError:
            print("onnxruntime not installed; skipped ONNX check")


if __name__ == "__main__":
    main()
