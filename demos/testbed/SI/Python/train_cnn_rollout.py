#!/usr/bin/env python3
"""
train_cnn_rollout.py

Train a 1D CNN that predicts hs_force one step ahead, trained with a 3-step
rollout loss.

One model step predicts hs_force at t from a window of two time points:

    position 0:  covariates at t-1,  hs_force at t-2
    position 1:  covariates at t,    hs_force at t-1

    covariates = hs_length, hs_pCa, a_k_on, m_kinetics_1_1_1_1

So for a sample starting at row i, step 1 uses covariates at i+1, i+2 and
hs_force at i, i+1 to predict hs_force at i+2.

Rollout (training and evaluation), for each start row i:
    step 1: true F(i),   true F(i+1)   + cov(i+1), cov(i+2) -> F^(i+2)
    step 2: true F(i+1), F^(i+2)       + cov(i+2), cov(i+3) -> F^(i+3)
    step 3: F^(i+2),     F^(i+3)       + cov(i+3), cov(i+4) -> F^(i+4)
The loss is computed only on F^(i+4) against the true F(i+4).

Exported ONNX model (one step), input N x 10 in this column order:
    [hs_length(t-1), hs_pCa(t-1), a_k_on(t-1), m_kinetics_1_1_1_1(t-1), hs_force(t-2),
     hs_length(t),   hs_pCa(t),   a_k_on(t),   m_kinetics_1_1_1_1(t),   hs_force(t-1)]
output N x 1 = hs_force(t). Raw (unscaled) values in and out; scaling is inside
the model. Your C++ code runs the 3-step loop by feeding predictions back in.

Usage:
    python train_cnn_rollout.py clean.txt
    python train_cnn_rollout.py clean.txt --epochs 500 --out cnn_force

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

COVARIATES = ["hs_length", "hs_pCa", "a_k_on", "m_kinetics_1_1_1_1"]
TARGET = "hs_force"
N_COV = len(COVARIATES)
N_CH = N_COV + 1            # channels per time point: 4 covariates + lagged force
WINDOW = 2                  # time points per model step
ROLLOUT = 3                 # predictions i+2, i+3, i+4
SPAN = ROLLOUT + 2          # rows needed per sample: i .. i+4


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load(path):
    df = pd.read_csv(path, sep="\t")
    missing = [c for c in COVARIATES + [TARGET] if c not in df.columns]
    if missing:
        sys.exit(f"Missing columns: {missing}")
    cov = df[COVARIATES].to_numpy(np.float64)
    force = df[TARGET].to_numpy(np.float64)
    time = df["time"].to_numpy(np.float64) if "time" in df.columns else None
    return cov, force, time


def valid_starts(n_rows, time, cov, force):
    """Start rows i whose rows i..i+4 are consecutive time steps with no NaNs."""
    ok_row = ~(np.isnan(cov).any(axis=1) | np.isnan(force))
    if time is not None:
        dt = np.diff(time)
        step = np.median(dt)
        ok_step = np.abs(dt - step) < 1e-6 * max(1.0, abs(step)) + 1e-12   # dt[k]: row k -> k+1
    else:
        ok_step = np.ones(n_rows - 1, bool)

    starts = []
    for i in range(n_rows - SPAN + 1):
        if ok_row[i:i + SPAN].all() and ok_step[i:i + SPAN - 1].all():
            starts.append(i)
    return np.array(starts, dtype=np.int64)


def make_samples(starts, cov, force):
    """
    cov_seq  : (S, 5, 4)  covariates at i .. i+4 (row i itself is unused)
    force_seq: (S, 5)     hs_force at i .. i+4 (only i, i+1 are model inputs;
                          i+4 is the loss target; i+2, i+3 kept for reporting)
    """
    idx = starts[:, None] + np.arange(SPAN)[None, :]
    return cov[idx].astype(np.float32), force[idx].astype(np.float32)


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
class ForceCNN(nn.Module):
    """
    One prediction step. Input (N, 10) raw values in the column order given in
    the module docstring; output (N, 1) raw hs_force at t.

    Internally: standardize -> reshape to (N, 5 channels, 2 time points) ->
    Conv1d stack -> dense head. The network predicts the change
    F(t) - F(t-1) in standardized units, which is added back to F(t-1).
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
        last_force = seq[:, N_COV, WINDOW - 1:WINDOW]       # F(t-1), shape (N, 1)
        z = (seq - self.ch_mean) / self.ch_std
        delta = self.head(self.features(z))                  # standardized change
        return last_force + delta * self.delta_std


def step_input(cov_a, f_a, cov_b, f_b):
    """Build the (N, 10) input from covariates (N,4) and forces (N,) at two time points."""
    return torch.cat([cov_a, f_a.unsqueeze(1), cov_b, f_b.unsqueeze(1)], dim=1)


def rollout(model, cov_seq, force_seq):
    """
    cov_seq (N, 5, 4), force_seq (N, 5) -> predictions (N, 3) for i+2, i+3, i+4.
    Only force_seq[:, 0] and force_seq[:, 1] (true F(i), F(i+1)) are used.
    """
    f_prev2, f_prev1 = force_seq[:, 0], force_seq[:, 1]
    preds = []
    for k in range(ROLLOUT):                   # predicts row i+2+k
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
def predict_rollout(model, cov_seq, force_seq, batch=4096):
    model.eval()
    out = [rollout(model, torch.from_numpy(cov_seq[k:k + batch]), torch.from_numpy(force_seq[k:k + batch]))
           for k in range(0, len(cov_seq), batch)]
    return torch.cat(out).numpy()


def train(model, tr, va, f_std, epochs, batch, lr, patience, seed):
    torch.manual_seed(seed)
    opt = torch.optim.Adam(model.parameters(), lr=lr)
    sched = torch.optim.lr_scheduler.ReduceLROnPlateau(opt, factor=0.5, patience=patience // 3)

    cov_tr, f_tr = map(torch.from_numpy, tr)
    cov_va, f_va = map(torch.from_numpy, va)
    n = len(f_tr)

    def loss_fn(pred, true):              # loss only on the 3rd prediction, F(i+4)
        return torch.mean(((pred[:, -1] - true[:, -1]) / f_std) ** 2)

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

        if epoch == 1 or epoch % 25 == 0:
            print(f"  epoch {epoch:4d}  train {total / n:.5f}  val {val:.5f}  "
                  f"lr {opt.param_groups[0]['lr']:.1e}")
        if wait >= patience:
            print(f"  early stop at epoch {epoch} (best val {best:.5f})")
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
    try:   # classic exporter (older PyTorch)
        torch.onnx.export(model, (dummy,), path, opset_version=17, dynamo=False,
                          dynamic_axes={"input": {0: "BatchSize"}, "output": {0: "BatchSize"}}, **kwargs)
    except Exception as e1:   # newer PyTorch: dynamo exporter (needs onnxscript)
        print(f"  classic exporter unavailable ({type(e1).__name__}); using dynamo exporter")
        batch = torch.export.Dim("BatchSize", min=1)
        torch.onnx.export(model, (dummy,), path, opset_version=18, dynamo=True,
                          dynamic_shapes={"x": {0: batch}}, external_data=False, **kwargs)

    # Keep the file loadable by ONNX Runtime 1.17 (supports up to IR version 9)
    m = onnx.load(path)
    if m.ir_version > max_ir:
        m.ir_version = max_ir
    onnx.checker.check_model(m)
    onnx.save(m, path)


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", help="tab-delimited file with a header row")
    ap.add_argument("--out", default="cnn_force", help="output name prefix")
    ap.add_argument("--test-fraction", type=float, default=0.2)
    ap.add_argument("--val-fraction", type=float, default=0.1, help="of the training part, for early stopping")
    ap.add_argument("--epochs", type=int, default=1000)
    ap.add_argument("--batch", type=int, default=128)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--patience", type=int, default=60)
    ap.add_argument("--filters", type=int, default=32)
    ap.add_argument("--hidden", type=int, default=64)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-onnx", action="store_true")
    args = ap.parse_args()

    torch.manual_seed(args.seed)
    np.random.seed(args.seed)

    cov, force, time = load(args.data)
    starts = valid_starts(len(force), time, cov, force)
    print(f"{len(force)} rows, {len(starts)} valid 5-row windows "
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
    delta_std = float(np.std(np.diff(force[rows_tr]))) or 1.0
    f_std = float(ch_std[-1])

    model = ForceCNN(ch_mean, ch_std, delta_std, args.filters, args.hidden)
    print(f"model parameters: {sum(p.numel() for p in model.parameters())}")
    model = train(model, tr, va, f_std, args.epochs, args.batch, args.lr, args.patience, args.seed)

    # ---- Evaluation -------------------------------------------------------
    print("\nRollout evaluation (inputs: true F(i), F(i+1); predictions fed back):")
    print(f"  {'set':5s} {'step':6s} {'RMSE':>12s} {'R^2':>8s}   baseline RMSE (F = F(i+1))")
    for name, (c, f) in (("train", tr), ("val", va), ("test", te)):
        p = predict_rollout(model, c, f)
        for k, lbl in enumerate(["i+2", "i+3", "i+4"]):
            rmse, r2 = metrics(f[:, k + 2], p[:, k])
            base, _ = metrics(f[:, k + 2], f[:, 1])
            mark = "  <- loss" if k == 2 else ""
            print(f"  {name:5s} {lbl:6s} {rmse:12.5g} {r2:8.4f}   {base:12.5g}{mark}")

    # ---- Save ------------------------------------------------------------
    torch.save({"state_dict": model.state_dict(),
                "filters": args.filters, "hidden": args.hidden}, f"{args.out}.pt")
    info = {
        "input_order": [f"{c}(t-1)" for c in COVARIATES] + [f"{TARGET}(t-2)"]
                       + [f"{c}(t)" for c in COVARIATES] + [f"{TARGET}(t-1)"],
        "output": f"{TARGET}(t)",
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
