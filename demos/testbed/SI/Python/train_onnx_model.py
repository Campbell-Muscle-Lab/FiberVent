#!/usr/bin/env python3
"""
train_onnx_model.py

Train the 10 -> 64 -> ReLU -> 32 -> ReLU -> 1 network on a tab-delimited file
and export it as an ONNX model that drops straight into the existing C++
OnnxPredictor (input "N x 10", output "N x 1", ONNX opset 14 / IR 8, which
ONNX Runtime 1.17.1 can load).

Input file: tab-delimited, 11 columns per row.
    columns 1-10  -> model inputs
    column  11    -> target output
A header row is detected and skipped automatically.

Usage:
    python train_onnx_model.py data.txt                      # writes model.onnx
    python train_onnx_model.py data.txt -o my_model.onnx --test-fraction 0.2

Requirements: numpy, pandas, scikit-learn, onnx, onnxruntime (for the check).

Notes
-----
* Inputs and output are standardized for training, and the scaling is folded
  into the first and last layer weights. The exported model therefore takes
  raw (unscaled) inputs and returns raw outputs, exactly like the original.
* The split is chronological: the first (1 - test_fraction) of rows are used
  for training, the last rows for testing. Use --shuffle-split for a random
  split instead.
* With --refit-all, after reporting test metrics the network is retrained on
  all rows before export.
"""

import argparse
import sys

import numpy as np
import pandas as pd
import onnx
from onnx import helper, numpy_helper, TensorProto
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler

N_INPUTS = 10
HIDDEN = (64, 32)


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load_data(path):
    df = pd.read_csv(path, sep="\t", header=None, comment="#", skip_blank_lines=True)
    # Drop a header row if the first row is not numeric
    first = pd.to_numeric(df.iloc[0], errors="coerce")
    if first.isna().any():
        df = df.iloc[1:]
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(axis=1, how="all")          # trailing tabs -> empty columns

    if df.shape[1] != N_INPUTS + 1:
        sys.exit(f"Expected {N_INPUTS + 1} columns, found {df.shape[1]}")

    n_bad = int(df.isna().any(axis=1).sum())
    if n_bad:
        print(f"Warning: dropping {n_bad} rows with missing/non-numeric values")
        df = df.dropna()

    data = df.to_numpy(dtype=np.float64)
    return data[:, :N_INPUTS], data[:, N_INPUTS]


def split(X, y, test_fraction, shuffle, seed):
    n = len(y)
    idx = np.arange(n)
    if shuffle:
        np.random.default_rng(seed).shuffle(idx)
    n_test = int(round(n * test_fraction))
    tr, te = idx[: n - n_test], idx[n - n_test:]
    return X[tr], y[tr], X[te], y[te]


# ---------------------------------------------------------------------------
# Training
# ---------------------------------------------------------------------------
def train(X, y, seed, max_iter):
    xs = StandardScaler().fit(X)
    ys = StandardScaler().fit(y.reshape(-1, 1))

    mlp = MLPRegressor(
        hidden_layer_sizes=HIDDEN,
        activation="relu",
        solver="adam",
        learning_rate_init=1e-3,
        alpha=1e-4,                 # L2 regularization
        batch_size=256,
        max_iter=max_iter,
        early_stopping=True,        # holds out 10% of training rows
        validation_fraction=0.1,
        n_iter_no_change=30,
        random_state=seed,
    )
    mlp.fit(xs.transform(X), ys.transform(y.reshape(-1, 1)).ravel())
    print(f"  stopped after {mlp.n_iter_} epochs, "
          f"best validation R^2 (scaled) = {mlp.best_validation_score_:.4f}")
    return mlp, xs, ys


def folded_weights(mlp, xs, ys):
    """Fold input/output standardization into the first/last layers."""
    W = [w.astype(np.float64).copy() for w in mlp.coefs_]
    B = [b.astype(np.float64).copy() for b in mlp.intercepts_]

    # input: x_s = (x - mu) / sigma  ->  W1' = W1 / sigma,  b1' = b1 - (mu/sigma) @ W1
    mu, sigma = xs.mean_, xs.scale_
    B[0] = B[0] - (mu / sigma) @ W[0]
    W[0] = W[0] / sigma[:, None]

    # output: y = y_s * s + m  ->  W3' = W3 * s,  b3' = b3 * s + m
    m, s = ys.mean_[0], ys.scale_[0]
    W[-1] = W[-1] * s
    B[-1] = B[-1] * s + m

    return [w.astype(np.float32) for w in W], [b.astype(np.float32) for b in B]


# ---------------------------------------------------------------------------
# ONNX export (same graph layout as the MATLAB export)
# ---------------------------------------------------------------------------
def export_onnx(W, B, path):
    names = ["fc1", "fc2", "fcOut"]
    inits, nodes = [], []
    prev = "input"
    for i, name in enumerate(names):
        w_name, b_name = f"{name}_MatMul_W", f"{name}_Add_B"
        inits.append(numpy_helper.from_array(W[i], w_name))
        inits.append(numpy_helper.from_array(B[i], b_name))
        nodes.append(helper.make_node("MatMul", [prev, w_name], [f"{name}_MatMul"], name=f"{name}_MatMul"))
        nodes.append(helper.make_node("Add", [f"{name}_MatMul", b_name], [f"{name}_Add"], name=f"{name}_Add"))
        prev = f"{name}_Add"
        if i < len(names) - 1:
            relu = f"relu{i + 1}"
            nodes.append(helper.make_node("Relu", [prev], [relu], name=relu))
            prev = relu

    graph = helper.make_graph(
        nodes, "Network",
        [helper.make_tensor_value_info("input", TensorProto.FLOAT, ["BatchSize", N_INPUTS])],
        [helper.make_tensor_value_info(prev, TensorProto.FLOAT, ["BatchSize", 1])],
        initializer=inits,
    )
    model = helper.make_model(graph, producer_name="train_onnx_model.py",
                              opset_imports=[helper.make_opsetid("", 14)])
    model.ir_version = 8          # loadable by ONNX Runtime >= 1.10 (incl. 1.17.1)
    onnx.checker.check_model(model)
    onnx.save(model, path)


# ---------------------------------------------------------------------------
# Metrics / checks
# ---------------------------------------------------------------------------
def metrics(y, p):
    resid = y - p
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    r2 = float(1 - np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2))
    return rmse, r2


def onnx_predict(path, X):
    import onnxruntime as ort
    sess = ort.InferenceSession(path, providers=["CPUExecutionProvider"])
    return sess.run(None, {sess.get_inputs()[0].name: X.astype(np.float32)})[0].ravel()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("data", help="tab-delimited file, 10 input columns + 1 output column")
    ap.add_argument("-o", "--output", default="model.onnx")
    ap.add_argument("--test-fraction", type=float, default=0.2)
    ap.add_argument("--shuffle-split", action="store_true", help="random instead of chronological split")
    ap.add_argument("--refit-all", action="store_true", help="retrain on all rows before export")
    ap.add_argument("--max-iter", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    X, y = load_data(args.data)
    print(f"Loaded {len(y)} rows, {X.shape[1]} inputs")

    Xtr, ytr, Xte, yte = split(X, y, args.test_fraction, args.shuffle_split, args.seed)
    print(f"Training on {len(ytr)} rows, testing on {len(yte)} rows "
          f"({'random' if args.shuffle_split else 'chronological'} split)")

    mlp, xs, ys = train(Xtr, ytr, args.seed, args.max_iter)
    W, B = folded_weights(mlp, xs, ys)

    def predict_np(Xn):
        h = np.maximum(Xn.astype(np.float32) @ W[0] + B[0], 0)
        h = np.maximum(h @ W[1] + B[1], 0)
        return (h @ W[2] + B[2]).ravel()

    for label, Xs, ys_ in (("train", Xtr, ytr), ("test", Xte, yte)):
        if len(ys_):
            rmse, r2 = metrics(ys_, predict_np(Xs))
            print(f"  {label:5s}: RMSE = {rmse:.6g}   R^2 = {r2:.4f}")

    if args.refit_all:
        print("Refitting on all rows ...")
        mlp, xs, ys = train(X, y, args.seed, args.max_iter)
        W, B = folded_weights(mlp, xs, ys)

    export_onnx(W, B, args.output)
    print(f"Saved {args.output}")

    # Check the exported file against the in-memory network
    try:
        p_onnx = onnx_predict(args.output, X)
        print(f"ONNX Runtime check: max |difference| = {np.max(np.abs(p_onnx - predict_np(X))):.3g}")
        print(f"Output for all-zero input: {onnx_predict(args.output, np.zeros((1, N_INPUTS)))[0]:.7g}")
    except ImportError:
        print("onnxruntime not installed; skipped verification")


if __name__ == "__main__":
    main()
