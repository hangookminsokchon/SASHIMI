#!/usr/bin/env python3
"""Witness-complex topological feature runner for SASHIMI Web V2.

Supports:
  single --input-a <csv> [--input-b <csv>] --out-dir <dir>
  batch  --input-dir <dir> --out-csv <csv>
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

from topological_features import TopoFeature


def map_cell_type(raw: str):
    s = str(raw).strip().lower()
    if re.search(r"stroma", s):
        return "stromal"
    if re.search(r"tumor|basal", s):
        return "tumor"
    if re.search(r"lymphocyte|immune", s):
        return "immune"
    return None


def load_and_normalize(csv_path: str):
    df = pd.read_csv(csv_path)
    if df.shape[1] < 3:
        raise ValueError(f"{csv_path}: expected at least 3 columns (x, y, type)")
    x = pd.to_numeric(df.iloc[:, 0], errors="coerce")
    y = pd.to_numeric(df.iloc[:, 1], errors="coerce")
    mapped = df.iloc[:, 2].map(map_cell_type)
    valid = x.notna() & y.notna() & mapped.notna()
    x = x[valid].to_numpy(dtype=np.float64)
    y = y[valid].to_numpy(dtype=np.float64)
    labels = mapped[valid].reset_index(drop=True)
    if len(x) == 0:
        return np.zeros((0, 2), dtype=np.float64), labels
    x0, x1 = float(x.min()), float(x.max())
    y0, y1 = float(y.min()), float(y.max())
    L = max(x1 - x0, y1 - y0)
    if not np.isfinite(L) or L <= 0:
        L = 1.0
    pts = np.column_stack([(x - x0) / L, (y - y0) / L])
    return pts, labels


def compute_witness_row(tf: TopoFeature, csv_path: str, dimensions=(0, 1), exclude_infinite=True) -> dict:
    pts, labels = load_and_normalize(csv_path)
    row = {}
    tf.witness_draws_defined = {}
    for cell_type1, cell_type2 in tf.cell_pairs:
        pair_name = f"{cell_type1}_{cell_type2}"
        try:
            stats = tf.compute_witness_stats_pair(
                pts, labels, cell_type1, cell_type2,
                prefix=f"witness_{pair_name}",
                dimensions=list(dimensions),
                exclude_infinite=exclude_infinite,
            )
            row.update(stats)
        except Exception:
            for dim in dimensions:
                dim_stats = tf.extract_persistence_stats(
                    [], prefix=f"witness_{pair_name}_h{dim}",
                    exclude_infinite=exclude_infinite,
                )
                row.update(dim_stats)
    return row


def run_single(args):
    os.makedirs(args.out_dir, exist_ok=True)
    tf = TopoFeature(seed=args.seed, n_draws=args.n_draws, open_bars=args.open_bars)
    rows = []
    row_a = compute_witness_row(tf, args.input_a)
    row_a = {"dataset": "Pattern_A", **row_a}
    rows.append(row_a)
    if args.input_b:
        row_b = compute_witness_row(tf, args.input_b)
        row_b = {"dataset": "Pattern_B", **row_b}
        rows.append(row_b)
    out_df = pd.DataFrame(rows)
    out_csv = os.path.join(args.out_dir, "topological_results.csv")
    out_df.to_csv(out_csv, index=False)
    meta = {
        "seed": args.seed,
        "n_draws": args.n_draws,
        "open_bars": args.open_bars,
        "n_columns": int(out_df.shape[1]),
        "csv_path": out_csv,
    }
    with open(os.path.join(args.out_dir, "topo_meta.json"), "w") as f:
        json.dump(meta, f, indent=2)


def run_batch(args):
    csvs = sorted(glob.glob(os.path.join(args.input_dir, "*.csv")))
    if not csvs:
        raise FileNotFoundError(f"No CSV files found in {args.input_dir}")
    tf = TopoFeature(seed=args.seed, n_draws=args.n_draws, open_bars=args.open_bars)
    rows = []
    for p in csvs:
        fname = os.path.basename(p)
        row = compute_witness_row(tf, p)
        rows.append({"region_file": fname, **row})
    out_df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_csv)), exist_ok=True)
    out_df.to_csv(args.out_csv, index=False)


def main():
    parser = argparse.ArgumentParser(description="SASHIMI Witness-Complex Topology Runner")
    sub = parser.add_subparsers(dest="mode", required=True)

    p_single = sub.add_parser("single")
    p_single.add_argument("--input-a", required=True)
    p_single.add_argument("--input-b", default=None)
    p_single.add_argument("--out-dir", required=True)
    p_single.add_argument("--seed", type=int, default=2026)
    p_single.add_argument("--n-draws", type=int, default=10)
    p_single.add_argument("--open-bars", choices=["cap", "exclude"], default="cap")

    p_batch = sub.add_parser("batch")
    p_batch.add_argument("--input-dir", required=True)
    p_batch.add_argument("--out-csv", required=True)
    p_batch.add_argument("--seed", type=int, default=2026)
    p_batch.add_argument("--n-draws", type=int, default=10)
    p_batch.add_argument("--open-bars", choices=["cap", "exclude"], default="cap")

    args = parser.parse_args()
    if args.mode == "single":
        run_single(args)
    else:
        run_batch(args)


if __name__ == "__main__":
    main()
