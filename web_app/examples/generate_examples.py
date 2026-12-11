#!/usr/bin/env python3
"""Generate deterministic synthetic single/pairwise and batch example datasets."""
import csv
import os
import zipfile

import numpy as np

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def make_region(rng, phenotype: str, n_tumor=260, n_stroma=180, n_immune=160,
                width=1000.0, height=800.0, with_mark=False):
    # Tumor nests centered at 4 cluster centers
    centers = np.array([
        [0.28 * width, 0.30 * height],
        [0.72 * width, 0.32 * height],
        [0.32 * width, 0.72 * height],
        [0.70 * width, 0.70 * height],
    ])
    t_idx = rng.integers(0, len(centers), size=n_tumor)
    t_pts = centers[t_idx] + rng.normal(0.0, 0.075 * min(width, height), size=(n_tumor, 2))

    # Stromal bands across tissue
    s_pts = np.column_stack([
        rng.uniform(0.02 * width, 0.98 * width, size=n_stroma),
        rng.uniform(0.02 * height, 0.98 * height, size=n_stroma),
    ])

    if phenotype == "Infiltrated":
        # Immune cells tightly clustered near tumor nests
        i_idx = rng.integers(0, len(centers), size=n_immune)
        i_pts = centers[i_idx] + rng.normal(0.0, 0.065 * min(width, height), size=(n_immune, 2))
    else:
        # Excluded: immune cells confined to peripheral/inter-nest stroma away from tumor cores
        excl_centers = np.array([
            [0.50 * width, 0.50 * height],
            [0.10 * width, 0.50 * height],
            [0.90 * width, 0.50 * height],
            [0.50 * width, 0.10 * height],
            [0.50 * width, 0.90 * height],
        ])
        i_idx = rng.integers(0, len(excl_centers), size=n_immune)
        i_pts = excl_centers[i_idx] + rng.normal(0.0, 0.045 * min(width, height), size=(n_immune, 2))

    pts = np.vstack([t_pts, s_pts, i_pts])
    pts[:, 0] = np.clip(pts[:, 0], 0.0, width)
    pts[:, 1] = np.clip(pts[:, 1], 0.0, height)
    types = (["tumor"] * n_tumor) + (["stromal"] * n_stroma) + (["immune"] * n_immune)

    if with_mark:
        marks = np.concatenate([
            rng.normal(125.0, 18.0, size=n_tumor),
            rng.normal(70.0, 12.0, size=n_stroma),
            rng.normal(42.0, 8.0, size=n_immune),
        ])
        marks = np.clip(marks, 15.0, 260.0)
        return list(zip(pts[:, 0], pts[:, 1], types, marks))
    return list(zip(pts[:, 0], pts[:, 1], types))


def write_csv(path, rows, header):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            if len(r) == 4:
                w.writerow([f"{r[0]:.3f}", f"{r[1]:.3f}", r[2], f"{r[3]:.2f}"])
            else:
                w.writerow([f"{r[0]:.3f}", f"{r[1]:.3f}", r[2]])


def main():
    rng = np.random.default_rng(20261209)

    # Single/pairwise examples (~1,200 cells each on 1200x900)
    rows_a = make_region(rng, "Infiltrated", 500, 360, 340, 1200.0, 900.0, with_mark=False)
    rows_b = make_region(rng, "Excluded", 500, 360, 340, 1200.0, 900.0, with_mark=False)
    rows_m = make_region(rng, "Infiltrated", 450, 320, 280, 1200.0, 900.0, with_mark=True)

    write_csv(os.path.join(OUT_DIR, "example_single_A.csv"), rows_a, ["x", "y", "type"])
    write_csv(os.path.join(OUT_DIR, "example_single_B.csv"), rows_b, ["x", "y", "type"])
    write_csv(os.path.join(OUT_DIR, "example_single_with_mark.csv"), rows_m, ["x", "y", "type", "mark"])

    # Batch example: 12 patients x 2 slides/regions = 24 regions (~600 cells each)
    batch_tmp = os.path.join(OUT_DIR, "_batch_tmp")
    os.makedirs(batch_tmp, exist_ok=True)
    manifest_rows = []
    zip_path = os.path.join(OUT_DIR, "example_batch_regions.zip")

    stages = ["I", "II", "III", "IV"]
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p_idx in range(1, 13):
            pid = f"PAT_{p_idx:02d}"
            group = "Infiltrated" if p_idx <= 6 else "Excluded"
            age = int(rng.integers(52, 76))
            stage = stages[(p_idx - 1) % 4]
            # Synthetic survival outcome with events in both groups
            base_time = 1500 if group == "Infiltrated" else 950
            time_days = int(np.clip(base_time + rng.normal(0, 380) - 180 * ((p_idx - 1) % 4), 180, 2500))
            event = 1 if (p_idx % 2 == 1 or p_idx in (8, 10, 12)) else 0

            for s_idx in (1, 2):
                sid = f"{pid}_S{s_idx}"
                fname = f"{pid}_slide{s_idx}.csv"
                fpath = os.path.join(batch_tmp, fname)
                reg_rows = make_region(rng, group, 250, 180, 170, 1000.0, 800.0, with_mark=False)
                write_csv(fpath, reg_rows, ["x", "y", "type"])
                zf.write(fpath, arcname=fname)
                manifest_rows.append([fname, pid, sid, group, time_days, event, age, stage])

    manifest_path = os.path.join(OUT_DIR, "example_batch_manifest.csv")
    with open(manifest_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["region_file", "patient_id", "slide_id", "group", "time", "event", "age", "stage"])
        w.writerows(manifest_rows)

    # Clean temp dir
    for fn in os.listdir(batch_tmp):
        os.remove(os.path.join(batch_tmp, fn))
    os.rmdir(batch_tmp)
    print("Generated synthetic examples in", OUT_DIR)


if __name__ == "__main__":
    main()
