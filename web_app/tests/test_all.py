#!/usr/bin/env python3
"""Comprehensive test suite for SASHIMI Web App V2."""
import csv
import io
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

APP_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(APP_DIR))

import app as web_app


def test_r_27_descriptors_and_fixes():
    print("[1/4] Testing R backend: all 27 descriptors, aspect ratio, BC, join count, K_sector, K_mark, F_cross...")
    r_code = f"""
    source("{APP_DIR}/backend/r/helpers.R")
    source("{APP_DIR}/backend/r/areal_features.R")
    source("{APP_DIR}/backend/r/functional_features.R")

    # 1. Aspect-ratio preservation on 2:1 non-square region
    df_rect <- data.frame(x = c(0, 2000, 500, 1000), y = c(0, 1000, 250, 750), type = c("tumor","tumor","stroma","immune"))
    df_norm <- normalize_coords(df_rect)
    w <- attr(df_norm, "window")
    stopifnot(abs(diff(w$xrange) - 1.0) < 1e-12, abs(diff(w$yrange) - 0.5) < 1e-12)

    # 2. Areal 45 columns + join count total = 1482 + tile-aligned BC
    df_a <- read_point_pattern_csv("{APP_DIR}/examples/example_single_A.csv")
    ar <- calculate_areal_feature(df_a)
    stopifnot(ncol(ar) == 45)
    stopifnot(all(c("BC.TS","BC.TI","BC.IS","JC.pp.T","JC.pq.T","JC.qq.T","JC.total.T") %in% names(ar)))
    stopifnot(abs(ar$JC.total.T - 1482) < 1e-9, abs(ar$JC.total.S - 1482) < 1e-9, abs(ar$JC.total.I - 1482) < 1e-9)
    stopifnot(ar$BC.TS >= 0 && ar$BC.TS <= 1, ar$BC.TI >= 0 && ar$BC.TI <= 1)

    # 3. Disjoint halves BC = 0
    df_disj <- data.frame(
      x = c(runif(60, 0, 0.4), runif(60, 0.6, 1.0), runif(60, 0.6, 1.0)),
      y = runif(180, 0, 1),
      type = rep(c("tumor", "stroma", "immune"), each = 60)
    )
    ar_d <- calculate_areal_feature(df_disj)
    stopifnot(abs(ar_d$BC.TS - 0) < 1e-12, abs(ar_d$BC.TI - 0) < 1e-12)

    # 4. All 15 functional wrappers on example_single_with_mark.csv
    df_m <- read_point_pattern_csv("{APP_DIR}/examples/example_single_with_mark.csv")
    df_m_n <- normalize_coords(df_m)
    ppps <- prepare_point_patterns(df_m_n)
    stopifnot(isTRUE(ppps$has_numeric_mark))

    T <- ppps$Tumor; S <- ppps$Stromal; L <- ppps$Immune
    for (fn in list(K_single, L_single, K_sector, K_cross, L_cross,
                    G_single, F_single, F_cross, J_single, J_cross,
                    G_cross, PairCorrelation, PairCorrelation_cross, MarkConnect_cross)) {{
      res <- fn(T, S, L)
      stopifnot(length(res) >= 3)
      stopifnot(all(vapply(res, function(x) inherits(x, "fv"), logical(1))))
    }}

    # Check 6 directed cross pairs in G_cross, J_cross, PairCorrelation_cross
    stopifnot(length(G_cross(T, S, L, directed = TRUE)) == 6)
    stopifnot(length(J_cross(T, S, L, directed = TRUE)) == 6)
    stopifnot(length(PairCorrelation_cross(T, S, L, directed = TRUE)) == 6)

    # Check K_sector anisotropy sensitivity
    ks_h <- K_sector(T, S, L, begin = -30, end = 30)
    ks_v <- K_sector(T, S, L, begin = 60, end = 120)
    stopifnot(max(abs(ks_h$sector.K.T$trans - ks_v$sector.K.T$trans), na.rm = TRUE) > 1e-6)

    # Check K_mark with numeric mark and without mark
    km <- K_mark(ppps$AllNumeric)
    stopifnot(inherits(km$mark.K.all, "fv"))
    km_null <- K_mark(NULL)
    stopifnot(is.null(km_null$mark.K.all))

    # Check MarkConnect_cross reproducibility
    mc1 <- MarkConnect_cross(T, S, L)
    mc2 <- MarkConnect_cross(T, S, L)
    stopifnot(identical(mc1$cross.markconnect.TI$trans, mc2$cross.markconnect.TI$trans))
    cat("R_CHECKS_PASSED\\n")
    """
    proc = subprocess.run([web_app.RSCRIPT_BIN, "--vanilla", "-e", r_code], capture_output=True, text=True)
    if proc.returncode != 0 or "R_CHECKS_PASSED" not in proc.stdout:
        raise AssertionError(f"R checks failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    print("  -> R 27-descriptor checks PASSED.")


def test_witness_topology_cli():
    print("[2/4] Testing Python Witness Complex CLI (seeded, 10 draws, open H1 capped)...")
    assert web_app.TOPO_PYTHON, "TOPO_PYTHON not detected!"
    with tempfile.TemporaryDirectory() as td:
        cmd = [
            web_app.TOPO_PYTHON, str(APP_DIR / "backend" / "python" / "topo_runner.py"), "single",
            "--input-a", str(APP_DIR / "examples" / "example_single_A.csv"),
            "--input-b", str(APP_DIR / "examples" / "example_single_B.csv"),
            "--out-dir", td,
            "--seed", "2026",
            "--n-draws", "3",
            "--open-bars", "cap",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        assert proc.returncode == 0, f"topo_runner failed: {proc.stderr}"
        rows = list(csv.DictReader(open(os.path.join(td, "topological_results.csv"))))
        assert len(rows) == 2
        assert "witness_tumor_immune_h1_lifetime_max" in rows[0]
        assert "cubical_tumor_immune_h0_n_features" not in rows[0]
    print("  -> Witness topology CLI PASSED.")


def test_flask_single_endpoints():
    print("[3/4] Testing Flask /api/run_single (example_ab + topology, example_mark)...")
    client = web_app.app.test_client()

    # Home page
    r_home = client.get("/")
    assert r_home.status_code == 200
    assert b"using Machine Intelligence" not in r_home.data
    assert b"Batch Cohort Analysis" in r_home.data

    # Example A & B with K_sector and Witness Topology
    r1 = client.post("/api/run_single", data={
        "example_mode": "example_ab",
        "feature": "K_sector",
        "sector_begin": "-30",
        "sector_end": "30",
        "run_topology": "1",
        "topo_draws": "3",
    })
    assert r1.status_code == 200, r1.get_data(as_text=True)
    d1 = r1.get_json()
    assert d1["meta"]["feature_status"] == "ok"
    assert d1["meta"]["areal_columns"] == 45
    assert d1["tables"]["topological"] is not None
    assert client.get(d1["plots"]["point_patterns"]).status_code == 200
    assert client.get(d1["plots"]["functional_plot"]).status_code == 200
    assert client.get(d1["downloads"]["areal_csv"]).status_code == 200

    # 4-column Mark Example with K_mark
    r2 = client.post("/api/run_single", data={
        "example_mode": "example_mark",
        "feature": "K_mark",
        "run_topology": "0",
    })
    assert r2.status_code == 200, r2.get_data(as_text=True)
    d2 = r2.get_json()
    assert d2["meta"]["feature_status"] == "ok"
    assert d2["meta"]["pattern_a"]["has_numeric_mark"] is True

    # 3-column with K_mark -> graceful notice, still computes areal
    r3 = client.post("/api/run_single", data={
        "example_mode": "example_ab",
        "feature": "K_mark",
    })
    assert r3.status_code == 200
    d3 = r3.get_json()
    assert d3["meta"]["feature_status"] == "requires_numeric_mark"
    print("  -> Flask /api/run_single PASSED.")


def test_flask_batch_endpoint():
    print("[4/4] Testing Flask /api/run_batch (24 regions, 12 patients, all downstream modules)...")
    client = web_app.app.test_client()
    t0 = time.time()
    r = client.post("/api/run_batch", data={
        "use_example": "1",
        "compute_areal": "1",
        "compute_functional": "1",
        "compute_neighborhood": "1",
        "compute_topology": "1",
        "r_min": "0.005",
        "r_max": "0.030",
        "r_nb": "0.015",
        "min_cells": "30",
        "topo_draws": "2",
    })
    elapsed = time.time() - t0
    assert r.status_code == 200, r.get_data(as_text=True)
    d = r.get_json()
    s = d["summary"]
    print(f"  -> Batch completed in {elapsed:.1f}s | regions={s['n_regions']}, patients={s['n_patients']}, features={s['n_features']}")
    assert s["n_regions"] == 24
    assert s["n_patients"] == 12
    assert s["has_neighborhood"] is True
    assert s["has_reliability"] is True
    assert s["has_group"] is True
    assert s["has_survival"] is True
    assert s["has_topology"] is True
    assert s["group_n_bh_lt_05"] > 0, f"Expected significant group difference in synthetic cohort, got {s['group_n_bh_lt_05']}"

    # Verify plots and zip download
    for k in ("neighborhood_heatmap", "group_comparison", "survival_forest"):
        assert d["plots"][k], f"Missing plot {k}"
        assert client.get(d["plots"][k]).status_code == 200
    rz = client.get(d["downloads"]["bundle_zip"])
    assert rz.status_code == 200 and len(rz.data) > 5000
    print(f"  -> Group comparison detected {s['group_n_bh_lt_05']} descriptors at BH q < 0.05; Flask /api/run_batch PASSED.")


def test_dependency_parity_and_edge_cases():
    print("[5/5] Testing dependency parity, F_single/F_cross, manifest-less batch, and ZIP/space edge cases...")
    # (a) Dependency parity check
    req_txt = (APP_DIR / "requirements.txt").read_text().lower()
    req_pkgs = {re.split(r"[><=~\[]", line.strip())[0] for line in req_txt.splitlines() if line.strip() and not line.strip().startswith("#")}
    stdlib = sys.stdlib_module_names | {"topological_features", "app"}
    for p in APP_DIR.rglob("*.py"):
        if "jobs" in p.parts:
            continue
        for m in re.finditer(r"^(?:from|import)\s+([A-Za-z0-9_]+)", p.read_text(), re.M):
            mod = m.group(1)
            if mod not in stdlib:
                assert mod.lower() in req_pkgs, f"Python import '{mod}' in {p.name} missing from requirements.txt"

    r_deps_txt = (APP_DIR / "R_dependencies.R").read_text()
    r_deps = set(re.findall(r'"([A-Za-z0-9_.]+)"', r_deps_txt))
    # spatstat.explore / spatstat.geom are installed as part of spatstat
    r_deps_expanded = set(r_deps) | {"spatstat.explore", "spatstat.geom"}
    for p in (APP_DIR / "backend" / "r").glob("*.R"):
        txt = p.read_text()
        for m in re.finditer(r"library\(([^)]+)\)", txt):
            pkg = m.group(1).strip()
            assert pkg in r_deps_expanded, f"R library({pkg}) in {p.name} missing from R_dependencies.R"
        for m in re.finditer(r"([A-Za-z0-9_.]+)::", txt):
            pkg = m.group(1).strip()
            assert pkg in r_deps_expanded, f"R {pkg}:: in {p.name} missing from R_dependencies.R"

    client = web_app.app.test_client()

    # (e) F_single and F_cross via /api/run_single
    for feat in ("F_single", "F_cross"):
        rf = client.post("/api/run_single", data={"example_mode": "example_ab", "feature": feat})
        assert rf.status_code == 200, rf.get_data(as_text=True)
        df = rf.get_json()
        assert df["meta"]["feature_status"] == "ok"
        assert len(df["tables"]["functional"]["rows"]) > 0

    # (b) Batch API without manifest (multi-CSV Option B upload)
    with open(APP_DIR / "examples" / "example_single_A.csv", "rb") as fa, \
         open(APP_DIR / "examples" / "example_single_B.csv", "rb") as fb:
        r_nomf = client.post("/api/run_batch", data={
            "batch_csvs": [(fa, "reg_A.csv"), (fb, "reg_B.csv")],
            "compute_areal": "1",
            "compute_functional": "0",
            "compute_neighborhood": "1",
            "compute_topology": "0",
        }, content_type="multipart/form-data")
    assert r_nomf.status_code == 200, r_nomf.get_data(as_text=True)
    d_nomf = r_nomf.get_json()
    assert d_nomf["summary"]["n_regions"] == 2
    assert d_nomf["summary"]["n_patients"] == 2
    assert d_nomf["summary"]["has_neighborhood"] is True
    assert d_nomf["summary"]["has_group"] is False
    assert d_nomf["summary"]["has_survival"] is False

    # (c) & (d) Batch ZIP with space in filename + accidentally bundled manifest.csv + neighborhood=0, topo=0
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("patient 1 region.csv", (APP_DIR / "examples" / "example_single_A.csv").read_bytes())
        zf.writestr("patient 2 region.csv", (APP_DIR / "examples" / "example_single_B.csv").read_bytes())
        zf.writestr("manifest.csv", "region_file,patient_id,slide_id,group\npatient 1 region.csv,P1,S1, g1 \npatient 2 region.csv,P2,S2, g2 \n")
    buf.seek(0)
    r_zip = client.post("/api/run_batch", data={
        "batch_zip": (buf, "regions_with_spaces.zip"),
        "compute_areal": "1",
        "compute_functional": "0",
        "compute_neighborhood": "0",
        "compute_topology": "0",
    }, content_type="multipart/form-data")
    assert r_zip.status_code == 200, r_zip.get_data(as_text=True)
    d_zip = r_zip.get_json()
    assert d_zip["summary"]["n_regions"] == 2
    assert d_zip["summary"]["n_patients"] == 2
    assert d_zip["summary"]["has_manifest"] is True
    assert d_zip["summary"]["has_neighborhood"] is False
    assert d_zip["summary"]["has_topology"] is False
    print("  -> Dependency parity & all edge cases PASSED.")


if __name__ == "__main__":
    test_r_27_descriptors_and_fixes()
    test_witness_topology_cli()
    test_flask_single_endpoints()
    test_flask_batch_endpoint()
    test_dependency_parity_and_edge_cases()
    print("\nALL TESTS PASSED SUCCESSFULLY.")
