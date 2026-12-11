#!/usr/bin/env python3
"""SASHIMI Web App V2 — Flask application supporting single/pairwise and batch cohort analysis."""
import csv
import json
import os
import shutil
import subprocess
import sys
import uuid
import zipfile
from pathlib import Path

from flask import Flask, jsonify, render_template, request, send_from_directory
from werkzeug.utils import secure_filename

APP_DIR = Path(__file__).resolve().parent
BACKEND_R = APP_DIR / "backend" / "r"
BACKEND_PY = APP_DIR / "backend" / "python"
EXAMPLES_DIR = APP_DIR / "examples"
JOBS_DIR = APP_DIR / "jobs"
JOBS_DIR.mkdir(parents=True, exist_ok=True)

MAX_CSV_BYTES = 4 * 1024 * 1024  # 4 MB per CSV (matching manuscript Section 4.2)

app = Flask(__name__, template_folder=str(APP_DIR / "templates"), static_folder=str(APP_DIR / "static"))
app.config["MAX_CONTENT_LENGTH"] = 64 * 1024 * 1024  # 64 MB max request (e.g., batch ZIP)


def find_topo_python() -> str:
    candidates = [
        os.environ.get("SASHIMI_TOPO_PYTHON"),
        sys.executable,
        "/Users/yoolkyupark/micromamba/envs/ds-env/bin/python",
        shutil.which("python3"),
    ]
    for c in candidates:
        if not c or not os.path.exists(c):
            continue
        try:
            res = subprocess.run([c, "-c", "import gudhi"], capture_output=True, timeout=5)
            if res.returncode == 0:
                return c
        except Exception:
            continue
    return ""


TOPO_PYTHON = find_topo_python()
RSCRIPT_BIN = os.environ.get("SASHIMI_RSCRIPT", shutil.which("Rscript") or "Rscript")


def read_csv_preview(path: Path, max_rows: int = 100):
    if not path.exists():
        return {"columns": [], "rows": [], "total_rows": 0}
    with open(path, newline="", encoding="utf-8", errors="replace") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames or []
        rows = []
        total = 0
        for row in reader:
            total += 1
            if len(rows) < max_rows:
                rows.append(row)
    return {"columns": cols, "rows": rows, "total_rows": total}


def run_cmd(cmd, timeout=300):
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed ({' '.join(cmd)}):\n{proc.stderr or proc.stdout}")
    return proc


@app.route("/")
def index():
    return render_template("index.html", topo_available=bool(TOPO_PYTHON))


@app.route("/download/example/<name>")
def download_example(name):
    allowed = {
        "example_single_A.csv",
        "example_single_B.csv",
        "example_single_with_mark.csv",
        "example_batch_regions.zip",
        "example_batch_manifest.csv",
    }
    if name not in allowed:
        return jsonify({"error": "Unknown example file"}), 404
    return send_from_directory(str(EXAMPLES_DIR), name, as_attachment=True)


@app.route("/jobs/<job_id>/<path:filename>")
def serve_job_file(job_id, filename):
    safe_job = secure_filename(job_id)
    job_dir = JOBS_DIR / safe_job
    if not job_dir.exists():
        return jsonify({"error": "Job not found"}), 404
    as_att = filename.endswith(".csv") or filename.endswith(".zip")
    return send_from_directory(str(job_dir), filename, as_attachment=as_att)


@app.route("/api/run_single", methods=["POST"])
def api_run_single():
    job_id = uuid.uuid4().hex[:12]
    job_dir = JOBS_DIR / job_id
    in_dir = job_dir / "input"
    out_dir = job_dir / "output"
    in_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    try:
        example_mode = request.form.get("example_mode", "").strip()
        feature = request.form.get("feature", "K_single").strip()
        sector_begin = request.form.get("sector_begin", "-30").strip()
        sector_end = request.form.get("sector_end", "30").strip()
        run_topo = request.form.get("run_topology", "0") == "1"
        topo_draws = int(request.form.get("topo_draws", "10") or "10")
        topo_draws = max(1, min(20, topo_draws))

        path_a = None
        path_b = None

        if example_mode == "example_ab":
            path_a = in_dir / "example_single_A.csv"
            path_b = in_dir / "example_single_B.csv"
            shutil.copy2(EXAMPLES_DIR / "example_single_A.csv", path_a)
            shutil.copy2(EXAMPLES_DIR / "example_single_B.csv", path_b)
        elif example_mode == "example_mark":
            path_a = in_dir / "example_single_with_mark.csv"
            shutil.copy2(EXAMPLES_DIR / "example_single_with_mark.csv", path_a)
        else:
            file_a = request.files.get("file_a")
            if not file_a or not file_a.filename:
                return jsonify({"error": "Please upload Pattern A CSV or choose a bundled example."}), 400
            path_a = in_dir / secure_filename(file_a.filename)
            file_a.save(str(path_a))
            if path_a.stat().st_size > MAX_CSV_BYTES:
                return jsonify({"error": "Pattern A exceeds the 4 MB CSV size limit."}), 400

            file_b = request.files.get("file_b")
            if file_b and file_b.filename:
                path_b = in_dir / secure_filename(file_b.filename)
                file_b.save(str(path_b))
                if path_b.stat().st_size > MAX_CSV_BYTES:
                    return jsonify({"error": "Pattern B exceeds the 4 MB CSV size limit."}), 400

        cmd_r = [
            RSCRIPT_BIN, "--vanilla", str(BACKEND_R / "single_runner.R"),
            "--input-a", str(path_a),
            "--feature", feature,
            "--sector-begin", sector_begin,
            "--sector-end", sector_end,
            "--out-dir", str(out_dir),
        ]
        if path_b:
            cmd_r.extend(["--input-b", str(path_b)])
        run_cmd(cmd_r, timeout=180)

        meta = json.loads((out_dir / "meta.json").read_text())

        topo_preview = None
        topo_url = None
        topo_warning = None
        if run_topo:
            if not TOPO_PYTHON:
                topo_warning = "Python GUDHI environment not detected; set SASHIMI_TOPO_PYTHON to enable witness-complex topology."
            else:
                cmd_py = [
                    TOPO_PYTHON, str(BACKEND_PY / "topo_runner.py"), "single",
                    "--input-a", str(path_a),
                    "--out-dir", str(out_dir),
                    "--seed", "2026",
                    "--n-draws", str(topo_draws),
                    "--open-bars", "cap",
                ]
                if path_b:
                    cmd_py.extend(["--input-b", str(path_b)])
                run_cmd(cmd_py, timeout=240)
                topo_csv = out_dir / "topological_results.csv"
                topo_preview = read_csv_preview(topo_csv, max_rows=10)
                topo_url = f"/jobs/{job_id}/output/topological_results.csv"

        resp = {
            "job_id": job_id,
            "meta": meta,
            "plots": {
                "point_patterns": f"/jobs/{job_id}/output/point_patterns.png",
                "functional_plot": f"/jobs/{job_id}/output/functional_plot.png",
            },
            "downloads": {
                "areal_csv": f"/jobs/{job_id}/output/areal_results.csv",
                "functional_csv": f"/jobs/{job_id}/output/functional_results.csv",
                "topological_csv": topo_url,
            },
            "tables": {
                "areal": read_csv_preview(out_dir / "areal_results.csv", max_rows=10),
                "functional": read_csv_preview(out_dir / "functional_results.csv", max_rows=60),
                "topological": topo_preview,
            },
            "topo_warning": topo_warning,
        }
        return jsonify(resp)
    except Exception as e:
        return jsonify({"error": str(e)}), 500


@app.route("/api/run_batch", methods=["POST"])
def api_run_batch():
    job_id = uuid.uuid4().hex[:12]
    job_dir = JOBS_DIR / job_id
    regions_dir = job_dir / "regions"
    out_dir = job_dir / "output"
    regions_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    try:
        use_example = request.form.get("use_example", "0") == "1"
        do_areal = request.form.get("compute_areal", "1") == "1"
        do_func = request.form.get("compute_functional", "1") == "1"
        do_nb = request.form.get("compute_neighborhood", "1") == "1"
        do_topo = request.form.get("compute_topology", "0") == "1"

        r_min = request.form.get("r_min", "0.005").strip()
        r_max = request.form.get("r_max", "0.030").strip()
        r_nb = request.form.get("r_nb", "0.015").strip()
        min_cells = request.form.get("min_cells", "50").strip()
        topo_draws = int(request.form.get("topo_draws", "3") or "3")
        topo_draws = max(1, min(10, topo_draws))

        manifest_path = None
        if use_example:
            with zipfile.ZipFile(EXAMPLES_DIR / "example_batch_regions.zip") as zf:
                for member in zf.namelist():
                    if member.endswith(".csv") and not member.startswith("__MACOSX"):
                        target = regions_dir / os.path.basename(member)
                        with zf.open(member) as src, open(target, "wb") as dst:
                            shutil.copyfileobj(src, dst)
            manifest_path = job_dir / "manifest.csv"
            shutil.copy2(EXAMPLES_DIR / "example_batch_manifest.csv", manifest_path)
        else:
            zip_file = request.files.get("batch_zip")
            csv_files = request.files.getlist("batch_csvs")
            if zip_file and zip_file.filename:
                zpath = job_dir / secure_filename(zip_file.filename)
                zip_file.save(str(zpath))
                with zipfile.ZipFile(zpath) as zf:
                    for member in zf.namelist():
                        bn = os.path.basename(member)
                        if not bn or bn.startswith(".") or "__MACOSX" in member:
                            continue
                        if not bn.lower().endswith(".csv"):
                            continue
                        # Peek first line to detect manifest CSV accidentally bundled in ZIP
                        with zf.open(member) as src:
                            raw_bytes = src.read()
                        first_line = raw_bytes.splitlines()[0].decode("utf-8", errors="replace").strip().lower() if raw_bytes else ""
                        is_manifest_file = bn.lower() == "manifest.csv" or first_line.startswith("region_file")
                        if is_manifest_file:
                            if manifest_path is None:
                                manifest_path = job_dir / "manifest.csv"
                                manifest_path.write_bytes(raw_bytes)
                            continue
                        target = regions_dir / secure_filename(bn)
                        target.write_bytes(raw_bytes)
                        if target.stat().st_size > MAX_CSV_BYTES:
                            return jsonify({"error": f"{bn} exceeds 4 MB CSV size limit."}), 400
            elif csv_files and any(f.filename for f in csv_files):
                for f in csv_files:
                    if f and f.filename and f.filename.lower().endswith(".csv"):
                        target = regions_dir / secure_filename(os.path.basename(f.filename))
                        f.save(str(target))
                        if target.stat().st_size > MAX_CSV_BYTES:
                            return jsonify({"error": f"{target.name} exceeds 4 MB CSV size limit."}), 400
            else:
                return jsonify({"error": "Please upload a ZIP of CSVs, multiple CSV files, or click 'Run Batch Example'."}), 400

            mf = request.files.get("manifest_csv")
            if mf and mf.filename:
                manifest_path = job_dir / "manifest.csv"
                mf.save(str(manifest_path))

        # Normalize region_file column in manifest to match secure_filename-sanitized region CSVs
        if manifest_path and manifest_path.exists():
            with open(manifest_path, newline="", encoding="utf-8", errors="replace") as f:
                rdr = csv.DictReader(f)
                m_cols = rdr.fieldnames or []
                m_rows = list(rdr)
            if "region_file" in m_cols:
                for mr in m_rows:
                    rv = (mr.get("region_file") or "").strip()
                    if rv:
                        mr["region_file"] = secure_filename(os.path.basename(rv))
                with open(manifest_path, "w", newline="", encoding="utf-8") as f:
                    w = csv.DictWriter(f, fieldnames=m_cols)
                    w.writeheader()
                    w.writerows(m_rows)

        n_csvs = len(list(regions_dir.glob("*.csv")))
        if n_csvs == 0:
            return jsonify({"error": "No valid CSV files found in the uploaded batch."}), 400

        # 1. Batch feature & neighborhood extraction
        cmd_batch = [
            RSCRIPT_BIN, "--vanilla", str(BACKEND_R / "batch_runner.R"),
            "--input-dir", str(regions_dir),
            "--out-dir", str(out_dir),
            "--compute-areal", "1" if do_areal else "0",
            "--compute-functional", "1" if do_func else "0",
            "--compute-neighborhood", "1" if do_nb else "0",
            "--r-min", r_min,
            "--r-max", r_max,
            "--r-nb", r_nb,
            "--min-cells", min_cells,
        ]
        run_cmd(cmd_batch, timeout=480)

        # 2. Optional batch witness topology
        topo_csv = out_dir / "batch_topological_features.csv"
        topo_warning = None
        if do_topo:
            if not TOPO_PYTHON:
                topo_warning = "Python GUDHI environment not detected; topology skipped in batch."
            else:
                cmd_topo = [
                    TOPO_PYTHON, str(BACKEND_PY / "topo_runner.py"), "batch",
                    "--input-dir", str(regions_dir),
                    "--out-csv", str(topo_csv),
                    "--seed", "2026",
                    "--n-draws", str(topo_draws),
                    "--open-bars", "cap",
                ]
                run_cmd(cmd_topo, timeout=600)

        # 3. Downstream patient-level statistical analysis
        cmd_down = [
            RSCRIPT_BIN, "--vanilla", str(BACKEND_R / "downstream_stats.R"),
            "--region-features", str(out_dir / "region_level_features.csv"),
            "--out-dir", str(out_dir),
            "--n-boot", "200",
        ]
        if (out_dir / "region_neighborhood.csv").exists():
            cmd_down.extend(["--region-neighborhood", str(out_dir / "region_neighborhood.csv")])
        if topo_csv.exists():
            cmd_down.extend(["--topo-features", str(topo_csv)])
        if manifest_path and manifest_path.exists():
            cmd_down.extend(["--manifest", str(manifest_path)])
        run_cmd(cmd_down, timeout=300)

        summary = json.loads((out_dir / "downstream_summary.json").read_text())

        # 4. Bundle everything into sashimi_batch_results.zip
        bundle_path = out_dir / "sashimi_batch_results.zip"
        with zipfile.ZipFile(bundle_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for item in sorted(out_dir.iterdir()):
                if item.is_file() and item.name != "sashimi_batch_results.zip":
                    zf.write(item, arcname=item.name)

        files = summary.get("files", {})
        resp = {
            "job_id": job_id,
            "summary": summary,
            "topo_warning": topo_warning,
            "plots": {
                "neighborhood_heatmap": f"/jobs/{job_id}/output/{files['neighborhood_plot']}" if files.get("neighborhood_plot") else None,
                "group_comparison": f"/jobs/{job_id}/output/{files['group_plot']}" if files.get("group_plot") else None,
                "survival_forest": f"/jobs/{job_id}/output/{files['survival_plot']}" if files.get("survival_plot") else None,
            },
            "downloads": {
                "bundle_zip": f"/jobs/{job_id}/output/sashimi_batch_results.zip",
                "region_csv": f"/jobs/{job_id}/output/region_level_features.csv",
                "patient_csv": f"/jobs/{job_id}/output/patient_level_features.csv",
                "reliability_csv": f"/jobs/{job_id}/output/feature_reliability.csv",
                "neighborhood_csv": f"/jobs/{job_id}/output/{files['neighborhood_csv']}" if files.get("neighborhood_csv") else None,
                "group_csv": f"/jobs/{job_id}/output/{files['group_csv']}" if files.get("group_csv") else None,
                "survival_csv": f"/jobs/{job_id}/output/{files['survival_csv']}" if files.get("survival_csv") else None,
            },
            "tables": {
                "neighborhood": read_csv_preview(out_dir / files["neighborhood_csv"], max_rows=20) if files.get("neighborhood_csv") else None,
                "reliability": read_csv_preview(out_dir / "feature_reliability.csv", max_rows=30),
                "group": read_csv_preview(out_dir / files["group_csv"], max_rows=40) if files.get("group_csv") else None,
                "survival": read_csv_preview(out_dir / files["survival_csv"], max_rows=40) if files.get("survival_csv") else None,
                "patient": read_csv_preview(out_dir / "patient_level_features.csv", max_rows=25),
            },
        }
        return jsonify(resp)
    except Exception as e:
        return jsonify({"error": str(e)}), 500


if __name__ == "__main__":
    port = int(os.environ.get("PORT", "5055"))
    app.run(host="127.0.0.1", port=port, debug=False)
