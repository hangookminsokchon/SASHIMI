# SASHIMI Web App V2 developer handoff

SASHIMI V2 is a Flask application that runs R and Python workers. It supports single-region analysis, comparison of two regions, and batch analysis of a patient cohort. This guide covers the 27 descriptors reviewed for the JIIM manuscript revision (`JDIM-D-26-05168`) and the steps to deploy the app on UTSW BioHPC.

## Run the app locally

Activate your Python environment and make sure `Rscript` is on your path. Run these commands from the repository root.

```bash
cd web_app
python3 -m pip install -r requirements.txt
Rscript R_dependencies.R
```

The app looks for GUDHI in the Python environment that runs Flask. If it cannot find GUDHI, it skips topology and returns a warning. Set either variable below if you need to select a specific interpreter. Replace the example paths with paths on your server.

```bash
export SASHIMI_TOPO_PYTHON=/path/to/python_with_gudhi
export SASHIMI_RSCRIPT=/path/to/Rscript
```

Run the test suite, then start the development server.

```bash
python3 tests/test_all.py
PORT=5055 python3 app.py
```

Open [http://127.0.0.1:5055](http://127.0.0.1:5055) and check the bundled synthetic examples.

| Action | Expected result |
| --- | --- |
| Select **Run Example A & B** under **Single / Pairwise Analysis**. | `areal_results.csv` contains one row per pattern and 46 columns, including `dataset`. |
| Select **Run 4-Col Mark Example (K_mark)**. | The app uses the numeric fourth column to compute the mark-weighted K function. |
| Select **Run Batch Example (24 Regions, 12 Patients)** under **Batch Cohort Analysis**. | The patient table contains 12 patients. Download `sashimi_batch_results.zip` to inspect the CSV tables and PNG plots. |

## Input files and cohort analysis

Use one CSV file per region. Include a header and put the columns in the order `x,y,type` or `x,y,type,mark`. The optional fourth column must be numeric for `K_mark`. With three columns, the app still computes all 45 areal statistics and displays a message if the user selects `K_mark`.

For a batch, upload multiple CSV files or a ZIP archive of region CSVs. The bundled example pairs [example_batch_regions.zip](examples/example_batch_regions.zip) with [example_batch_manifest.csv](examples/example_batch_manifest.csv).

### Link regions to patients

Supply an optional `manifest.csv` with one row per region. Use the following header for the full set of fields.

```csv
region_file,patient_id,slide_id,group,time,event,age,stage
```

Only `region_file` is required in the manifest. It must match the uploaded CSV filename. Supply `patient_id` and `slide_id` when regions share a patient or slide. The app substitutes the region filename for each missing ID. **Without a manifest, the app treats each region as a separate patient and slide.**

### Interpret the batch outputs

[downstream_stats.R](backend/r/downstream_stats.R) runs the analyses supported by the uploaded data.

- **Patient summaries and repeatability.** The worker averages regions within each slide, then averages slides within each patient. Each slide has equal weight in the patient mean. With sufficient repeated regions, it reports intraclass correlation coefficients (ICCs) and the reliability of patient means in `feature_reliability.csv`.
- **Tissue neighborhoods.** For each of the nine directed cell-type combinations, the worker measures the percentage of source cells with at least one target neighbor within the selected radius (default `r_nb = 0.015` in normalized units). It subtracts the percentage expected under random relabeling with fixed cell-type counts. The summary reports excess in percentage points with 95% patient-bootstrap confidence intervals. The 3 × 3 heatmap follows Figure 3 of the manuscript.
- **Group comparisons.** Supply `group` for at least two groups with at least two patients each. For two groups, the worker reports the Wilcoxon rank-sum test and Cohen’s d. For more groups, it reports the Kruskal–Wallis test and an eta-squared effect size.
- **Exploratory survival analysis.** Supply positive follow-up `time` and binary `event` values (1 for an event, 0 for censoring). Each Cox model requires at least 10 patients and 5 events with usable data. The worker standardizes each feature and includes `age` and `stage` when eligible. Outputs include hazard ratios, 95% confidence intervals, likelihood-ratio p-values, a cross-validated C-index using up to five folds, and a forest plot.

For group and survival analyses, the worker reports Holm-adjusted p-values within each feature family and Benjamini–Hochberg q-values across all features tested in that analysis.

## Changes from the [original web app](https://lce.biohpc.swmed.edu/sashimi/)

### Spatial and areal descriptors

The code uses T for tumor cells, S for stromal cells, and I for immune cells.

| Function | V2 behavior |
| --- | --- |
| `normalize_coords` | Shifts the region to the origin and divides both axes by $L = \max(w,h)$. The transformed `owin` observation window preserves the aspect ratio of rectangular regions. |
| `bhattacharyya` | Aligns corresponding tiles on a 20 × 20 grid and computes $\sum_i \sqrt{p_i q_i}$ from the two normalized distributions of cell counts across tiles. This removes the dependency on `dispRity::bhatt.coeff`. |
| `join_count_stats` | Adds all 12 join counts to `areal_results.csv`. Each cell type has four columns with the prefixes `JC.pp`, `JC.pq`, `JC.qq`, and `JC.total`. |
| `K_sector` | Calls `spatstat.explore::Ksector` with `begin`, `end`, and `units = "degrees"` by default. The default sector spans −30° to 30°. |
| `MarkConnect_cross` | Uses seed `20261128` for subsampling and restores the previous random number generator state on exit. |
| `F_single`, `F_cross` | Compute the empty-space distribution for each target cell type. |
| `K_mark` | Calls `Kmark` when the input includes numeric marks. |
| `G_cross`, `J_cross`, `PairCorrelation_cross` | Compute all six directions between distinct types (T → S, S → T, T → I, I → T, S → I, I → S). |

### Witness complexes

The web app computes witness complexes for the three pairs described in the manuscript (tumor–immune, tumor–stromal, and immune–stromal). It omits the experimental cubical complex calculations.

- The default seed is `2026`. Single-region web requests and both command-line modes average 10 draws by default. The batch web form defaults to 3 draws. Users can adjust the draw count in either form.
- With `open_bars="cap"`, the worker retains H₁ intervals still open at the filtration limit and caps them at $\alpha^2 = 0.1$.
- Let $N$ be the larger of the two cell counts. The initial sample size per type is $\lfloor N/10 \rfloor$ for $N \le 2000$ and 200 otherwise. The worker bounds the sample size between 3 and the smaller cell count. It skips the pair if either type has fewer than 3 cells.

### Interface and cleanup

The page retains the original Start Bootstrap Grayscale v6.0.3 layout, Bootstrap 4.5.3, the `#64a19d` theme color, and the Varela Round and Nunito fonts. The header displays the manuscript title, *Spatial Analysis for Segmented Histopathology Images: Methods and Implementation*. The Online Analysis section now includes a batch workflow, and the Descriptors section documents all 27 descriptors and the input formats.

The feature menu no longer lists the incomplete or undocumented prototypes `I_cross`, `K_scaled`, `K_local`, or `K_cross_local`. The R worker no longer calls the hard-coded `save.image()` at the end of `areal_features.R`.

## File guide

All paths are relative to `web_app/`.

| File | Responsibility |
| --- | --- |
| [app.py](app.py) | Flask routes for analysis, examples, and result downloads |
| [requirements.txt](requirements.txt), [R_dependencies.R](R_dependencies.R) | Python dependencies and the R package installer |
| [helpers.R](backend/r/helpers.R) | CSV parsing, coordinate normalization, and assembly of the 45 areal statistics |
| [areal_features.R](backend/r/areal_features.R) | Grid-based and other areal statistics |
| [functional_features.R](backend/r/functional_features.R) | Wrappers for the 15 functional descriptors |
| [single_runner.R](backend/r/single_runner.R) | Single-region and pairwise analyses |
| [batch_runner.R](backend/r/batch_runner.R) | Region-level features, averages over distance bands, and tissue neighborhoods |
| [downstream_stats.R](backend/r/downstream_stats.R) | Patient aggregation, repeatability, cohort analyses, and plots |
| [topological_features.py](backend/python/topological_features.py), [topo_runner.py](backend/python/topo_runner.py) | Witness complex computation and the single and batch command-line entry points |
| [examples/](examples/) | Synthetic single-region, pairwise, marked, and batch inputs |
| [index.html](templates/index.html), [style.css](static/style.css), [app.js](static/app.js) | Page layout, styling, forms, and result displays |
| [test_all.py](tests/test_all.py) | Automated feature and API tests |

## Deploy on UTSW BioHPC

Run Gunicorn from `web_app/`. The following example starts four workers on port 8000 with a 300-second timeout.

```bash
gunicorn -w 4 -t 300 -b 0.0.0.0:8000 app:app
```

Before going live, check the following settings.

- **Timeouts.** Requests wait for the analysis workers to finish. A batch can exceed 300 seconds, especially with topology enabled. Test a representative batch and adjust both Gunicorn and reverse proxy timeouts to cover the full request.
- **URL prefix.** If the gateway mounts the app at `/sashimi/`, check the root-relative paths in `static/app.js`, `templates/index.html`, and `app.py`. Verify that `/api/`, `/download/example/`, and `/jobs/` requests reach the app through the gateway.
- **Verification code.** The single-analysis form in `templates/index.html` contains a commented placeholder for `captcha.php`. If the site requires the four-character CAPTCHA, connect the form to the gateway and verify that the server checks the code.
- **Job files.** The app stores inputs and results under `jobs/`. Give the service account write access and schedule cleanup of completed jobs according to the site's retention policy, for example after 24 hours.
