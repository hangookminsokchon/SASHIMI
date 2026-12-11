document.addEventListener("DOMContentLoaded", () => {
  // Grayscale navbar shrink on scroll
  const nav = document.getElementById("mainNav");
  const updateNav = () => {
    if (window.scrollY > 80) nav.classList.add("navbar-shrink");
    else nav.classList.remove("navbar-shrink");
  };
  window.addEventListener("scroll", updateNav);
  updateNav();

  // Switch between Single and Batch tabs from Navbar or Hero buttons
  const activateMode = mode => {
    const link = document.getElementById(mode === "batch" ? "tab-link-batch" : "tab-link-single");
    if (link && window.jQuery) {
      window.jQuery(link).tab("show");
    } else if (link) {
      link.click();
    }
  };
  ["nav-batch", "hero-btn-batch"].forEach(id => {
    const el = document.getElementById(id);
    if (el) el.addEventListener("click", () => activateMode("batch"));
  });
  ["nav-single", "hero-btn-single"].forEach(id => {
    const el = document.getElementById(id);
    if (el) el.addEventListener("click", () => activateMode("single"));
  });

  // Update Bootstrap custom-file-label with selected filename(s)
  document.querySelectorAll(".custom-file-input").forEach(inp => {
    inp.addEventListener("change", () => {
      const lbl = inp.nextElementSibling;
      if (!lbl) return;
      if (inp.files.length === 0) lbl.textContent = "Choose file";
      else if (inp.files.length === 1) lbl.textContent = inp.files[0].name;
      else lbl.textContent = `${inp.files.length} files selected`;
    });
  });

  // Sector controls toggle
  const featSel = document.getElementById("feature-select");
  const sectorBox = document.getElementById("sector-controls");
  const syncSector = () => sectorBox.classList.toggle("d-none", featSel.value !== "K_sector");
  featSel.addEventListener("change", syncSector);
  syncSector();

  function escapeHtml(s) {
    if (s === null || s === undefined) return "";
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }

  function formatCell(v) {
    if (v === null || v === undefined || v === "" || v === "NA") return "NA";
    if (!isNaN(Number(v)) && String(v).includes(".") && Math.abs(Number(v)) > 0) {
      const n = Number(v);
      if (Math.abs(n) < 0.001) return n.toExponential(2);
      return Number.isInteger(n) ? String(n) : n.toFixed(4).replace(/\.?0+$/, "");
    }
    return escapeHtml(v);
  }

  function renderTable(containerId, tblData) {
    const el = document.getElementById(containerId);
    if (!tblData || !tblData.columns || tblData.columns.length === 0) {
      el.innerHTML = "<p class='p-3 text-muted mb-0 small'>No rows to display.</p>";
      return;
    }
    const cols = tblData.columns;
    let html = "<table class='table table-striped table-sm mb-0'><thead><tr>" +
      cols.map(c => `<th>${escapeHtml(c)}</th>`).join("") + "</tr></thead><tbody>";
    for (const row of tblData.rows) {
      html += "<tr>" + cols.map(c => `<td>${formatCell(row[c])}</td>`).join("") + "</tr>";
    }
    html += "</tbody></table>";
    if (tblData.total_rows > tblData.rows.length) {
      html += `<div class="p-2 small text-muted bg-light border-top">Showing first ${tblData.rows.length} of ${tblData.total_rows} rows. Download CSV for full table.</div>`;
    }
    el.innerHTML = html;
  }

  function setStatus(id, msg, isError = false) {
    const el = document.getElementById(id);
    if (!msg) { el.classList.add("d-none"); return; }
    el.textContent = msg;
    el.className = "alert mt-4 " + (isError ? "alert-danger" : "alert-info");
  }

  // Single / Pairwise submission
  async function submitSingle(exampleMode = "") {
    const form = document.getElementById("single-form");
    const fd = new FormData(form);
    if (exampleMode) {
      fd.set("example_mode", exampleMode);
      if (exampleMode === "example_mark") {
        featSel.value = "K_mark";
        fd.set("feature", "K_mark");
        syncSector();
      }
    }
    setStatus("single-status", "Running spatial analysis...");
    try {
      const res = await fetch("/api/run_single", { method: "POST", body: fd });
      const data = await res.json();
      if (!res.ok) throw new Error(data.error || "Analysis failed");
      setStatus("single-status", data.topo_warning ? `Done (note: ${data.topo_warning})` : "Analysis completed.");

      const meta = data.meta;
      const pills = [];
      const ca = meta.pattern_a.counts;
      pills.push(`<span class="badge badge-light border px-3 py-2 m-1">Pattern A: ${ca.total} cells (T:${ca.tumor}, S:${ca.stromal}, I:${ca.immune}, aspect ${meta.pattern_a.aspect_ratio})</span>`);
      if (meta.has_b && meta.pattern_b) {
        const cb = meta.pattern_b.counts;
        pills.push(`<span class="badge badge-light border px-3 py-2 m-1">Pattern B: ${cb.total} cells (T:${cb.tumor}, S:${cb.stromal}, I:${cb.immune}, aspect ${meta.pattern_b.aspect_ratio})</span>`);
      }
      document.getElementById("single-counts").innerHTML = pills.join("");
      document.getElementById("img-pp").src = data.plots.point_patterns + "?t=" + Date.now();
      document.getElementById("img-func").src = data.plots.functional_plot + "?t=" + Date.now();
      document.getElementById("dl-func-csv").href = data.downloads.functional_csv;
      document.getElementById("dl-areal-csv").href = data.downloads.areal_csv;

      const noticeEl = document.getElementById("func-notice");
      if (meta.feature_status !== "ok" && meta.feature_message) {
        noticeEl.textContent = meta.feature_message;
        noticeEl.classList.remove("d-none");
      } else {
        noticeEl.classList.add("d-none");
      }

      renderTable("tbl-func", data.tables.functional);
      renderTable("tbl-areal", data.tables.areal);

      const topoCard = document.getElementById("single-topo-card");
      if (data.tables.topological) {
        topoCard.classList.remove("d-none");
        document.getElementById("dl-topo-csv").href = data.downloads.topological_csv;
        renderTable("tbl-topo", data.tables.topological);
      } else {
        topoCard.classList.add("d-none");
      }
      document.getElementById("single-results").classList.remove("d-none");
    } catch (err) {
      setStatus("single-status", err.message, true);
    }
  }

  document.getElementById("single-form").addEventListener("submit", e => {
    e.preventDefault();
    submitSingle("");
  });
  document.getElementById("btn-ex-ab").addEventListener("click", () => submitSingle("example_ab"));
  document.getElementById("btn-ex-mark").addEventListener("click", () => submitSingle("example_mark"));

  // Batch submission
  async function submitBatch(useExample = false) {
    const form = document.getElementById("batch-form");
    const fd = new FormData(form);
    if (useExample) fd.set("use_example", "1");
    setStatus("batch-status", "Extracting batch descriptors and running patient-level downstream analyses (10-30s)...");
    try {
      const res = await fetch("/api/run_batch", { method: "POST", body: fd });
      const data = await res.json();
      if (!res.ok) throw new Error(data.error || "Batch analysis failed");
      setStatus("batch-status", data.topo_warning ? `Batch complete (${data.topo_warning})` : "Batch cohort analysis complete.");

      const s = data.summary;
      const kpis = [
        ["Regions", s.n_regions],
        ["Patients", s.n_patients],
        ["Slides", s.n_slides],
        ["Features", s.n_features],
        ["Median Reliability", s.median_reliability !== null && s.median_reliability !== undefined ? Number(s.median_reliability).toFixed(2) : "N/A"],
        ["Group BH q < 0.05", s.has_group ? s.group_n_bh_lt_05 : "N/A"],
        ["Clinical CV C-Index", s.clinical_c_index !== null && s.clinical_c_index !== undefined ? Number(s.clinical_c_index).toFixed(3) : "N/A"],
      ];
      document.getElementById("batch-kpis").innerHTML = kpis.map(([k, v]) =>
        `<div class="col-6 col-md-3 col-lg mb-2"><div class="kpi-box"><div class="kpi-label">${k}</div><div class="kpi-val">${v}</div></div></div>`
      ).join("");

      document.getElementById("dl-batch-zip").href = data.downloads.bundle_zip;
      document.getElementById("dl-region-csv").href = data.downloads.region_csv;
      document.getElementById("dl-patient-csv").href = data.downloads.patient_csv;
      document.getElementById("dl-rel-csv").href = data.downloads.reliability_csv;

      const imgNb = document.getElementById("img-nb");
      if (data.plots.neighborhood_heatmap) {
        imgNb.src = data.plots.neighborhood_heatmap + "?t=" + Date.now();
        imgNb.classList.remove("d-none");
        document.getElementById("dl-nb-csv").href = data.downloads.neighborhood_csv;
      } else {
        imgNb.classList.add("d-none");
      }
      renderTable("tbl-nb", data.tables.neighborhood);

      const grpEmpty = document.getElementById("group-empty");
      const imgGrp = document.getElementById("img-group");
      if (s.has_group && data.plots.group_comparison) {
        grpEmpty.classList.add("d-none");
        imgGrp.src = data.plots.group_comparison + "?t=" + Date.now();
        imgGrp.classList.remove("d-none");
        document.getElementById("dl-group-csv").href = data.downloads.group_csv;
        document.getElementById("dl-group-csv").classList.remove("d-none");
      } else {
        grpEmpty.classList.remove("d-none");
        imgGrp.classList.add("d-none");
        document.getElementById("dl-group-csv").classList.add("d-none");
      }
      renderTable("tbl-group", data.tables.group);

      const survEmpty = document.getElementById("surv-empty");
      const imgSurv = document.getElementById("img-surv");
      if (s.has_survival && data.plots.survival_forest) {
        survEmpty.classList.add("d-none");
        imgSurv.src = data.plots.survival_forest + "?t=" + Date.now();
        imgSurv.classList.remove("d-none");
        document.getElementById("dl-surv-csv").href = data.downloads.survival_csv;
        document.getElementById("dl-surv-csv").classList.remove("d-none");
      } else {
        survEmpty.classList.remove("d-none");
        imgSurv.classList.add("d-none");
        document.getElementById("dl-surv-csv").classList.add("d-none");
      }
      renderTable("tbl-surv", data.tables.survival);

      renderTable("tbl-rel", data.tables.reliability);
      renderTable("tbl-patient", data.tables.patient);

      document.getElementById("batch-results").classList.remove("d-none");
    } catch (err) {
      setStatus("batch-status", err.message, true);
    }
  }

  document.getElementById("batch-form").addEventListener("submit", e => {
    e.preventDefault();
    submitBatch(false);
  });
  document.getElementById("btn-ex-batch").addEventListener("click", () => submitBatch(true));
});
