#!/usr/bin/env Rscript
# Multi-region Batch Feature & Neighborhood Extraction Worker for SASHIMI Web V2.

suppressPackageStartupMessages({
  library(spatstat)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0 || idx[1] >= length(args)) return(default)
  args[idx[1] + 1]
}

input_dir <- get_arg("--input-dir")
out_dir   <- get_arg("--out-dir")
do_areal  <- as.integer(get_arg("--compute-areal", "1")) == 1L
do_func   <- as.integer(get_arg("--compute-functional", "1")) == 1L
do_nb     <- as.integer(get_arg("--compute-neighborhood", "1")) == 1L
r_min     <- as.numeric(get_arg("--r-min", "0.005"))
r_max     <- as.numeric(get_arg("--r-max", "0.030"))
r_nb      <- as.numeric(get_arg("--r-nb", "0.015"))
min_cells <- as.integer(get_arg("--min-cells", "50"))

if (is.null(input_dir) || is.null(out_dir)) {
  stop("Usage: batch_runner.R --input-dir <dir> --out-dir <dir>")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])))) else getwd()

source(file.path(script_dir, "helpers.R"))
source(file.path(script_dir, "areal_features.R"))
source(file.path(script_dir, "functional_features.R"))

csv_files <- sort(list.files(input_dir, pattern = "\\.[Cc][Ss][Vv]$", full.names = TRUE))
if (length(csv_files) == 0) {
  stop(paste("No CSV files found in", input_dir))
}

r_grid <- seq(0, r_max, by = 0.001)
band_idx <- which(r_grid >= r_min - 1e-12 & r_grid <= r_max + 1e-12)

band_mean <- function(fv_obj, col_pref = c("trans", "iso", "km", "rs", "han")) {
  if (is.null(fv_obj) || !inherits(fv_obj, "fv")) return(NA_real_)
  df <- as.data.frame(fv_obj)
  cands <- setdiff(names(df), c("r", "theo"))
  hit <- col_pref[col_pref %in% cands]
  col <- if (length(hit) > 0) hit[1] else cands[1]
  vals <- df[[col]][band_idx]
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0) NA_real_ else mean(vals)
}

safe_call <- function(expr) {
  tryCatch(expr, error = function(e) NULL)
}

compute_neighborhood_row <- function(ppps, fname, r_nb, min_cells) {
  T <- ppps$Tumor; S <- ppps$Stromal; L <- ppps$Immune
  marks(T) <- "T"; marks(S) <- "S"; marks(L) <- "I"
  all_ppp <- superimpose(T, S, L, W = T$window)
  N <- npoints(all_ppp)
  types <- c("T", "S", "I")
  counts <- c(T = npoints(T), S = npoints(S), I = npoints(L))

  res <- list(region_file = fname)
  if (N < 3) {
    for (a in types) for (b in types) {
      res[[paste0("nb_obs_", a, "_to_", b)]] <- NA_real_
      res[[paste0("nb_exp_", a, "_to_", b)]] <- NA_real_
      res[[paste0("nb_excess_", a, "_to_", b)]] <- NA_real_
    }
    return(as.data.frame(res, stringsAsFactors = FALSE))
  }

  cp <- closepairs(all_ppp, rmax = r_nb, twice = TRUE, what = "indices")
  mk <- as.character(marks(all_ppp))
  # k_all[i]: total neighbors (other cells) within r_nb
  k_all <- tabulate(cp$i, nbins = N)

  # Helper: exact hypergeometric probability that a node with k neighbors has >=1 target among m targets out of M_avail
  hyp_any <- function(k_vec, m, M_avail) {
    if (m <= 0 || M_avail <= 0) return(rep(0, length(k_vec)))
    # P(X >= 1) = 1 - C(M_avail - k, m) / C(M_avail, m)
    p0 <- ifelse(M_avail - k_vec < m, 0,
                 exp(lchoose(M_avail - k_vec, m) - lchoose(M_avail, m)))
    1 - p0
  }

  for (a in types) {
    idx_a <- which(mk == a)
    for (b in types) {
      if (counts[a] < min_cells || counts[b] < min_cells) {
        obs_pct <- NA_real_; exp_pct <- NA_real_; exc_pct <- NA_real_
      } else {
        # Observed: anchor i in idx_a has >=1 neighbor j with mk[j] == b
        has_b <- logical(N)
        hit_edges <- which(mk[cp$j] == b)
        if (length(hit_edges) > 0) {
          has_b[unique(cp$i[hit_edges])] <- TRUE
        }
        obs_pct <- 100 * mean(has_b[idx_a])
        m_target <- if (a == b) counts[b] - 1L else counts[b]
        exp_pct <- 100 * mean(hyp_any(k_all, m_target, N - 1L))
        exc_pct <- obs_pct - exp_pct
      }
      res[[paste0("nb_obs_", a, "_to_", b)]] <- obs_pct
      res[[paste0("nb_exp_", a, "_to_", b)]] <- exp_pct
      res[[paste0("nb_excess_", a, "_to_", b)]] <- exc_pct
    }
  }
  as.data.frame(res, stringsAsFactors = FALSE)
}

feat_rows <- vector("list", length(csv_files))
nb_rows   <- vector("list", length(csv_files))

for (k in seq_along(csv_files)) {
  fpath <- csv_files[k]
  fname <- basename(fpath)

  raw <- read_point_pattern_csv(fpath)
  norm <- normalize_coords(raw)
  std  <- standardize_cell_types(norm)
  ppps <- prepare_point_patterns(std)
  win  <- attr(norm, "window")

  nT <- npoints(ppps$Tumor); nS <- npoints(ppps$Stromal); nI <- npoints(ppps$Immune)
  row <- list(
    region_file = fname,
    n_total = nrow(std),
    n_tumor = nT,
    n_stromal = nS,
    n_immune = nI,
    prop_tumor = if (nrow(std) > 0) nT / nrow(std) else NA_real_,
    prop_stromal = if (nrow(std) > 0) nS / nrow(std) else NA_real_,
    prop_immune = if (nrow(std) > 0) nI / nrow(std) else NA_real_,
    aspect_ratio = diff(win$xrange) / max(diff(win$yrange), 1e-9)
  )

  # Areal descriptors (45 columns)
  if (do_areal) {
    ar <- calculate_areal_feature(raw)
    # Enforce min_cells eligibility cleanly
    single_map <- list(T = nT >= min_cells, S = nS >= min_cells, I = nI >= min_cells)
    for (nm in names(ar)) {
      ok <- TRUE
      if (grepl("\\.T$|\\.T\\.|^T\\.", nm)) ok <- ok && single_map$T
      if (grepl("\\.S$|\\.S\\.|^S\\.", nm)) ok <- ok && single_map$S
      if (grepl("\\.I$|\\.I\\.|^L\\.", nm)) ok <- ok && single_map$I
      if (grepl("\\.TS$", nm)) ok <- single_map$T && single_map$S
      if (grepl("\\.TI$", nm)) ok <- single_map$T && single_map$I
      if (grepl("\\.IS$", nm)) ok <- single_map$I && single_map$S
      row[[nm]] <- if (ok) ar[[nm]][1] else NA_real_
    }
  }

  # Functional band-mean descriptors
  if (do_func) {
    T <- ppps$Tumor; S <- ppps$Stromal; L <- ppps$Immune
    marks(T) <- "T"; marks(S) <- "S"; marks(L) <- "I"
    all_ppp <- superimpose(T, S, L, W = T$window)
    all_ppp <- ppp(all_ppp$x, all_ppp$y, window = all_ppp$window, marks = factor(all_ppp$marks))

    okT <- nT >= min_cells; okS <- nS >= min_cells; okI <- nI >= min_cells

    # Single-type K, L, G, F, J, PCF
    row$K.T   <- if (okT) band_mean(safe_call(spatstat.explore::Kest(T, r = r_grid, correction = "Ripley")), c("iso")) else NA_real_
    row$K.S   <- if (okS) band_mean(safe_call(spatstat.explore::Kest(S, r = r_grid, correction = "Ripley")), c("iso")) else NA_real_
    row$K.I   <- if (okI) band_mean(safe_call(spatstat.explore::Kest(L, r = r_grid, correction = "Ripley")), c("iso")) else NA_real_

    row$L.T   <- if (okT) band_mean(safe_call(spatstat.explore::Lest(T, r = r_grid, correction = "Ripley")), c("iso")) else NA_real_
    row$L.S   <- if (okS) band_mean(safe_call(spatstat.explore::Lest(S, r = r_grid, correction = "Ripley")), c("iso")) else NA_real_
    row$L.I   <- if (okI) band_mean(safe_call(spatstat.explore::Lest(L, r = r_grid, correction = "Ripley")), c("iso")) else NA_real_

    # Directional K anisotropy: horizontal (-30..30) minus vertical (60..120), translation correction
    ksec_diff <- function(X) {
      kh <- safe_call(spatstat.explore::Ksector(X, begin = -30, end = 30, units = "degrees", r = r_grid, correction = "translate"))
      kv <- safe_call(spatstat.explore::Ksector(X, begin = 60, end = 120, units = "degrees", r = r_grid, correction = "translate"))
      vh <- band_mean(kh, c("trans"))
      vv <- band_mean(kv, c("trans"))
      if (is.na(vh) || is.na(vv)) NA_real_ else vh - vv
    }
    row$Ksector.T <- if (okT) ksec_diff(T) else NA_real_
    row$Ksector.S <- if (okS) ksec_diff(S) else NA_real_
    row$Ksector.I <- if (okI) ksec_diff(L) else NA_real_

    row$G.T   <- if (okT) band_mean(safe_call(spatstat.explore::Gest(T, r = r_grid)), c("km", "rs")) else NA_real_
    row$G.S   <- if (okS) band_mean(safe_call(spatstat.explore::Gest(S, r = r_grid)), c("km", "rs")) else NA_real_
    row$G.I   <- if (okI) band_mean(safe_call(spatstat.explore::Gest(L, r = r_grid)), c("km", "rs")) else NA_real_

    row$F.T   <- if (okT) band_mean(safe_call(spatstat.explore::Fest(T, r = r_grid)), c("km", "rs")) else NA_real_
    row$F.S   <- if (okS) band_mean(safe_call(spatstat.explore::Fest(S, r = r_grid)), c("km", "rs")) else NA_real_
    row$F.I   <- if (okI) band_mean(safe_call(spatstat.explore::Fest(L, r = r_grid)), c("km", "rs")) else NA_real_

    row$J.T   <- if (okT) band_mean(safe_call(spatstat.explore::Jest(T, r = r_grid)), c("km", "rs")) else NA_real_
    row$J.S   <- if (okS) band_mean(safe_call(spatstat.explore::Jest(S, r = r_grid)), c("km", "rs")) else NA_real_
    row$J.I   <- if (okI) band_mean(safe_call(spatstat.explore::Jest(L, r = r_grid)), c("km", "rs")) else NA_real_

    row$PCF.T <- if (okT) band_mean(safe_call(spatstat.explore::pcf(T, r = r_grid, correction = "translate")), c("trans")) else NA_real_
    row$PCF.S <- if (okS) band_mean(safe_call(spatstat.explore::pcf(S, r = r_grid, correction = "translate")), c("trans")) else NA_real_
    row$PCF.I <- if (okI) band_mean(safe_call(spatstat.explore::pcf(L, r = r_grid, correction = "translate")), c("trans")) else NA_real_

    # Cross-type K, L (symmetric)
    row$Kcross.TS <- if (okT && okS) band_mean(safe_call(spatstat.explore::Kcross(all_ppp, i = "T", j = "S", r = r_grid, correction = "translate")), c("trans")) else NA_real_
    row$Kcross.TI <- if (okT && okI) band_mean(safe_call(spatstat.explore::Kcross(all_ppp, i = "T", j = "I", r = r_grid, correction = "translate")), c("trans")) else NA_real_
    row$Kcross.IS <- if (okI && okS) band_mean(safe_call(spatstat.explore::Kcross(all_ppp, i = "I", j = "S", r = r_grid, correction = "translate")), c("trans")) else NA_real_

    row$Lcross.TS <- if (okT && okS) band_mean(safe_call(spatstat.explore::Lcross(all_ppp, i = "T", j = "S", r = r_grid, correction = "translate")), c("trans")) else NA_real_
    row$Lcross.TI <- if (okT && okI) band_mean(safe_call(spatstat.explore::Lcross(all_ppp, i = "T", j = "I", r = r_grid, correction = "translate")), c("trans")) else NA_real_
    row$Lcross.IS <- if (okI && okS) band_mean(safe_call(spatstat.explore::Lcross(all_ppp, i = "I", j = "S", r = r_grid, correction = "translate")), c("trans")) else NA_real_

    # Cross-type G, J, PCF (all 6 directed pairs)
    pairs6 <- list(
      c("T", "S"), c("S", "T"),
      c("T", "I"), c("I", "T"),
      c("S", "I"), c("I", "S")
    )
    ok_map <- list(T = okT, S = okS, I = okI)
    for (pr in pairs6) {
      a <- pr[1]; b <- pr[2]
      tag <- paste0(a, "_to_", b)
      okp <- ok_map[[a]] && ok_map[[b]]
      row[[paste0("Gcross.", tag)]]   <- if (okp) band_mean(safe_call(spatstat.explore::Gcross(all_ppp, i = a, j = b, r = r_grid)), c("km", "rs")) else NA_real_
      row[[paste0("Jcross.", tag)]]   <- if (okp) band_mean(safe_call(spatstat.explore::Jcross(all_ppp, i = a, j = b, r = r_grid)), c("km", "rs")) else NA_real_
      row[[paste0("PCFcross.", tag)]] <- if (okp) band_mean(safe_call(spatstat.explore::pcfcross(all_ppp, i = a, j = b, r = r_grid, correction = "translate")), c("trans")) else NA_real_
    }

    # Seeded Mark connection function
    mcf_res <- safe_call(MarkConnect_cross(ppps$Tumor, ppps$Stromal, ppps$Immune, r = r_grid))
    row$MCF.TS <- if (okT && okS && !is.null(mcf_res)) band_mean(mcf_res$cross.markconnect.TS, c("trans")) else NA_real_
    row$MCF.TI <- if (okT && okI && !is.null(mcf_res)) band_mean(mcf_res$cross.markconnect.TI, c("trans")) else NA_real_
    row$MCF.IS <- if (okI && okS && !is.null(mcf_res)) band_mean(mcf_res$cross.markconnect.IS, c("trans")) else NA_real_

    # Mark-weighted K if numeric 4th column is supplied
    if (isTRUE(ppps$has_numeric_mark)) {
      km_res <- safe_call(K_mark(ppps$AllNumeric, r = r_grid))
      row$Kmark.all <- if (!is.null(km_res)) band_mean(km_res$mark.K.all, c("iso")) else NA_real_
    }
  }

  feat_rows[[k]] <- as.data.frame(row, stringsAsFactors = FALSE)
  if (do_nb) {
    nb_rows[[k]] <- compute_neighborhood_row(ppps, fname, r_nb, min_cells)
  }
}

# Combine rows cleanly (handle optional columns like Kmark.all if present in subset)
bind_fill <- function(lst) {
  cols <- unique(unlist(lapply(lst, names)))
  do.call(rbind, lapply(lst, function(d) {
    miss <- setdiff(cols, names(d))
    for (m in miss) d[[m]] <- NA
    d[, cols, drop = FALSE]
  }))
}

feat_df <- bind_fill(feat_rows)
write.csv(feat_df, file.path(out_dir, "region_level_features.csv"), row.names = FALSE)

if (do_nb) {
  nb_df <- bind_fill(nb_rows)
  write.csv(nb_df, file.path(out_dir, "region_neighborhood.csv"), row.names = FALSE)
}

meta <- list(
  n_regions = length(csv_files),
  n_features = ncol(feat_df) - 1L,
  compute_areal = do_areal,
  compute_functional = do_func,
  compute_neighborhood = do_nb,
  r_min = r_min,
  r_max = r_max,
  r_nb = r_nb,
  min_cells = min_cells
)
writeLines(toJSON(meta, auto_unbox = TRUE, pretty = TRUE), file.path(out_dir, "batch_meta.json"))
