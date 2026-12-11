#!/usr/bin/env Rscript
# Single / Pairwise spatial analysis worker for SASHIMI Web V2.

suppressPackageStartupMessages({
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0 || idx[1] >= length(args)) return(default)
  args[idx[1] + 1]
}

input_a <- get_arg("--input-a")
input_b <- get_arg("--input-b", "")
feature <- get_arg("--feature", "K_single")
sector_begin <- as.numeric(get_arg("--sector-begin", "-30"))
sector_end   <- as.numeric(get_arg("--sector-end", "30"))
out_dir <- get_arg("--out-dir")

if (is.null(input_a) || is.null(out_dir)) {
  stop("Usage: single_runner.R --input-a <csv> [--input-b <csv>] --feature <name> --out-dir <dir>")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Resolve script directory
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(gsub("~\\+~", " ", sub("^--file=", "", file_arg[1])))) else getwd()

source(file.path(script_dir, "helpers.R"))
source(file.path(script_dir, "areal_features.R"))
source(file.path(script_dir, "functional_features.R"))

prep_one <- function(path) {
  raw <- read_point_pattern_csv(path)
  norm <- normalize_coords(raw)
  std  <- standardize_cell_types(norm)
  ppps <- prepare_point_patterns(std)
  win  <- attr(norm, "window")
  list(
    raw = raw,
    std = std,
    ppps = ppps,
    win = win,
    counts = list(
      total = nrow(std),
      tumor = npoints(ppps$Tumor),
      stromal = npoints(ppps$Stromal),
      immune = npoints(ppps$Immune)
    ),
    aspect_ratio = round(diff(win$xrange) / max(diff(win$yrange), 1e-9), 4),
    has_numeric_mark = isTRUE(ppps$has_numeric_mark)
  )
}

A <- prep_one(input_a)
has_b <- nzchar(trimws(input_b)) && file.exists(input_b)
B <- if (has_b) prep_one(input_b) else NULL

# 1. Point-pattern plot
pp_png <- file.path(out_dir, "point_patterns.png")
type_cols <- c("tumor" = "#2ca25f", "stroma" = "#e6550d", "lymphocyte" = "#252525")
type_labels <- c("tumor" = "Tumor", "stroma" = "Stromal", "lymphocyte" = "Immune")

plot_one_pp <- function(obj, title_txt) {
  df <- obj$std
  win <- obj$win
  cols <- type_cols[df$type]
  plot(df$x, df$y, col = cols, pch = 16, cex = 0.45, asp = 1,
       xlim = win$xrange, ylim = win$yrange,
       xlab = "Normalized x", ylab = "Normalized y", main = title_txt,
       las = 1, bty = "l")
  rect(win$xrange[1], win$yrange[1], win$xrange[2], win$yrange[2], border = "#888888", lty = 2)
  legend("topright", legend = unname(type_labels), col = unname(type_cols),
         pch = 16, pt.cex = 0.9, bg = "white", cex = 0.85)
}

png(pp_png, width = if (has_b) 11 else 6.2, height = 5.2, units = "in", res = 220)
par(mfrow = c(1, if (has_b) 2 else 1), mar = c(4, 4, 2.8, 1))
plot_one_pp(A, "Pattern A (Aspect-Preserved)")
if (has_b) plot_one_pp(B, "Pattern B (Aspect-Preserved)")
dev.off()

# 2. Areal features (all 45 columns)
areal_a <- cbind(dataset = "Pattern_A", calculate_areal_feature(A$raw))
areal_df <- if (has_b) {
  rbind(areal_a, cbind(dataset = "Pattern_B", calculate_areal_feature(B$raw)))
} else {
  areal_a
}
areal_csv <- file.path(out_dir, "areal_results.csv")
write.csv(areal_df, areal_csv, row.names = FALSE)

# 3. Selected functional descriptor
eval_func <- function(obj, feat) {
  T <- obj$ppps$Tumor; S <- obj$ppps$Stromal; L <- obj$ppps$Immune
  switch(feat,
    "K_single" = K_single(T, S, L),
    "L_single" = L_single(T, S, L),
    "K_sector" = K_sector(T, S, L, begin = sector_begin, end = sector_end),
    "K_cross"  = K_cross(T, S, L),
    "L_cross"  = L_cross(T, S, L),
    "K_mark"   = K_mark(obj$ppps$AllNumeric),
    "G_single" = G_single(T, S, L),
    "F_single" = F_single(T, S, L),
    "J_single" = J_single(T, S, L),
    "G_cross"  = G_cross(T, S, L, directed = TRUE),
    "F_cross"  = F_cross(T, S, L),
    "J_cross"  = J_cross(T, S, L, directed = TRUE),
    "PairCorrelation" = PairCorrelation(T, S, L),
    "PairCorrelation_cross" = PairCorrelation_cross(T, S, L, directed = TRUE),
    "MarkConnect_cross" = MarkConnect_cross(T, S, L),
    stop(paste("Unknown functional feature:", feat))
  )
}

extract_fv_df <- function(fv_obj, ds_label, curve_name) {
  if (is.null(fv_obj) || !inherits(fv_obj, "fv")) return(NULL)
  df <- as.data.frame(fv_obj)
  r_vals <- df[["r"]]
  # Preferred estimate column order
  est_candidates <- setdiff(names(df), c("r", "theo"))
  pref <- c("iso", "km", "trans", "rs", "han", "border", "un")
  hit <- pref[pref %in% est_candidates]
  est_col <- if (length(hit) > 0) hit[1] else est_candidates[1]
  theo_vals <- if ("theo" %in% names(df)) df[["theo"]] else rep(NA_real_, length(r_vals))
  data.frame(
    dataset = ds_label,
    curve = curve_name,
    r = r_vals,
    estimate = df[[est_col]],
    theo = theo_vals,
    estimator = est_col,
    stringsAsFactors = FALSE
  )
}

func_csv <- file.path(out_dir, "functional_results.csv")
func_png <- file.path(out_dir, "functional_plot.png")
feature_status <- "ok"
feature_message <- ""

if (feature == "K_mark" && !A$has_numeric_mark && (!has_b || !B$has_numeric_mark)) {
  feature_status <- "requires_numeric_mark"
  feature_message <- "Mark-weighted K requires a 4th numeric column (e.g., nuclear area) in the uploaded CSV. All 45 areal scalar descriptors were still computed."
  write.csv(data.frame(dataset = character(0), curve = character(0), r = numeric(0),
                       estimate = numeric(0), theo = numeric(0), estimator = character(0)),
            func_csv, row.names = FALSE)
  png(func_png, width = 8, height = 3.2, units = "in", res = 180)
  par(mar = c(1, 1, 1, 1), bg = "white")
  plot.new()
  text(0.5, 0.55, "Mark-weighted K requires a 4th numeric column (e.g., nuclear area).", cex = 1.1, font = 2)
  text(0.5, 0.35, "Try the bundled 4-column example CSV or upload a CSV with columns: x, y, type, mark.", cex = 0.95, col = "#555555")
  dev.off()
} else {
  res_a <- eval_func(A, feature)
  res_b <- if (has_b) eval_func(B, feature) else NULL

  rows_list <- list()
  for (nm in names(res_a)) {
    sub <- extract_fv_df(res_a[[nm]], "Pattern_A", nm)
    if (!is.null(sub)) rows_list[[length(rows_list) + 1]] <- sub
  }
  if (has_b && !is.null(res_b)) {
    for (nm in names(res_b)) {
      sub <- extract_fv_df(res_b[[nm]], "Pattern_B", nm)
      if (!is.null(sub)) rows_list[[length(rows_list) + 1]] <- sub
    }
  }
  func_df <- if (length(rows_list) > 0) do.call(rbind, rows_list) else data.frame(
    dataset = character(0), curve = character(0), r = numeric(0),
    estimate = numeric(0), theo = numeric(0), estimator = character(0)
  )
  write.csv(func_df, func_csv, row.names = FALSE)

  if (nrow(func_df) == 0) {
    feature_status <- "insufficient_cells"
    feature_message <- "Too few cells in one or more cell types to estimate the selected functional descriptor."
    png(func_png, width = 8, height = 3.2, units = "in", res = 180)
    plot.new(); text(0.5, 0.5, feature_message, cex = 1.0)
    dev.off()
  } else {
    # Plot curves cleanly
    plot_items <- list()
    for (nm in names(res_a)) {
      if (!is.null(res_a[[nm]])) plot_items[[length(plot_items) + 1]] <- list(ds = "Pattern A", nm = nm, fv = res_a[[nm]])
    }
    if (has_b && !is.null(res_b)) {
      for (nm in names(res_b)) {
        if (!is.null(res_b[[nm]])) plot_items[[length(plot_items) + 1]] <- list(ds = "Pattern B", nm = nm, fv = res_b[[nm]])
      }
    }
    n_plots <- length(plot_items)
    ncol_p <- min(3L, max(1L, n_plots))
    if (has_b && length(names(res_a)) == 6) ncol_p <- 3L
    nrow_p <- ceiling(n_plots / ncol_p)
    png(func_png, width = max(6.5, 3.8 * ncol_p), height = max(3.6, 3.3 * nrow_p), units = "in", res = 200)
    par(mfrow = c(nrow_p, ncol_p), mar = c(4, 4.2, 2.8, 1))
    for (item in plot_items) {
      d <- extract_fv_df(item$fv, item$ds, item$nm)
      yr <- range(c(d$estimate, d$theo), finite = TRUE)
      if (!all(is.finite(yr))) yr <- c(0, 1)
      plot(d$r, d$estimate, type = "l", lwd = 2, col = "#1f6f68",
           ylim = yr, xlab = "Normalized r", ylab = item$nm,
           main = paste0(item$ds, ": ", item$nm), las = 1, bty = "l")
      if (any(is.finite(d$theo))) {
        lines(d$r, d$theo, col = "#d95f02", lwd = 1.6, lty = 2)
        legend("topleft", legend = c(paste0("Observed (", d$estimator[1], ")"), "Reference (CSR / Indep.)"),
               col = c("#1f6f68", "#d95f02"), lty = c(1, 2), lwd = c(2, 1.6), bty = "n", cex = 0.78)
      }
    }
    dev.off()
  }
}

meta <- list(
  feature = feature,
  feature_status = feature_status,
  feature_message = feature_message,
  has_b = has_b,
  pattern_a = list(counts = A$counts, aspect_ratio = A$aspect_ratio, has_numeric_mark = A$has_numeric_mark),
  pattern_b = if (has_b) list(counts = B$counts, aspect_ratio = B$aspect_ratio, has_numeric_mark = B$has_numeric_mark) else NULL,
  areal_columns = ncol(areal_df) - 1L,
  files = list(
    point_patterns = "point_patterns.png",
    areal_csv = "areal_results.csv",
    functional_csv = "functional_results.csv",
    functional_plot = "functional_plot.png"
  )
)
writeLines(toJSON(meta, auto_unbox = TRUE, pretty = TRUE), file.path(out_dir, "meta.json"))
