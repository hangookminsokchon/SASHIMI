# Description: Shared I/O, coordinate rescaling, cell-type standardization,
#   and areal feature aggregation helpers for SASHIMI Web V2.
# Dependencies: spatstat, spdep, ape, dplyr
#-------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(spatstat)
  library(spdep)
  library(ape)
  library(dplyr)
})

#' Read a 3-column (x, y, type) or 4-column (x, y, type, mark) CSV file.
#' Preserves numeric 4th column as `mark` when present and numeric.
read_point_pattern_csv <- function(path) {
  df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(df) < 3) {
    stop("Input CSV must have at least 3 columns (x, y, cell_type).")
  }
  out <- data.frame(
    x = suppressWarnings(as.numeric(df[[1]])),
    y = suppressWarnings(as.numeric(df[[2]])),
    type = as.character(df[[3]]),
    stringsAsFactors = FALSE
  )
  if (ncol(df) >= 4) {
    m <- suppressWarnings(as.numeric(df[[4]]))
    if (any(!is.na(m))) {
      out$mark <- m
    }
  }
  keep <- is.finite(out$x) & is.finite(out$y) & !is.na(out$type) & nzchar(trimws(out$type))
  if ("mark" %in% names(out)) {
    keep <- keep & is.finite(out$mark)
  }
  out <- out[keep, , drop = FALSE]
  if (nrow(out) == 0) {
    stop("No valid rows with numeric coordinates and cell-type labels found.")
  }
  out
}

#' Standardize Cell Type Names
#' Maps variations of tumor, stromal/stroma, and immune/lymphocyte to
#' canonical labels ('tumor', 'stroma', 'lymphocyte').
standardize_cell_types <- function(df) {
  w <- attr(df, "window")
  df$type <- trimws(as.character(df$type))

  stroma_pattern <- grepl("stroma", df$type, ignore.case = TRUE)
  df$type[stroma_pattern] <- "stroma"

  tumor_pattern <- grepl("tumor|basal", df$type, ignore.case = TRUE)
  df$type[tumor_pattern] <- "tumor"

  immune_pattern <- grepl("lymphocyte|immune", df$type, ignore.case = TRUE)
  df$type[immune_pattern] <- "lymphocyte"

  valid_types <- c("tumor", "stroma", "lymphocyte")
  unmatched <- !df$type %in% valid_types
  if (any(unmatched)) {
    df <- df[!unmatched, , drop = FALSE]
  }
  if (!is.null(w)) attr(df, "window") <- w
  df
}

#' Normalize Coordinates Without Changing the Aspect Ratio
#' Shifts the region to the origin and divides both axes by L = max(w, h).
normalize_coords <- function(df, window = NULL) {
  if (is.null(window)) window <- owin(range(df$x), range(df$y))
  if (!is.owin(window)) window <- owin(window[1:2], window[3:4])
  x0 <- window$xrange[1]
  y0 <- window$yrange[1]
  dx <- diff(window$xrange)
  dy <- diff(window$yrange)
  L <- max(dx, dy)
  if (!is.finite(L) || L <= 0) L <- 1.0
  df$x <- (df$x - x0) / L
  df$y <- (df$y - y0) / L
  attr(df, "window") <- if (is.rectangle(window)) {
    owin((window$xrange - x0) / L, (window$yrange - y0) / L)
  } else {
    affine(window, mat = diag(1 / L, 2), vec = -c(x0, y0) / L)
  }
  df
}

#' Prepare spatstat ppp Objects for Tumor, Stromal, and Immune Cells
#' Also returns AllNumeric (`ppp` with numeric marks) if `mark` column exists.
prepare_point_patterns <- function(df, win = attr(df, "window")) {
  if (is.null(win)) win <- owin(c(0, 1), c(0, 1))
  df <- standardize_cell_types(df)
  res <- list(
    Tumor   = ppp(df$x[df$type == "tumor"],      df$y[df$type == "tumor"],      window = win),
    Stromal = ppp(df$x[df$type == "stroma"],     df$y[df$type == "stroma"],     window = win),
    Immune  = ppp(df$x[df$type == "lymphocyte"], df$y[df$type == "lymphocyte"], window = win),
    has_numeric_mark = ("mark" %in% names(df)) && is.numeric(df$mark) && all(is.finite(df$mark))
  )
  if (res$has_numeric_mark && nrow(df) > 0) {
    res$AllNumeric <- ppp(df$x, df$y, window = win, marks = as.numeric(df$mark))
  }
  res
}

#' Master Pipeline: Calculate All 45 Areal Scalar Features
calculate_areal_feature <- function(raw_df, window = NULL) {
  raw_df <- normalize_coords(raw_df, window = window)
  raw_df <- standardize_cell_types(raw_df)
  ppps <- prepare_point_patterns(raw_df)

  df_moran <- moran_I(ppps$Tumor,  ppps$Stromal, ppps$Immune)
  df_geary <- geary_C(ppps$Tumor,  ppps$Stromal, ppps$Immune)
  df_lee   <- lee_L(ppps$Tumor,    ppps$Stromal, ppps$Immune)
  df_mh    <- morisita_horn(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_bc    <- bhattacharyya(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_ce    <- clark_evans(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_qc    <- quadrat_scalar_stats(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_jacc  <- jaccard_index(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_dice  <- dice_sorensen_index(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_cos   <- cosine_similarity(ppps$Tumor, ppps$Stromal, ppps$Immune)
  df_jc    <- join_count_stats(ppps$Tumor, ppps$Stromal, ppps$Immune)

  cbind(df_moran, df_geary, df_lee, df_mh, df_bc, df_ce,
        df_qc, df_jacc, df_dice, df_cos, df_jc)
}
