# Description: Unified spatial summary statistic functions for SASHIMI Web V2.
#   Covers all 15 functional descriptors described in the JIIM manuscript:
#     K_single, L_single, K_sector, K_cross, L_cross, K_mark,
#     G_single, F_single, J_single, G_cross, F_cross, J_cross,
#     PairCorrelation, PairCorrelation_cross, MarkConnect_cross.
# Dependencies: spatstat.explore, spatstat.geom
#-------------------------------------------------------------------------------

restore_rng_state <- function(old_seed) {
  if (is.null(old_seed)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  } else {
    assign(".Random.seed", old_seed, envir = globalenv())
  }
}

safe_fv <- function(expr) {
  tryCatch(expr, error = function(e) NULL)
}

build_multitype_ppp <- function(T, S, L) {
  marks(T) <- "T"; marks(S) <- "S"; marks(L) <- "L"
  all_ppp <- superimpose(T, S, L, W = T$window)
  ppp(all_ppp$x, all_ppp$y, window = all_ppp$window, marks = factor(all_ppp$marks))
}

#' Single-type Ripley's K-function
K_single <- function(T, S, L, r = NULL) {
  list(
    single.K.T = if (npoints(T) >= 3) safe_fv(spatstat.explore::Kest(T, r = r, correction = "Ripley")) else NULL,
    single.K.S = if (npoints(S) >= 3) safe_fv(spatstat.explore::Kest(S, r = r, correction = "Ripley")) else NULL,
    single.K.I = if (npoints(L) >= 3) safe_fv(spatstat.explore::Kest(L, r = r, correction = "Ripley")) else NULL
  )
}

#' Directional K-function (Sector K)
K_sector <- function(T, S, L, r = NULL, sector = NULL, begin = -30, end = 30) {
  units <- "degrees"
  if (!is.null(sector)) {
    begin <- sector[1]; end <- sector[2]; units <- "radians"
  }
  list(
    sector.K.T = if (npoints(T) >= 3) safe_fv(spatstat.explore::Ksector(T, begin = begin, end = end, units = units, r = r)) else NULL,
    sector.K.S = if (npoints(S) >= 3) safe_fv(spatstat.explore::Ksector(S, begin = begin, end = end, units = units, r = r)) else NULL,
    sector.K.I = if (npoints(L) >= 3) safe_fv(spatstat.explore::Ksector(L, begin = begin, end = end, units = units, r = r)) else NULL
  )
}

#' Cross-type K-function (symmetric pairs)
K_cross <- function(T, S, L, r = NULL) {
  all_ppp <- build_multitype_ppp(T, S, L)
  list(
    cross.K.TS = if (npoints(T) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Kcross(all_ppp, i = "T", j = "S", r = r, correction = "isotropic")) else NULL,
    cross.K.TI = if (npoints(T) >= 3 && npoints(L) >= 3) safe_fv(spatstat.explore::Kcross(all_ppp, i = "T", j = "L", r = r, correction = "isotropic")) else NULL,
    cross.K.IS = if (npoints(L) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Kcross(all_ppp, i = "L", j = "S", r = r, correction = "isotropic")) else NULL
  )
}

#' Mark-weighted K-function (requires numeric marks, e.g., nuclear area)
K_mark <- function(AllNumeric, r = NULL) {
  if (is.null(AllNumeric) || !is.ppp(AllNumeric) || !is.numeric(marks(AllNumeric)) || npoints(AllNumeric) < 3) {
    return(list(mark.K.all = NULL))
  }
  list(
    mark.K.all = safe_fv(spatstat.explore::Kmark(AllNumeric, f = function(m1, m2) m1 * m2, r = r, correction = "isotropic"))
  )
}

#' Besag's L-function (single-type)
L_single <- function(T, S, L, r = NULL) {
  list(
    single.L.T = if (npoints(T) >= 3) safe_fv(spatstat.explore::Lest(T, r = r, correction = "Ripley")) else NULL,
    single.L.S = if (npoints(S) >= 3) safe_fv(spatstat.explore::Lest(S, r = r, correction = "Ripley")) else NULL,
    single.L.I = if (npoints(L) >= 3) safe_fv(spatstat.explore::Lest(L, r = r, correction = "Ripley")) else NULL
  )
}

#' Cross-type L-function (symmetric pairs)
L_cross <- function(T, S, L, r = NULL) {
  all_ppp <- build_multitype_ppp(T, S, L)
  list(
    cross.L.TS = if (npoints(T) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Lcross(all_ppp, i = "T", j = "S", r = r, correction = "isotropic")) else NULL,
    cross.L.TI = if (npoints(T) >= 3 && npoints(L) >= 3) safe_fv(spatstat.explore::Lcross(all_ppp, i = "T", j = "L", r = r, correction = "isotropic")) else NULL,
    cross.L.IS = if (npoints(L) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Lcross(all_ppp, i = "L", j = "S", r = r, correction = "isotropic")) else NULL
  )
}

#' Empty-space F-function (single-type)
F_single <- function(T, S, L, r = NULL) {
  list(
    single.F.T = if (npoints(T) >= 3) safe_fv(spatstat.explore::Fest(T, r = r)) else NULL,
    single.F.S = if (npoints(S) >= 3) safe_fv(spatstat.explore::Fest(S, r = r)) else NULL,
    single.F.I = if (npoints(L) >= 3) safe_fv(spatstat.explore::Fest(L, r = r)) else NULL
  )
}

#' Cross-type Empty-space F-function (equals F of target type q)
F_cross <- function(T, S, L, r = NULL) {
  list(
    cross.F.toT = if (npoints(T) >= 3) safe_fv(spatstat.explore::Fest(T, r = r)) else NULL,
    cross.F.toS = if (npoints(S) >= 3) safe_fv(spatstat.explore::Fest(S, r = r)) else NULL,
    cross.F.toI = if (npoints(L) >= 3) safe_fv(spatstat.explore::Fest(L, r = r)) else NULL
  )
}

#' Nearest-Neighbor G-function (single-type)
G_single <- function(T, S, L, r = NULL) {
  list(
    single.G.T = if (npoints(T) >= 3) safe_fv(spatstat.explore::Gest(T, r = r)) else NULL,
    single.G.S = if (npoints(S) >= 3) safe_fv(spatstat.explore::Gest(S, r = r)) else NULL,
    single.G.I = if (npoints(L) >= 3) safe_fv(spatstat.explore::Gest(L, r = r)) else NULL
  )
}

#' Cross-type G-function (all 6 directed pairs by default)
G_cross <- function(T, S, L, r = NULL, directed = TRUE) {
  all_ppp <- build_multitype_ppp(T, S, L)
  res <- list(
    cross.G.T_to_S = if (npoints(T) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Gcross(all_ppp, i = "T", j = "S", r = r)) else NULL,
    cross.G.T_to_I = if (npoints(T) >= 3 && npoints(L) >= 3) safe_fv(spatstat.explore::Gcross(all_ppp, i = "T", j = "L", r = r)) else NULL,
    cross.G.I_to_S = if (npoints(L) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Gcross(all_ppp, i = "L", j = "S", r = r)) else NULL
  )
  if (isTRUE(directed)) {
    res$cross.G.S_to_T <- if (npoints(S) >= 3 && npoints(T) >= 3) safe_fv(spatstat.explore::Gcross(all_ppp, i = "S", j = "T", r = r)) else NULL
    res$cross.G.I_to_T <- if (npoints(L) >= 3 && npoints(T) >= 3) safe_fv(spatstat.explore::Gcross(all_ppp, i = "L", j = "T", r = r)) else NULL
    res$cross.G.S_to_I <- if (npoints(S) >= 3 && npoints(L) >= 3) safe_fv(spatstat.explore::Gcross(all_ppp, i = "S", j = "L", r = r)) else NULL
  }
  res
}

#' Single-type J-function
J_single <- function(T, S, L, r = NULL) {
  list(
    single.J.T = if (npoints(T) >= 3) safe_fv(spatstat.explore::Jest(T, r = r)) else NULL,
    single.J.S = if (npoints(S) >= 3) safe_fv(spatstat.explore::Jest(S, r = r)) else NULL,
    single.J.I = if (npoints(L) >= 3) safe_fv(spatstat.explore::Jest(L, r = r)) else NULL
  )
}

#' Cross-type J-function (all 6 directed pairs by default)
J_cross <- function(T, S, L, r = NULL, directed = TRUE) {
  all_ppp <- build_multitype_ppp(T, S, L)
  res <- list(
    cross.J.T_to_S = if (npoints(T) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Jcross(all_ppp, i = "T", j = "S", r = r)) else NULL,
    cross.J.T_to_I = if (npoints(T) >= 3 && npoints(L) >= 3) safe_fv(spatstat.explore::Jcross(all_ppp, i = "T", j = "L", r = r)) else NULL,
    cross.J.I_to_S = if (npoints(L) >= 3 && npoints(S) >= 3) safe_fv(spatstat.explore::Jcross(all_ppp, i = "L", j = "S", r = r)) else NULL
  )
  if (isTRUE(directed)) {
    res$cross.J.S_to_T <- if (npoints(S) >= 3 && npoints(T) >= 3) safe_fv(spatstat.explore::Jcross(all_ppp, i = "S", j = "T", r = r)) else NULL
    res$cross.J.I_to_T <- if (npoints(L) >= 3 && npoints(T) >= 3) safe_fv(spatstat.explore::Jcross(all_ppp, i = "L", j = "T", r = r)) else NULL
    res$cross.J.S_to_I <- if (npoints(S) >= 3 && npoints(L) >= 3) safe_fv(spatstat.explore::Jcross(all_ppp, i = "S", j = "L", r = r)) else NULL
  }
  res
}

#' Pair Correlation Function (single-type)
PairCorrelation <- function(T, S, L, r = NULL) {
  list(
    single.pcf.T = if (npoints(T) >= 5) safe_fv(spatstat.explore::pcf(T, r = r)) else NULL,
    single.pcf.S = if (npoints(S) >= 5) safe_fv(spatstat.explore::pcf(S, r = r)) else NULL,
    single.pcf.I = if (npoints(L) >= 5) safe_fv(spatstat.explore::pcf(L, r = r)) else NULL
  )
}

#' Cross-type Pair Correlation Function (all 6 directed pairs by default)
PairCorrelation_cross <- function(T, S, L, r = NULL, directed = TRUE) {
  all_ppp <- build_multitype_ppp(T, S, L)
  res <- list(
    cross.pcf.T_to_S = if (npoints(T) >= 5 && npoints(S) >= 5) safe_fv(spatstat.explore::pcfcross(all_ppp, i = "T", j = "S", r = r)) else NULL,
    cross.pcf.T_to_I = if (npoints(T) >= 5 && npoints(L) >= 5) safe_fv(spatstat.explore::pcfcross(all_ppp, i = "T", j = "L", r = r)) else NULL,
    cross.pcf.I_to_S = if (npoints(L) >= 5 && npoints(S) >= 5) safe_fv(spatstat.explore::pcfcross(all_ppp, i = "L", j = "S", r = r)) else NULL
  )
  if (isTRUE(directed)) {
    res$cross.pcf.S_to_T <- if (npoints(S) >= 5 && npoints(T) >= 5) safe_fv(spatstat.explore::pcfcross(all_ppp, i = "S", j = "T", r = r)) else NULL
    res$cross.pcf.I_to_T <- if (npoints(L) >= 5 && npoints(T) >= 5) safe_fv(spatstat.explore::pcfcross(all_ppp, i = "L", j = "T", r = r)) else NULL
    res$cross.pcf.S_to_I <- if (npoints(S) >= 5 && npoints(L) >= 5) safe_fv(spatstat.explore::pcfcross(all_ppp, i = "S", j = "L", r = r)) else NULL
  }
  res
}

#' Mark Connection Function (cross-type, seeded subsample up to 1,000/type)
MarkConnect_cross <- function(T, S, L, r = NULL, seed = 20261128) {
  if (!is.null(seed)) {
    old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(restore_rng_state(old_seed), add = TRUE)
    set.seed(seed)
  }
  subsample <- function(X, k = 1000L) {
    if (npoints(X) > k) X[sample(seq_len(npoints(X)), k, replace = FALSE)] else X
  }
  T_s <- subsample(T); S_s <- subsample(S); L_s <- subsample(L)
  all_ppp <- build_multitype_ppp(T_s, S_s, L_s)
  list(
    cross.markconnect.TS = if (npoints(T_s) >= 5 && npoints(S_s) >= 5) safe_fv(spatstat.explore::markconnect(all_ppp, i = "T", j = "S", r = r)) else NULL,
    cross.markconnect.TI = if (npoints(T_s) >= 5 && npoints(L_s) >= 5) safe_fv(spatstat.explore::markconnect(all_ppp, i = "T", j = "L", r = r)) else NULL,
    cross.markconnect.IS = if (npoints(L_s) >= 5 && npoints(S_s) >= 5) safe_fv(spatstat.explore::markconnect(all_ppp, i = "L", j = "S", r = r)) else NULL
  )
}
