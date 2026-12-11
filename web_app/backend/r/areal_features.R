# Description: Compute all 45 scalar spatial statistics (20x20 grid & Clark-Evans)
#   for Tumor (T), Stromal (S), and Lymphocyte/Immune (I) point patterns.
#   Includes tile-aligned Bhattacharyya and all 12 queen join-count columns.
# Dependencies: spatstat, spdep, ape, dplyr
#-------------------------------------------------------------------------------

safe_num <- function(expr) {
  tryCatch({
    val <- as.numeric(expr)
    if (length(val) == 0 || !is.finite(val[1])) NA_real_ else val[1]
  }, error = function(e) NA_real_)
}

#' Moran's I for Tumor, Stroma, and Immune
moran_I <- function(T, S, L) {
  nb     <- cell2nb(20, 20, type = "queen")
  weight <- nb2mat(nb, style = "B", zero.policy = TRUE)
  calc <- function(pp) {
    v <- as.vector(quadratcount(pp, 20, 20))
    if (sum(v) == 0 || var(v) == 0) return(NA_real_)
    safe_num(ape::Moran.I(v, weight)$observed)
  }
  data.frame(MI.T = calc(T), MI.S = calc(S), MI.I = calc(L))
}

#' Morisita-Horn Index for Pairwise Patterns
morisita_horn <- function(T, S, L) {
  get_counts <- function(x) {
    m <- if (inherits(x, "ppp")) quadratcount(x, 20, 20) else x
    as.vector(as.table(m))
  }
  compute_mh <- function(x, y) {
    if (sum(x) == 0 || sum(y) == 0) return(NA_real_)
    p1 <- x / sum(x); p2 <- y / sum(y)
    denom <- sum(p1^2) + sum(p2^2)
    if (denom == 0) return(NA_real_)
    2 * sum(p1 * p2) / denom
  }
  cts_T <- get_counts(T); cts_S <- get_counts(S); cts_L <- get_counts(L)
  data.frame(
    MH.TS = compute_mh(cts_T, cts_S),
    MH.TI = compute_mh(cts_T, cts_L),
    MH.IS = compute_mh(cts_L, cts_S)
  )
}

#' Lee's L Cross-Type Spatial Association
lee_L <- function(T, S, L) {
  nb <- cell2nb(20, 20, type = "queen")
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  vT <- as.vector(quadratcount(T, 20, 20))
  vS <- as.vector(quadratcount(S, 20, 20))
  vL <- as.vector(quadratcount(L, 20, 20))
  calc <- function(a, b) {
    if (sum(a) == 0 || sum(b) == 0 || var(a) == 0 || var(b) == 0) return(NA_real_)
    safe_num(lee.test(a, b, listw = lw, zero.policy = TRUE)$estimate[1])
  }
  data.frame(Lee.TI = calc(vT, vL), Lee.TS = calc(vT, vS), Lee.IS = calc(vL, vS))
}

#' Geary's C for Each Pattern
geary_C <- function(T, S, L) {
  nb <- cell2nb(20, 20, type = "queen")
  lw <- nb2listw(nb, style = "C", zero.policy = TRUE)
  vT <- as.vector(quadratcount(T, 20, 20))
  vS <- as.vector(quadratcount(S, 20, 20))
  vL <- as.vector(quadratcount(L, 20, 20))
  calc <- function(v) {
    if (sum(v) == 0 || var(v) == 0) return(NA_real_)
    safe_num(geary.test(v, listw = lw, zero.policy = TRUE)$estimate[1])
  }
  data.frame(GearyC.T = calc(vT), GearyC.S = calc(vS), GearyC.I = calc(vL))
}

#' Tile-Aligned Bhattacharyya Coefficient Between Patterns
bhattacharyya <- function(T, S, L) {
  get_vec <- function(x) {
    v <- if (inherits(x, "ppp")) as.vector(quadratcount(x, 20, 20)) else as.numeric(x)
    as.numeric(v)
  }
  vT <- get_vec(T); vS <- get_vec(S); vL <- get_vec(L)
  bc_tiles <- function(a, b) {
    stopifnot(length(a) == length(b))
    if (sum(a) == 0 || sum(b) == 0) return(NA_real_)
    sum(sqrt((a / sum(a)) * (b / sum(b))))
  }
  data.frame(
    BC.TS = bc_tiles(vT, vS),
    BC.TI = bc_tiles(vT, vL),
    BC.IS = bc_tiles(vL, vS)
  )
}

#' Clark-Evans Nearest-Neighbor Aggregation Index (Donnelly correction)
clark_evans <- function(T, S, L) {
  calc <- function(pp) {
    if (npoints(pp) < 2) return(NA_real_)
    safe_num(clarkevans(pp, correction = "Donnelly"))
  }
  data.frame(CE.T = calc(T), CE.S = calc(S), CE.I = calc(L))
}

#' Quadrat Count: VMR & Chi-Square
quadrat_scalar_stats <- function(T, S, L) {
  compute_stats <- function(ppp_obj) {
    counts <- as.vector(as.table(quadratcount(ppp_obj, 20, 20)))
    m <- mean(counts)
    if (!is.finite(m) || m <= 0) return(c(VMR = NA_real_, ChiSq = NA_real_))
    v <- var(counts)
    vmr <- v / m
    expect <- rep(m, length(counts))
    chi_sq <- sum((counts - expect)^2 / expect)
    c(VMR = vmr, ChiSq = chi_sq)
  }
  sT <- compute_stats(T); sS <- compute_stats(S); sL <- compute_stats(L)
  data.frame(
    T.VMR = unname(sT["VMR"]), T.ChiSq = unname(sT["ChiSq"]),
    S.VMR = unname(sS["VMR"]), S.ChiSq = unname(sS["ChiSq"]),
    L.VMR = unname(sL["VMR"]), L.ChiSq = unname(sL["ChiSq"])
  )
}

#' Grid-Wise Join Count Statistic (queen adjacency, all 12 outputs)
join_count_stats <- function(T, S, L) {
  nb   <- cell2nb(20, 20, type = "queen")
  wmat <- nb2mat(nb, style = "B", zero.policy = TRUE)
  join_counts <- function(X, type) {
    b  <- as.numeric(as.vector(quadratcount(X, 20, 20)) > 0)
    jc <- c(
      pp = sum(wmat * outer(b, b)) / 2,
      pq = sum(wmat * outer(b, b, function(u, v) (u - v)^2)) / 2,
      qq = sum(wmat * outer(1 - b, 1 - b)) / 2
    )
    jc <- c(jc, total = sum(jc))
    setNames(as.list(jc), paste0("JC.", names(jc), ".", type))
  }
  data.frame(join_counts(T, "T"), join_counts(S, "S"), join_counts(L, "I"))
}

#' Generalized Jaccard (Tanimoto) Index
jaccard_index <- function(T, S, L) {
  get_vec <- function(pp) as.vector(as.table(quadratcount(pp, nx = 20, ny = 20)))
  vT <- get_vec(T); vS <- get_vec(S); vL <- get_vec(L)
  calc_jaccard <- function(a, b) {
    idx <- which(a > 0 | b > 0)
    if (length(idx) == 0) return(NA_real_)
    a <- a[idx]; b <- b[idx]
    dot <- sum(a * b)
    denom <- sum(a^2) + sum(b^2) - dot
    if (denom == 0) return(NA_real_)
    dot / denom
  }
  data.frame(
    Jaccard.TS = calc_jaccard(vT, vS),
    Jaccard.TI = calc_jaccard(vT, vL),
    Jaccard.IS = calc_jaccard(vL, vS)
  )
}

#' Dice-Sorensen Index
dice_sorensen_index <- function(T, S, L) {
  get_vec <- function(pp) as.vector(as.table(quadratcount(pp, nx = 20, ny = 20)))
  vT <- get_vec(T); vS <- get_vec(S); vL <- get_vec(L)
  calc_dice <- function(a, b) {
    idx <- which(a > 0 | b > 0)
    if (length(idx) == 0) return(NA_real_)
    a <- a[idx]; b <- b[idx]
    denom <- sum(a^2) + sum(b^2)
    if (denom == 0) return(NA_real_)
    2 * sum(a * b) / denom
  }
  data.frame(
    Dice.TS = calc_dice(vT, vS),
    Dice.TI = calc_dice(vT, vL),
    Dice.IS = calc_dice(vL, vS)
  )
}

#' Cosine Similarity
cosine_similarity <- function(T, S, L) {
  get_vec <- function(pp) as.vector(as.table(quadratcount(pp, nx = 20, ny = 20)))
  vT <- get_vec(T); vS <- get_vec(S); vL <- get_vec(L)
  calc_cosine <- function(a, b) {
    idx <- which(a > 0 | b > 0)
    if (length(idx) == 0) return(NA_real_)
    a <- a[idx]; b <- b[idx]
    na <- sqrt(sum(a^2)); nb <- sqrt(sum(b^2))
    if (na == 0 || nb == 0) return(NA_real_)
    sum(a * b) / (na * nb)
  }
  data.frame(
    Cosine.TS = calc_cosine(vT, vS),
    Cosine.TI = calc_cosine(vT, vL),
    Cosine.IS = calc_cosine(vL, vS)
  )
}
