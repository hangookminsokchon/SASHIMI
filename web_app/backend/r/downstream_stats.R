#!/usr/bin/env Rscript
# Downstream Patient-Level Cohort Analysis Worker for SASHIMI Web V2:
#   1. Two-stage patient-level aggregation & repeatability/reliability
#   2. Tissue organization neighborhood profile + 95% patient-bootstrap CI + Figure-3 heatmap
#   3. Patient-level group comparison (Wilcoxon/Kruskal + effect size + Holm/BH)
#   4. Exploratory patient-level Cox survival (HR/CI + LRT p + Holm/BH + 5-fold CV C-index)

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0 || idx[1] >= length(args)) return(default)
  args[idx[1] + 1]
}

region_csv <- get_arg("--region-features")
nb_csv     <- get_arg("--region-neighborhood", "")
topo_csv   <- get_arg("--topo-features", "")
manifest_csv <- get_arg("--manifest", "")
out_dir    <- get_arg("--out-dir")
n_boot     <- as.integer(get_arg("--n-boot", "200"))

if (is.null(region_csv) || is.null(out_dir)) {
  stop("Usage: downstream_stats.R --region-features <csv> --out-dir <dir>")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

reg <- read.csv(region_csv, stringsAsFactors = FALSE, check.names = FALSE)
reg$region_file <- basename(trimws(as.character(reg$region_file)))

# Merge optional topology features
has_topo <- nzchar(trimws(topo_csv)) && file.exists(topo_csv)
if (has_topo) {
  tp <- read.csv(topo_csv, stringsAsFactors = FALSE, check.names = FALSE)
  tp$region_file <- basename(trimws(as.character(tp$region_file)))
  reg <- merge(reg, tp, by = "region_file", all.x = TRUE, sort = FALSE)
}

# Merge optional manifest
has_manifest <- nzchar(trimws(manifest_csv)) && file.exists(manifest_csv)
if (has_manifest) {
  mf <- read.csv(manifest_csv, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"region_file" %in% names(mf)) {
    stop("Manifest CSV must contain a 'region_file' column matching the uploaded region filenames.")
  }
  mf$region_file <- basename(trimws(as.character(mf$region_file)))
  if (!"patient_id" %in% names(mf)) mf$patient_id <- mf$region_file
  if (!"slide_id" %in% names(mf)) mf$slide_id <- mf$region_file
  mf$patient_id <- as.character(mf$patient_id)
  mf$slide_id   <- as.character(mf$slide_id)
  reg <- merge(reg, mf, by = "region_file", all.x = TRUE, sort = FALSE)
  miss_pid <- is.na(reg$patient_id) | !nzchar(trimws(reg$patient_id))
  if (any(miss_pid)) reg$patient_id[miss_pid] <- reg$region_file[miss_pid]
  miss_sid <- is.na(reg$slide_id) | !nzchar(trimws(reg$slide_id))
  if (any(miss_sid)) reg$slide_id[miss_sid] <- reg$region_file[miss_sid]
} else {
  reg$patient_id <- reg$region_file
  reg$slide_id   <- reg$region_file
}

meta_cols <- c("region_file", "patient_id", "slide_id", "group", "time", "event", "age", "stage",
               "n_total", "n_tumor", "n_stromal", "n_immune", "prop_tumor", "prop_stromal", "prop_immune", "aspect_ratio")
num_cols <- names(reg)[vapply(reg, is.numeric, logical(1))]
feat_cols <- setdiff(num_cols, meta_cols)

feature_family <- function(nm) {
  if (grepl("^(K\\.|L\\.|Ksector\\.|Kcross\\.|Lcross\\.|Kmark\\.)", nm)) return("Cumulative pair counts")
  if (grepl("^G(cross)?\\.", nm)) return("Nearest neighbor")
  if (grepl("^(F|J|Jcross)\\.", nm)) return("Empty space")
  if (grepl("^(PCF|PCFcross|MCF)\\.", nm)) return("Pair intensity")
  if (grepl("^CE\\.", nm)) return("Clark-Evans")
  if (grepl("^(MI|GearyC|Lee)\\.|\\.(VMR|ChiSq)$|^JC\\.", nm)) return("Grid autocorrelation")
  if (grepl("^(MH|BC|Jaccard|Dice|Cosine)\\.", nm)) return("Grid overlap")
  if (grepl("^witness_", nm)) return("Topology")
  "Other"
}

# 1. Two-stage aggregation: equal region within slide, equal slide within patient
agg_cols <- intersect(c("n_total", "n_tumor", "n_stromal", "n_immune", "prop_tumor", "prop_stromal", "prop_immune", feat_cols), names(reg))

slide_df <- reg %>%
  group_by(patient_id, slide_id) %>%
  summarise(
    n_regions_slide = n(),
    across(all_of(agg_cols), ~ {
      v <- .x[is.finite(.x)]
      if (length(v) == 0) NA_real_ else mean(v)
    }),
    .groups = "drop"
  )

pat_meta <- reg %>%
  group_by(patient_id) %>%
  summarise(
    n_slides = n_distinct(slide_id),
    n_regions = n(),
    group = if ("group" %in% names(reg)) { g <- trimws(as.character(na.omit(group))); g <- g[nzchar(g)]; if (length(g) > 0) g[1] else NA_character_ } else NA_character_,
    time  = if ("time"  %in% names(reg)) { t <- suppressWarnings(as.numeric(time)); t <- t[is.finite(t)]; if (length(t) > 0) t[1] else NA_real_ } else NA_real_,
    event = if ("event" %in% names(reg)) { e <- suppressWarnings(as.numeric(event)); e <- e[is.finite(e)]; if (length(e) > 0) e[1] else NA_real_ } else NA_real_,
    age   = if ("age"   %in% names(reg)) { a <- suppressWarnings(as.numeric(age)); a <- a[is.finite(a)]; if (length(a) > 0) a[1] else NA_real_ } else NA_real_,
    stage = if ("stage" %in% names(reg)) { s <- trimws(as.character(na.omit(stage))); s <- s[nzchar(s)]; if (length(s) > 0) s[1] else NA_character_ } else NA_character_,
    .groups = "drop"
  )

pat_feats <- slide_df %>%
  group_by(patient_id) %>%
  summarise(
    across(all_of(agg_cols), ~ {
      v <- .x[is.finite(.x)]
      if (length(v) == 0) NA_real_ else mean(v)
    }),
    .groups = "drop"
  )

pat_df <- merge(pat_meta, pat_feats, by = "patient_id", sort = FALSE)
write.csv(pat_df, file.path(out_dir, "patient_level_features.csv"), row.names = FALSE)

# Repeatability / Reliability if repeated regions exist
rep_pats <- pat_df$patient_id[pat_df$n_regions >= 2]
rel_df <- data.frame(feature = character(0), family = character(0), n_patients_rep = integer(0),
                     var_between = numeric(0), var_within = numeric(0), icc_region = numeric(0),
                     reliability_mean = numeric(0), stringsAsFactors = FALSE)
if (length(rep_pats) >= 3 && length(feat_cols) > 0) {
  rel_rows <- list()
  sub_reg <- reg[reg$patient_id %in% rep_pats, , drop = FALSE]
  for (f in feat_cols) {
    v <- sub_reg[[f]]
    p <- sub_reg$patient_id
    ok <- is.finite(v)
    if (sum(ok) < 6) next
    df_tmp <- data.frame(y = v[ok], pid = factor(p[ok]))
    tab <- table(df_tmp$pid)
    df_tmp <- df_tmp[df_tmp$pid %in% names(tab[tab >= 2]), , drop = FALSE]
    df_tmp$pid <- droplevels(df_tmp$pid)
    if (nlevels(df_tmp$pid) < 3) next
    fit <- tryCatch(aov(y ~ pid, data = df_tmp), error = function(e) NULL)
    if (is.null(fit)) next
    sm <- summary(fit)[[1]]
    msb <- sm["pid", "Mean Sq"]
    msw <- sm["Residuals", "Mean Sq"]
    k_bar <- mean(table(df_tmp$pid))
    vb <- max(0, (msb - msw) / k_bar)
    vw <- max(0, msw)
    icc <- if ((vb + vw) > 0) vb / (vb + vw) else NA_real_
    rel_m <- if ((vb + vw / k_bar) > 0) vb / (vb + vw / k_bar) else NA_real_
    rel_rows[[length(rel_rows) + 1]] <- data.frame(
      feature = f, family = feature_family(f), n_patients_rep = nlevels(df_tmp$pid),
      var_between = vb, var_within = vw, icc_region = icc, reliability_mean = rel_m,
      stringsAsFactors = FALSE
    )
  }
  if (length(rel_rows) > 0) {
    rel_df <- do.call(rbind, rel_rows)
    rel_df <- rel_df[order(-rel_df$reliability_mean), , drop = FALSE]
  }
}
write.csv(rel_df, file.path(out_dir, "feature_reliability.csv"), row.names = FALSE)

# 2. Tissue Organization Neighborhood Summary + Figure-3 style Heatmap
has_nb <- nzchar(trimws(nb_csv)) && file.exists(nb_csv)
nb_summary_df <- data.frame()
nb_plot_file <- ""
if (has_nb) {
  nb_reg <- read.csv(nb_csv, stringsAsFactors = FALSE, check.names = FALSE)
  nb_reg$region_file <- basename(trimws(as.character(nb_reg$region_file)))
  nb_reg <- merge(reg[, c("region_file", "patient_id", "slide_id"), drop = FALSE], nb_reg, by = "region_file", all.y = TRUE)
  nb_cols <- grep("^nb_(obs|exp|excess)_", names(nb_reg), value = TRUE)
  if (length(nb_cols) > 0) {
    nb_pat <- nb_reg %>%
      group_by(patient_id, slide_id) %>%
      summarise(across(all_of(nb_cols), ~ { v <- .x[is.finite(.x)]; if (length(v)==0) NA_real_ else mean(v) }), .groups = "drop") %>%
      group_by(patient_id) %>%
      summarise(across(all_of(nb_cols), ~ { v <- .x[is.finite(.x)]; if (length(v)==0) NA_real_ else mean(v) }), .groups = "drop")

    set.seed(20261209)
    types <- c("T", "S", "I")
    type_names <- c(T = "Tumor", S = "Stromal", I = "Immune")
    nb_rows <- list()
    for (a in types) for (b in types) {
      co <- paste0("nb_obs_", a, "_to_", b)
      ce <- paste0("nb_exp_", a, "_to_", b)
      cx <- paste0("nb_excess_", a, "_to_", b)
      v_obs <- nb_pat[[co]][is.finite(nb_pat[[co]])]
      v_exp <- nb_pat[[ce]][is.finite(nb_pat[[ce]])]
      v_exc <- nb_pat[[cx]][is.finite(nb_pat[[cx]])]
      if (length(v_exc) == 0) {
        m_obs <- NA_real_; m_exp <- NA_real_; m_exc <- NA_real_; ci_lo <- NA_real_; ci_hi <- NA_real_
      } else {
        m_obs <- mean(v_obs); m_exp <- mean(v_exp); m_exc <- mean(v_exc)
        if (length(v_exc) >= 2 && n_boot >= 20) {
          boots <- replicate(n_boot, mean(sample(v_exc, length(v_exc), replace = TRUE)))
          qs <- quantile(boots, c(0.025, 0.975), names = FALSE)
          ci_lo <- qs[1]; ci_hi <- qs[2]
        } else {
          ci_lo <- m_exc; ci_hi <- m_exc
        }
      }
      nb_rows[[length(nb_rows) + 1]] <- data.frame(
        anchor = type_names[a], target = type_names[b],
        n_patients = length(v_exc),
        observed_pct = m_obs, expected_pct = m_exp,
        excess_pp = m_exc, ci_low_pp = ci_lo, ci_high_pp = ci_hi,
        stringsAsFactors = FALSE
      )
    }
    nb_summary_df <- do.call(rbind, nb_rows)
    write.csv(nb_summary_df, file.path(out_dir, "tissue_neighborhood_summary.csv"), row.names = FALSE)

    # Plot 3x3 heatmap matching Figure 3 aesthetic
    nb_plot_file <- "neighborhood_heatmap.png"
    png(file.path(out_dir, nb_plot_file), width = 6.2, height = 5.4, units = "in", res = 220)
    par(mar = c(5.2, 6.2, 3.6, 2.2), bg = "white")
    mat <- matrix(NA_real_, nrow = 3, ncol = 3, dimnames = list(c("Tumor", "Stromal", "Immune"), c("Tumor", "Stromal", "Immune")))
    ci_txt <- matrix("", nrow = 3, ncol = 3, dimnames = list(c("Tumor", "Stromal", "Immune"), c("Tumor", "Stromal", "Immune")))
    for (r_i in seq_len(nrow(nb_summary_df))) {
      an <- nb_summary_df$anchor[r_i]; tg <- nb_summary_df$target[r_i]
      val <- nb_summary_df$excess_pp[r_i]
      mat[an, tg] <- val
      if (is.finite(val)) {
        ci_txt[an, tg] <- sprintf("%+.1f pp\n[%.1f, %.1f]", val, nb_summary_df$ci_low_pp[r_i], nb_summary_df$ci_high_pp[r_i])
      } else {
        ci_txt[an, tg] <- "NA"
      }
    }
    lim <- max(25, max(abs(mat), na.rm = TRUE))
    if (!is.finite(lim) || lim == 0) lim <- 25
    pal <- colorRampPalette(c("#c94c24", "#f4a582", "#f7f7f7", "#80cdc1", "#1d7874"))(101)
    # Draw rows top-to-bottom: Tumor (top), Stromal, Immune (bottom)
    mat_plot <- t(mat[3:1, , drop = FALSE])
    image(1:3, 1:3, mat_plot, col = pal, zlim = c(-lim, lim), axes = FALSE,
          xlab = "Target cell type", ylab = "Anchor cell type",
          main = sprintf("Tissue Neighborhood Excess (n = %d patients)", nrow(nb_pat)))
    axis(1, at = 1:3, labels = c("Tumor", "Stromal", "Immune"), tick = FALSE)
    axis(2, at = 1:3, labels = c("Immune", "Stromal", "Tumor"), las = 1, tick = FALSE)
    box(col = "#cccccc")
    for (i in 1:3) for (j in 1:3) {
      r_orig <- 4 - j
      val <- mat[r_orig, i]
      txt_col <- if (is.finite(val) && abs(val) > 0.65 * lim) "white" else "#111111"
      text(i, j, labels = ci_txt[r_orig, i], cex = 0.86, font = 2, col = txt_col)
    }
    dev.off()
  }
}

# 3. Patient-Level Group Comparison
grp_df <- data.frame()
grp_plot_file <- ""
has_group <- FALSE
if ("group" %in% names(pat_df)) {
  g_valid <- pat_df[!is.na(pat_df$group) & nzchar(trimws(pat_df$group)), , drop = FALSE]
  g_tab <- table(g_valid$group)
  valid_lvls <- names(g_tab[g_tab >= 2])
  if (length(valid_lvls) >= 2 && length(feat_cols) > 0) {
    has_group <- TRUE
    g_valid <- g_valid[g_valid$group %in% valid_lvls, , drop = FALSE]
    g_valid$group <- factor(g_valid$group, levels = sort(valid_lvls))
    n_g <- nlevels(g_valid$group)
    grp_rows <- list()
    for (f in feat_cols) {
      v <- g_valid[[f]]
      ok <- is.finite(v)
      if (sum(ok) < 4) next
      sub_v <- v[ok]; sub_g <- droplevels(g_valid$group[ok])
      if (nlevels(sub_g) < 2 || any(table(sub_g) < 2)) next
      if (var(sub_v) == 0) next
      if (nlevels(sub_g) == 2) {
        lv <- levels(sub_g)
        v1 <- sub_v[sub_g == lv[1]]; v2 <- sub_v[sub_g == lv[2]]
        wt <- suppressWarnings(wilcox.test(v2, v1))
        sp <- sqrt(((length(v1) - 1) * var(v1) + (length(v2) - 1) * var(v2)) / max(1, length(sub_v) - 2))
        eff <- if (is.finite(sp) && sp > 0) (mean(v2) - mean(v1)) / sp else 0
        eff_name <- paste0("Cohen_d (", lv[2], " - ", lv[1], ")")
        pval <- wt$p.value
      } else {
        kt <- suppressWarnings(kruskal.test(sub_v ~ sub_g))
        pval <- kt$p.value
        H <- as.numeric(kt$statistic)
        eff <- max(0, (H - nlevels(sub_g) + 1) / max(1, length(sub_v) - nlevels(sub_g)))
        eff_name <- "Eta_sq_H"
      }
      if (!is.finite(pval)) next
      grp_rows[[length(grp_rows) + 1]] <- data.frame(
        feature = f, family = feature_family(f), n_patients = length(sub_v),
        effect_metric = eff_name, effect_size = eff, p_value = pval,
        stringsAsFactors = FALSE
      )
    }
    if (length(grp_rows) > 0) {
      grp_df <- do.call(rbind, grp_rows)
      grp_df$p_holm_family <- ave(grp_df$p_value, grp_df$family, FUN = function(x) p.adjust(x, method = "holm"))
      grp_df$q_bh_all <- p.adjust(grp_df$p_value, method = "BH")
      grp_df <- grp_df[order(grp_df$p_value, -abs(grp_df$effect_size)), , drop = FALSE]
      write.csv(grp_df, file.path(out_dir, "group_comparison_results.csv"), row.names = FALSE)

      # Plot top 12 features by p-value
      grp_plot_file <- "group_comparison_plot.png"
      top_g <- head(grp_df, 12)
      top_g <- top_g[rev(seq_len(nrow(top_g))), , drop = FALSE]
      png(file.path(out_dir, grp_plot_file), width = 7.6, height = max(3.6, 0.42 * nrow(top_g) + 1.4), units = "in", res = 220)
      par(mar = c(4.2, 11.5, 3.0, 1.5), bg = "white")
      cols_bar <- ifelse(top_g$q_bh_all < 0.05, "#1d7874", ifelse(top_g$p_value < 0.05, "#74a9cf", "#bdbdbd"))
      bp <- barplot(top_g$effect_size, names.arg = top_g$feature, horiz = TRUE, las = 1,
                    col = cols_bar, border = NA, cex.names = 0.8,
                    xlab = top_g$effect_metric[1],
                    main = "Top Patient-Level Group Differences (BH q < 0.05 in teal)")
      abline(v = 0, lty = 2, col = "#666666")
      dev.off()
    }
  }
}

# 4. Exploratory Patient-Level Survival Analysis (Cox PH + 5-fold CV C-index)
surv_df <- data.frame()
surv_plot_file <- ""
has_survival <- FALSE
clinical_c <- NA_real_
if (all(c("time", "event") %in% names(pat_df))) {
  s_dat <- pat_df[is.finite(pat_df$time) & pat_df$time > 0 & is.finite(pat_df$event) & pat_df$event %in% c(0, 1), , drop = FALSE]
  if (nrow(s_dat) >= 10 && sum(s_dat$event) >= 5 && length(feat_cols) > 0) {
    has_survival <- TRUE
    covars <- character(0)
    if ("age" %in% names(s_dat) && sum(is.finite(s_dat$age)) == nrow(s_dat) && var(s_dat$age) > 0) {
      covars <- c(covars, "age")
    }
    if ("stage" %in% names(s_dat) && sum(!is.na(s_dat$stage) & nzchar(trimws(s_dat$stage))) == nrow(s_dat)) {
      s_dat$stage <- factor(s_dat$stage)
      if (nlevels(s_dat$stage) >= 2 && all(table(s_dat$stage) >= 2)) {
        covars <- c(covars, "stage")
      }
    }

    # Base clinical C-index via 5-fold CV (3 repeats)
    set.seed(20261209)
    cv_cindex <- function(df_in, f_col = NULL, n_rep = 3L, k_folds = 5L) {
      k_use <- min(k_folds, max(2L, floor(nrow(df_in) / 3L)))
      cs <- numeric(0)
      for (rep_i in seq_len(n_rep)) {
        folds <- sample(rep(seq_len(k_use), length.out = nrow(df_in)))
        lp_all <- rep(NA_real_, nrow(df_in))
        for (kf in seq_len(k_use)) {
          tr <- df_in[folds != kf, , drop = FALSE]
          te <- df_in[folds == kf, , drop = FALSE]
          if (sum(tr$event) < 2) next
          rhs <- c(covars)
          if (!is.null(f_col)) {
            mu <- mean(tr[[f_col]], na.rm = TRUE); sdv <- sd(tr[[f_col]], na.rm = TRUE)
            if (!is.finite(sdv) || sdv == 0) next
            tr$z_feat <- (tr[[f_col]] - mu) / sdv
            te$z_feat <- (te[[f_col]] - mu) / sdv
            rhs <- c("z_feat", rhs)
          }
          if (length(rhs) == 0) next
          fml <- as.formula(paste("Surv(time, event) ~", paste(rhs, collapse = " + ")))
          m <- tryCatch(coxph(fml, data = tr, ties = "efron"), error = function(e) NULL)
          if (!is.null(m)) {
            lp_all[folds == kf] <- tryCatch(predict(m, newdata = te, type = "lp"), error = function(e) rep(NA_real_, nrow(te)))
          }
        }
        ok_p <- is.finite(lp_all)
        if (sum(ok_p) >= 6 && sum(df_in$event[ok_p]) >= 3) {
          cval <- tryCatch(concordance(Surv(time, event) ~ lp_all, data = df_in[ok_p, , drop = FALSE], reverse = TRUE)$concordance,
                           error = function(e) NA_real_)
          if (is.finite(cval)) cs <- c(cs, cval)
        }
      }
      if (length(cs) == 0) NA_real_ else mean(cs)
    }

    if (length(covars) > 0) {
      clinical_c <- cv_cindex(s_dat, NULL)
    }

    surv_rows <- list()
    for (f in feat_cols) {
      sub <- s_dat[is.finite(s_dat[[f]]), , drop = FALSE]
      if (nrow(sub) < 10 || sum(sub$event) < 5 || var(sub[[f]]) == 0) next
      sub$z_feat <- as.numeric(scale(sub[[f]]))
      rhs_full <- c("z_feat", covars)
      fml_full <- as.formula(paste("Surv(time, event) ~", paste(rhs_full, collapse = " + ")))
      m_full <- tryCatch(coxph(fml_full, data = sub, ties = "efron"), error = function(e) NULL)
      if (is.null(m_full)) next
      sm <- summary(m_full)$coefficients
      if (!"z_feat" %in% rownames(sm)) next
      b <- sm["z_feat", "coef"]; se <- sm["z_feat", "se(coef)"]
      if (!is.finite(b) || !is.finite(se) || se <= 0) next

      # Likelihood-ratio test vs clinical model
      if (length(covars) > 0) {
        fml_null <- as.formula(paste("Surv(time, event) ~", paste(covars, collapse = " + ")))
        m_null <- tryCatch(coxph(fml_null, data = sub, ties = "efron"), error = function(e) NULL)
        p_lrt <- if (!is.null(m_null)) {
          lr <- 2 * (m_full$loglik[2] - m_null$loglik[2])
          pchisq(max(0, lr), df = 1, lower.tail = FALSE)
        } else sm["z_feat", "Pr(>|z|)"]
      } else {
        p_lrt <- tryCatch(summary(m_full)$logtest["pvalue"], error = function(e) sm["z_feat", "Pr(>|z|)"])
      }

      c_f <- cv_cindex(sub, f)
      d_c <- if (is.finite(c_f) && is.finite(clinical_c)) c_f - clinical_c else NA_real_

      surv_rows[[length(surv_rows) + 1]] <- data.frame(
        feature = f, family = feature_family(f),
        patients = nrow(sub), events = sum(sub$event),
        hr = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
        p_lrt = as.numeric(p_lrt), cv_c_index = c_f, delta_c = d_c,
        stringsAsFactors = FALSE
      )
    }
    if (length(surv_rows) > 0) {
      surv_df <- do.call(rbind, surv_rows)
      surv_df$p_holm_family <- ave(surv_df$p_lrt, surv_df$family, FUN = function(x) p.adjust(x, method = "holm"))
      surv_df$q_bh_all <- p.adjust(surv_df$p_lrt, method = "BH")
      surv_df <- surv_df[order(surv_df$p_lrt), , drop = FALSE]
      write.csv(surv_df, file.path(out_dir, "survival_cox_results.csv"), row.names = FALSE)

      surv_plot_file <- "survival_forest_plot.png"
      top_s <- head(surv_df, 12)
      top_s <- top_s[rev(seq_len(nrow(top_s))), , drop = FALSE]
      png(file.path(out_dir, surv_plot_file), width = 7.6, height = max(3.6, 0.42 * nrow(top_s) + 1.4), units = "in", res = 220)
      par(mar = c(4.2, 11.5, 3.0, 1.5), bg = "white")
      xr <- range(c(top_s$ci_low, top_s$ci_high, 1), finite = TRUE)
      xr[1] <- max(0.05, xr[1] * 0.9); xr[2] <- min(20, xr[2] * 1.1)
      y_pos <- seq_len(nrow(top_s))
      plot(top_s$hr, y_pos, log = "x", xlim = xr, ylim = c(0.5, nrow(top_s) + 0.5),
           pch = 16, cex = 1.1, col = ifelse(top_s$q_bh_all < 0.1, "#1d7874", "#333333"),
           yaxt = "n", xlab = "Hazard Ratio per SD (95% CI, log scale)", ylab = "",
           main = sprintf("Exploratory Cox Models (n = %d patients, %d events)", nrow(s_dat), sum(s_dat$event)))
      axis(2, at = y_pos, labels = top_s$feature, las = 1, cex.axis = 0.8)
      segments(top_s$ci_low, y_pos, top_s$ci_high, y_pos, lwd = 1.6,
               col = ifelse(top_s$q_bh_all < 0.1, "#1d7874", "#555555"))
      abline(v = 1, lty = 2, col = "#d95f02")
      dev.off()
    }
  }
}

summary_obj <- list(
  n_regions = nrow(reg),
  n_patients = nrow(pat_df),
  n_slides = nrow(slide_df),
  n_features = length(feat_cols),
  has_manifest = has_manifest,
  has_topology = has_topo,
  has_neighborhood = nrow(nb_summary_df) > 0,
  has_reliability = nrow(rel_df) > 0,
  has_group = has_group,
  has_survival = has_survival,
  clinical_c_index = clinical_c,
  median_reliability = if (nrow(rel_df) > 0) median(rel_df$reliability_mean, na.rm = TRUE) else NA_real_,
  group_n_bh_lt_05 = if (nrow(grp_df) > 0) sum(grp_df$q_bh_all < 0.05, na.rm = TRUE) else 0L,
  group_n_holm_lt_05 = if (nrow(grp_df) > 0) sum(grp_df$p_holm_family < 0.05, na.rm = TRUE) else 0L,
  surv_n_p_lt_05 = if (nrow(surv_df) > 0) sum(surv_df$p_lrt < 0.05, na.rm = TRUE) else 0L,
  surv_n_holm_lt_05 = if (nrow(surv_df) > 0) sum(surv_df$p_holm_family < 0.05, na.rm = TRUE) else 0L,
  surv_n_bh_lt_10 = if (nrow(surv_df) > 0) sum(surv_df$q_bh_all < 0.10, na.rm = TRUE) else 0L,
  files = list(
    patient_csv = "patient_level_features.csv",
    reliability_csv = "feature_reliability.csv",
    neighborhood_csv = if (nrow(nb_summary_df) > 0) "tissue_neighborhood_summary.csv" else "",
    neighborhood_plot = nb_plot_file,
    group_csv = if (nrow(grp_df) > 0) "group_comparison_results.csv" else "",
    group_plot = grp_plot_file,
    survival_csv = if (nrow(surv_df) > 0) "survival_cox_results.csv" else "",
    survival_plot = surv_plot_file
  )
)
writeLines(toJSON(summary_obj, auto_unbox = TRUE, pretty = TRUE), file.path(out_dir, "downstream_summary.json"))
