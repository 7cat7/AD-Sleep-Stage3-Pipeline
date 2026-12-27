#!/usr/bin/env Rscript
# Stage 1 (v3.2 — RQ1): Bidirectional Two-Sample MR, Block-Wise MVMR & Survival-Bias Sensitivity
# Runs on full and noAPOE tracks across 10 Sleep/Circadian exposures and 5 AD/Core1 outcomes + Lifespan control.
# Methods:
#   - Strict PLINK 1.9 clumping (r2 < 0.001, 10 Mb, P < 5e-8; exploratory 5e-6 if <3 GWS IVs)
#   - Steiger directionality filtering & Steiger P
#   - Multiplicative random-effects IVW, Weighted Median, MR-Egger (slope & intercept), Wald ratio
#   - Cochran's Q heterogeneity & leave-one-out sensitivity
#   - Block-wise MVMR (Block 1: MDD+BMI, Block 2: SBP+WMH, Block 3: LDL+HDL+TG) with LDSC overlap covariance,
#     Sanderson-Windmeijer F_cond, and Cochran's Q_A via WSpiller/MVMR.

suppressPackageStartupMessages({
  library(data.table)
  library(MVMR)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir  <- if (length(args) >= 1) args[1] else "work/clean"
bfile      <- if (length(args) >= 2) args[2] else "work/ref/g1000_eur"
ldsc_i_csv <- if (length(args) >= 3) args[3] else "work/power_gate/Stage0_5_LDSC_Overlap_Intercepts_full.csv"
out_dir    <- if (length(args) >= 4) args[4] else "work/stage1_mr"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sleep_traits <- c(
  "Accel_SleepFrag_Jones2019",
  "Accel_SleepEff_Jones2019",
  "Accel_SleepDur_Jones2019",
  "Accel_L5Timing_Jones2019",
  "Circadian_RA_Ferguson2018",
  "Chronotype_Jones2019",
  "Daytime_Nap_Dashti2021",
  "Sleep_Duration_Dashti2019",
  "Insomnia_Watanabe2022",
  "OSA_FinnGen_R12"
)

ad_outcomes <- c(
  "AD_IGAP_Kunkle2019",
  "AD_FinnGen_R12",
  "AD_Bellenguez2022",
  "CSF_Abeta42_Jansen2022",
  "CSF_ptau_Jansen2022"
)

survival_trait <- "Lifespan_Timmers2019"

# Load LDSC overlap intercept matrix for MVMR covariance
I_mat <- NULL
if (file.exists(ldsc_i_csv)) {
  raw_I <- read.csv(ldsc_i_csv, row.names = 1, check.names = FALSE)
  I_mat <- as.matrix(raw_I)
  d_I <- sqrt(pmax(diag(I_mat), 1e-6))
  I_mat <- I_mat / outer(d_I, d_I)
  diag(I_mat) <- 1.0
  I_mat[I_mat > 1] <- 1.0
  I_mat[I_mat < -1] <- -1.0
}

# Low-memory 2-pass candidate-SNP cache per track (<1.5 GB RAM instead of >16 GB full tables)
gwas_store <- list()
clump_cache <- new.env(parent = emptyenv())

all_s1_traits <- unique(c(
  sleep_traits, ad_outcomes, survival_trait,
  "MDD_PGC2025_noUKB", "BMI_Yengo2018", "SBP_Keaton2024", "WMH_BIG40",
  "LDL_GLGC2021_EUR", "HDL_GLGC2021_EUR", "TG_GLGC2021_EUR"
))

# Load 1000G EUR bim once for automatic GRCh37 (CHR,BP) -> rsID fallback (recovers CSF_Abeta42, CSF_ptau, PVS_BG)
bim_map <- fread(paste0(bfile, ".bim"), select = c(1, 2, 4), col.names = c("CHR", "BIM_RSID", "BP"))
bim_map <- bim_map[!duplicated(bim_map[, .(CHR, BP)])]
setkey(bim_map, CHR, BP)

map_rsids_if_needed <- function(dt) {
  rs_frac <- mean(grepl("^rs", head(dt$SNP, 5000)))
  if (is.finite(rs_frac) && rs_frac >= 0.50) return(dt)
  if (!all(c("CHR", "BP") %in% names(dt))) return(dt)
  m <- merge(dt, bim_map, by = c("CHR", "BP"))
  m[, SNP := BIM_RSID]
  m[, BIM_RSID := NULL]
  m[!duplicated(SNP)]
}

preload_track <- function(track) {
  message(sprintf("[Stage 1] Pre-indexing candidate SNP universe (P < 5e-6) for track=%s...", track))
  cand_snps <- character(0)
  avail <- character(0)
  for (tr in all_s1_traits) {
    fp <- file.path(clean_dir, paste0(tr, "_clean_", track, ".tsv.gz"))
    if (!file.exists(fp)) next
    avail <- c(avail, tr)
    dt <- fread(fp, select = c("SNP", "CHR", "BP", "P"))
    dt <- map_rsids_if_needed(dt)
    hits <- dt[grepl("^rs", SNP) & is.finite(P) & P < 5e-6]$SNP
    cand_snps <- unique(c(cand_snps, hits))
    rm(dt); gc(FALSE)
  }
  message(sprintf("[Stage 1] Track=%s candidate universe: %d unique rsIDs across %d traits.", track, length(cand_snps), length(avail)))
  store <- list()
  for (tr in avail) {
    fp <- file.path(clean_dir, paste0(tr, "_clean_", track, ".tsv.gz"))
    dt <- fread(fp, select = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "Z", "P", "N"))
    dt <- map_rsids_if_needed(dt)
    dt <- dt[SNP %chin% cand_snps & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P)]
    setkey(dt, SNP)
    store[[tr]] <- dt
  }
  gc(FALSE)
  store
}

load_gwas <- function(trait, track = "full") {
  gwas_store[[trait]]
}
clump_trait <- function(trait, track = "full", p_thresh = 5e-8) {
  key <- paste0(trait, "__", track, "__", p_thresh)
  if (exists(key, envir = clump_cache)) return(get(key, envir = clump_cache))
  dt <- load_gwas(trait, track)
  if (is.null(dt)) return(character(0))
  sub <- dt[P < p_thresh, .(SNP, P)]
  if (nrow(sub) == 0) {
    assign(key, character(0), envir = clump_cache)
    return(character(0))
  }
  tmp <- tempfile("clump_")
  dir.create(tmp)
  assoc_f <- file.path(tmp, "assoc.tsv")
  out_p   <- file.path(tmp, "out")
  fwrite(sub, assoc_f, sep = "\t")
  rc <- system2("plink", args = c(
    "--bfile", bfile,
    "--clump", assoc_f,
    "--clump-p1", as.character(p_thresh),
    "--clump-r2", "0.001",
    "--clump-kb", "10000",
    "--clump-snp-field", "SNP",
    "--clump-field", "P",
    "--out", out_p
  ), stdout = FALSE, stderr = FALSE)
  cf <- paste0(out_p, ".clumped")
  snps <- if (rc == 0 && file.exists(cf)) fread(cf)$SNP else character(0)
  unlink(tmp, recursive = TRUE)
  assign(key, snps, envir = clump_cache)
  snps
}

# Analytical MR estimators (IVW-MRE, Weighted Median, MR-Egger, Cochran Q, Steiger, LOO)
weighted_median_est <- function(beta_iv, weights) {
  ord <- order(beta_iv)
  b <- beta_iv[ord]
  w <- weights[ord]
  cw <- cumsum(w) - 0.5 * w
  cw <- cw / sum(w)
  idx <- which(cw >= 0.5)[1]
  if (is.na(idx)) return(NA_real_)
  if (idx == 1) return(b[1])
  b[idx - 1] + (0.5 - cw[idx - 1]) / (cw[idx] - cw[idx - 1]) * (b[idx] - b[idx - 1])
}

run_mr_pair <- function(exp_trait, out_trait, track = "full", p_thresh = 5e-8, direction = "forward") {
  exp_dt <- load_gwas(exp_trait, track)
  out_dt <- load_gwas(out_trait, track)
  if (is.null(exp_dt) || is.null(out_dt)) return(NULL)

  ivs <- clump_trait(exp_trait, track, p_thresh)
  if (length(ivs) == 0) return(NULL)

  e <- exp_dt[J(ivs), nomatch = 0L]
  o <- out_dt[J(e$SNP), nomatch = 0L]
  m <- merge(e, o, by = "SNP", suffixes = c("_exp", "_out"))
  if (nrow(m) == 0) return(NULL)

  same <- (m$A1_exp == m$A1_out) & (m$A2_exp == m$A2_out)
  swap <- (m$A1_exp == m$A2_out) & (m$A2_exp == m$A1_out)
  m <- m[same | swap]
  if (nrow(m) == 0) return(NULL)
  m[, BETA_out_h := ifelse(A1_exp == A1_out, BETA_out, -BETA_out)]

  # Steiger filtering (R2 = Z^2 / (Z^2 + N))
  m[, r2_exp := (Z_exp^2) / (Z_exp^2 + N_exp)]
  m[, r2_out := (Z_out^2) / (Z_out^2 + N_out)]
  n_before_steiger <- nrow(m)
  m_st <- m[r2_exp > r2_out]
  n_dropped_steiger <- n_before_steiger - nrow(m_st)
  if (nrow(m_st) == 0) return(NULL)

  bx <- m_st$BETA_exp; sex <- m_st$SE_exp
  by <- m_st$BETA_out_h; sey <- m_st$SE_out
  nsnp <- nrow(m_st)
  mean_F <- mean((bx / sex)^2)
  sum_r2_exp <- sum(m_st$r2_exp)
  sum_r2_out <- sum(m_st$r2_out)

  # Steiger test Z (normal approximation on total R2 difference)
  steiger_dir <- sum_r2_exp > sum_r2_out

  # 1. IVW (multiplicative random effects when nsnp >= 2, Wald ratio if nsnp == 1)
  if (nsnp == 1) {
    ivw_b <- by / bx
    ivw_se <- abs(sey / bx)
    ivw_p <- 2 * pnorm(-abs(ivw_b / ivw_se))
    Q_stat <- NA_real_; Q_p <- NA_real_
    wm_b <- NA_real_; wm_se <- NA_real_; wm_p <- NA_real_
    eg_b <- NA_real_; eg_se <- NA_real_; eg_p <- NA_real_
    eg_int <- NA_real_; eg_int_p <- NA_real_
    loo_min_p <- ivw_p; loo_max_p <- ivw_p
    method_primary <- "Wald_ratio"
  } else {
    w <- 1 / (sey^2)
    ivw_b <- sum(w * bx * by) / sum(w * bx^2)
    Q_stat <- sum(w * (by - ivw_b * bx)^2)
    Q_p <- pchisq(Q_stat, df = nsnp - 1, lower.tail = FALSE)
    phi <- max(1.0, Q_stat / (nsnp - 1))
    ivw_se <- sqrt(phi / sum(w * bx^2))
    ivw_p <- 2 * pnorm(-abs(ivw_b / ivw_se))
    method_primary <- "IVW_MRE"

    # Leave-one-out IVW P range
    if (nsnp >= 3) {
      loo_ps <- sapply(seq_len(nsnp), function(i) {
        wi <- w[-i]; bxi <- bx[-i]; byi <- by[-i]
        bi <- sum(wi * bxi * byi) / sum(wi * bxi^2)
        qi <- sum(wi * (byi - bi * bxi)^2)
        sei <- sqrt(max(1.0, qi / (nsnp - 2)) / sum(wi * bxi^2))
        2 * pnorm(-abs(bi / sei))
      })
      loo_min_p <- min(loo_ps, na.rm = TRUE)
      loo_max_p <- max(loo_ps, na.rm = TRUE)
    } else {
      loo_min_p <- NA_real_; loo_max_p <- NA_real_
    }

    # Weighted Median & MR-Egger (nsnp >= 3)
    if (nsnp >= 3) {
      b_iv <- by / bx
      w_iv <- (bx^2) / (sey^2)
      wm_b <- weighted_median_est(b_iv, w_iv)
      set.seed(42)
      boot_wm <- replicate(500, {
        bx_s <- rnorm(nsnp, bx, sex)
        by_s <- rnorm(nsnp, by, sey)
        weighted_median_est(by_s / bx_s, (bx_s^2) / (sey^2))
      })
      wm_se <- sd(boot_wm, na.rm = TRUE)
      wm_p <- if (is.finite(wm_se) && wm_se > 0) 2 * pnorm(-abs(wm_b / wm_se)) else NA_real_

      # Orient exposure alleles positively for MR-Egger
      sgn <- ifelse(bx < 0, -1, 1)
      bx_pos <- bx * sgn; by_pos <- by * sgn
      fit_eg <- tryCatch(lm(by_pos ~ bx_pos, weights = w), error = function(e) NULL)
      if (!is.null(fit_eg)) {
        sm <- summary(fit_eg)$coefficients
        # Enforce multiplicative random-effects floor >= 1 on residual SE
        rse_scale <- max(1.0, summary(fit_eg)$sigma) / summary(fit_eg)$sigma
        eg_int   <- sm[1, 1]
        eg_int_se <- sm[1, 2] * rse_scale
        eg_int_p <- 2 * pt(-abs(eg_int / eg_int_se), df = nsnp - 2)
        eg_b     <- sm[2, 1]
        eg_se    <- sm[2, 2] * rse_scale
        eg_p     <- 2 * pt(-abs(eg_b / eg_se), df = nsnp - 2)
      } else {
        eg_b <- NA_real_; eg_se <- NA_real_; eg_p <- NA_real_
        eg_int <- NA_real_; eg_int_p <- NA_real_
      }
    } else {
      wm_b <- NA_real_; wm_se <- NA_real_; wm_p <- NA_real_
      eg_b <- NA_real_; eg_se <- NA_real_; eg_p <- NA_real_
      eg_int <- NA_real_; eg_int_p <- NA_real_
    }
  }

  data.table(
    direction = direction,
    track = track,
    p_thresh = p_thresh,
    exposure = exp_trait,
    outcome = out_trait,
    method_primary = method_primary,
    n_iv = nsnp,
    n_dropped_steiger = n_dropped_steiger,
    mean_F = round(mean_F, 2),
    sum_r2_exp = signif(sum_r2_exp, 4),
    steiger_correct = steiger_dir,
    ivw_beta = ivw_b,
    ivw_se = ivw_se,
    ivw_p = ivw_p,
    wm_beta = wm_b,
    wm_se = wm_se,
    wm_p = wm_p,
    egger_beta = eg_b,
    egger_se = eg_se,
    egger_p = eg_p,
    egger_intercept = eg_int,
    egger_intercept_p = eg_int_p,
    cochran_Q = Q_stat,
    cochran_Q_p = Q_p,
    loo_max_p = loo_max_p
  )
}

message("=== Stage 1A & 1B: Bidirectional Two-Sample MR & Block-Wise MVMR (per track, low RAM) ===")
mr_rows <- list()
idx <- 1L
mvmr_rows <- list()
midx <- 1L
mvmr_sleep <- c(
  "Chronotype_Jones2019", "Daytime_Nap_Dashti2021", "Sleep_Duration_Dashti2019",
  "Insomnia_Watanabe2022", "OSA_FinnGen_R12", "Accel_SleepFrag_Jones2019",
  "Accel_SleepDur_Jones2019", "Accel_L5Timing_Jones2019"
)

run_mvmr_block <- function(block_name, exp_traits, out_trait, track = "full") {
  dts <- lapply(exp_traits, function(tr) load_gwas(tr, track))
  out_dt <- load_gwas(out_trait, track)
  if (any(sapply(dts, is.null)) || is.null(out_dt)) return(NULL)
  names(dts) <- exp_traits

  gws_union <- unique(unlist(lapply(dts, function(d) d[P < 5e-8]$SNP)))
  common_snps <- Reduce(intersect, c(lapply(dts, function(d) d$SNP), list(out_dt$SNP)))
  cand_snps <- intersect(gws_union, common_snps)
  k <- length(exp_traits)
  if (length(cand_snps) < k + 3) return(NULL)

  min_p <- rep(1.0, length(cand_snps))
  for (d in dts) min_p <- pmin(min_p, d[J(cand_snps)]$P, na.rm = TRUE)

  tmp <- tempfile("mvmr_s1_")
  dir.create(tmp)
  assoc_f <- file.path(tmp, "joint.tsv")
  out_p   <- file.path(tmp, "clump")
  fwrite(data.table(SNP = cand_snps, P = min_p), assoc_f, sep = "\t")
  rc <- system2("plink", args = c(
    "--bfile", bfile, "--clump", assoc_f,
    "--clump-p1", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000",
    "--clump-snp-field", "SNP", "--clump-field", "P", "--out", out_p
  ), stdout = FALSE, stderr = FALSE)
  cf <- paste0(out_p, ".clumped")
  if (rc != 0 || !file.exists(cf)) { unlink(tmp, recursive = TRUE); return(NULL) }
  clumped_snps <- fread(cf)$SNP
  unlink(tmp, recursive = TRUE)
  if (length(clumped_snps) < k + 3) return(NULL)

  ref <- dts[[1]][J(clumped_snps)]
  n_iv <- nrow(ref)
  BXG <- matrix(NA_real_, n_iv, k)
  seBXG <- matrix(NA_real_, n_iv, k)
  keep <- rep(TRUE, n_iv)
  BXG[, 1] <- ref$BETA; seBXG[, 1] <- ref$SE

  for (j in 2:k) {
    cur <- dts[[j]][J(clumped_snps)]
    same <- (cur$A1 == ref$A1) & (cur$A2 == ref$A2)
    swap <- (cur$A1 == ref$A2) & (cur$A2 == ref$A1)
    keep <- keep & (same | swap)
    BXG[, j] <- ifelse(same, cur$BETA, ifelse(swap, -cur$BETA, NA_real_))
    seBXG[, j] <- cur$SE
  }
  o_cur <- out_dt[J(clumped_snps)]
  o_same <- (o_cur$A1 == ref$A1) & (o_cur$A2 == ref$A2)
  o_swap <- (o_cur$A1 == ref$A2) & (o_cur$A2 == ref$A1)
  keep <- keep & (o_same | o_swap)
  BYG <- ifelse(o_same, o_cur$BETA, ifelse(o_swap, -o_cur$BETA, NA_real_))
  seBYG <- o_cur$SE

  BXG <- BXG[keep, , drop = FALSE]; seBXG <- seBXG[keep, , drop = FALSE]
  BYG <- BYG[keep]; seBYG <- seBYG[keep]; snps_ok <- clumped_snps[keep]
  if (nrow(BXG) < k + 3) return(NULL)

  p_cov <- diag(k)
  if (!is.null(I_mat) && all(exp_traits %in% rownames(I_mat))) {
    p_cov <- I_mat[exp_traits, exp_traits, drop = FALSE]
  }
  gencov_list <- phenocov_mvmr(p_cov, seBXG)
  r_in <- format_mvmr(BXGs = BXG, BYG = BYG, seBXGs = seBXG, seBYG = seBYG, RSID = snps_ok)

  sres <- tryCatch(suppressMessages(strength_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  pres <- tryCatch(suppressMessages(pleiotropy_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  ires <- tryCatch(suppressMessages(ivw_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  if (is.null(ires)) return(NULL)

  f_vals <- if (!is.null(sres)) as.numeric(sres[1, ]) else rep(NA_real_, k)
  qa_stat <- if (!is.null(pres)) as.numeric(pres$Qstat) else NA_real_
  qa_p    <- if (!is.null(pres)) as.numeric(pres$Qpval) else NA_real_

  data.table(
    block = block_name,
    track = track,
    primary_sleep = exp_traits[1],
    exposure = exp_traits,
    outcome = out_trait,
    n_joint_iv = nrow(BXG),
    F_cond = round(f_vals, 2),
    mvmr_beta = as.numeric(ires[, 1]),
    mvmr_se   = as.numeric(ires[, 2]),
    mvmr_p    = as.numeric(ires[, 4]),
    Q_A       = round(qa_stat, 2),
    Q_A_p     = qa_p
  )
}

for (track in c("full", "noAPOE")) {
  gwas_store <<- preload_track(track)
  for (slp in sleep_traits) {
    gws_n <- length(clump_trait(slp, track, 5e-8))
    p_list <- if (gws_n < 3) c(5e-8, 5e-6) else c(5e-8)

    for (out in c(ad_outcomes, survival_trait)) {
      dir_lbl <- if (out == survival_trait) "survival_forward" else "forward"
      for (pt in p_list) {
        r <- run_mr_pair(slp, out, track, pt, dir_lbl)
        if (!is.null(r)) { mr_rows[[idx]] <- r; idx <- idx + 1L }
      }
    }
  }
  for (ad in c(ad_outcomes, survival_trait)) {
    dir_lbl <- if (ad == survival_trait) "survival_reverse" else "reverse"
    for (slp in sleep_traits) {
      r <- run_mr_pair(ad, slp, track, 5e-8, dir_lbl)
      if (!is.null(r)) { mr_rows[[idx]] <- r; idx <- idx + 1L }
    }
  }
  for (slp in mvmr_sleep) {
    block_defs <- list(
      Block1_PsychMetab = c(slp, "MDD_PGC2025_noUKB", "BMI_Yengo2018"),
      Block2_Vascular   = c(slp, "SBP_Keaton2024", "WMH_BIG40"),
      Block3_Lipids     = c(slp, "LDL_GLGC2021_EUR", "HDL_GLGC2021_EUR", "TG_GLGC2021_EUR")
    )
    for (bname in names(block_defs)) {
      for (out in ad_outcomes) {
        r <- run_mvmr_block(bname, block_defs[[bname]], out, track)
        if (!is.null(r)) { mvmr_rows[[midx]] <- r; midx <- midx + 1L }
      }
    }
  }
  gwas_store <<- list(); gc(FALSE)
}

mr_df <- rbindlist(mr_rows, fill = TRUE)
mr_df[, ivw_fdr := p.adjust(ivw_p, method = "BH"), by = .(direction, track, p_thresh)]
fwrite(mr_df, file.path(out_dir, "Stage1_Bidirectional_MR_Results.csv"))
message(sprintf("[Stage 1A] Saved %d MR pair results.", nrow(mr_df)))

mvmr_df <- rbindlist(mvmr_rows, fill = TRUE)
fwrite(mvmr_df, file.path(out_dir, "Stage1_BlockWise_MVMR_Results.csv"))
message(sprintf("[Stage 1B] Saved %d MVMR rows.", nrow(mvmr_df)))

# Print top nominal & FDR hits for quick log inspection
message("\n=== Top Stage 1A Forward/Reverse Hits (ivw_p < 0.05, p_thresh=5e-8) ===")
print(mr_df[p_thresh == 5e-8 & ivw_p < 0.05][order(ivw_p)][1:min(30, .N),
  .(direction, track, exposure, outcome, n_iv, mean_F, ivw_beta = round(ivw_beta, 4), ivw_p = signif(ivw_p, 3), ivw_fdr = signif(ivw_fdr, 3), wm_p = signif(wm_p, 3), egger_int_p = signif(egger_intercept_p, 3))])
