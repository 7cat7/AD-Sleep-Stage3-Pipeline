#!/usr/bin/env Rscript
# Stage 2 (v3.2 — RQ2 Core): Overlap-Aware 2-Step Glymphatic/Perivascular Mediation & Atrophy Control
#   - Step A: Sleep/Circadian <-> MRI Clearance Endophenotypes (DTI-ALPS, PVS_WM/BG/HIP, CPV_LH/RH) + BAG control
#   - Step B: MRI Clearance Endophenotypes + BAG <-> AD (IGAP, FinnGen, Bellenguez) & CSF Core 1 (Abeta42, p-tau)
#   - Step C: Block-wise MVMR adjusting each mediator for Vascular (SBP+WMH), True Brain Atrophy (LVV+TBV), and BAG
#   - Step D: 2-step mediation indirect effect (beta1 * beta2, Delta/Sobel SE & P) for all pairs;
#             exact linear mediation proportion ONLY for continuous CSF Core 1 (non-collapsibility guardrail).

suppressPackageStartupMessages({
  library(data.table)
  library(MVMR)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir  <- if (length(args) >= 1) args[1] else "work/clean"
bfile      <- if (length(args) >= 2) args[2] else "work/ref/g1000_eur"
ldsc_i_csv <- if (length(args) >= 3) args[3] else "work/power_gate/Stage0_5_LDSC_Overlap_Intercepts_full.csv"
s1_mr_csv  <- if (length(args) >= 4) args[4] else "work/stage1_mr/Stage1_Bidirectional_MR_Results.csv"
out_dir    <- if (length(args) >= 5) args[5] else "work/stage2_mediation"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sleep_traits <- c(
  "Accel_SleepFrag_Jones2019", "Accel_SleepEff_Jones2019", "Accel_SleepDur_Jones2019",
  "Accel_L5Timing_Jones2019", "Circadian_RA_Ferguson2018", "Chronotype_Jones2019",
  "Daytime_Nap_Dashti2021", "Sleep_Duration_Dashti2019", "Insomnia_Watanabe2022", "OSA_FinnGen_R12"
)

mediators <- c(
  "DTI_ALPS_Mean_Huang2025",
  "PVS_WM_Duperron2023", "PVS_BG_Duperron2023", "PVS_HIP_Duperron2023",
  "CPV_LH_BIG40", "CPV_RH_BIG40",
  "BAG_Jawinski2025_EUR"
)

ad_outcomes <- c(
  "AD_IGAP_Kunkle2019", "AD_FinnGen_R12", "AD_Bellenguez2022",
  "CSF_Abeta42_Jansen2022", "CSF_ptau_Jansen2022"
)
continuous_outcomes <- c("CSF_Abeta42_Jansen2022", "CSF_ptau_Jansen2022")

I_mat <- NULL
if (file.exists(ldsc_i_csv)) {
  raw_I <- read.csv(ldsc_i_csv, row.names = 1, check.names = FALSE)
  I_mat <- as.matrix(raw_I)
  d_I <- sqrt(pmax(diag(I_mat), 1e-6))
  I_mat <- I_mat / outer(d_I, d_I)
  diag(I_mat) <- 1.0
  I_mat[I_mat > 1] <- 1.0; I_mat[I_mat < -1] <- -1.0
}

gwas_store <- list()
clump_cache <- new.env(parent = emptyenv())
all_s2_traits <- unique(c(
  sleep_traits, mediators, ad_outcomes,
  "SBP_Keaton2024", "WMH_BIG40", "LVV_LH_BIG40", "TBV_BrainSegNotVent_BIG40"
))

bim_map <- fread(paste0(bfile, ".bim"), select = c(1, 2, 4, 5, 6), col.names = c("CHR", "BIM_RSID", "BP", "BIM_A1", "BIM_A2"))
bim_map <- bim_map[!duplicated(bim_map[, .(CHR, BP)])]
setkey(bim_map, CHR, BP)

map_rsids_if_needed <- function(dt, tr_name = "") {
  rs_frac <- mean(grepl("^rs", head(dt$SNP, 5000)))
  if (is.finite(rs_frac) && rs_frac >= 0.50) return(dt)
  if (!all(c("CHR", "BP") %in% names(dt))) return(dt[0])
  m <- merge(dt, bim_map, by = c("CHR", "BP"))
  if (all(c("A1", "A2") %in% names(m))) {
    ok_al <- ((m$A1 == m$BIM_A1) & (m$A2 == m$BIM_A2)) | ((m$A1 == m$BIM_A2) & (m$A2 == m$BIM_A1))
    m <- m[ok_al]
  }
  match_frac <- nrow(m) / max(1, nrow(dt))
  if (match_frac < 0.35) {
    message(sprintf("[WARN] Skipping %s: GRCh37 (CHR,BP) match rate %.3f < 0.35 (likely GRCh38 without liftover)", tr_name, match_frac))
    return(dt[0])
  }
  m[, SNP := BIM_RSID]
  m[, c("BIM_RSID", "BIM_A1", "BIM_A2") := NULL]
  m[!duplicated(SNP)]
}

preload_track <- function(track) {
  message(sprintf("[Stage 2] Pre-indexing candidate SNP universe (P < 5e-6) for track=%s...", track))
  cand_snps <- character(0); avail <- character(0)
  for (tr in all_s2_traits) {
    fp <- file.path(clean_dir, paste0(tr, "_clean_", track, ".tsv.gz"))
    if (!file.exists(fp)) next
    avail <- c(avail, tr)
    dt <- fread(fp, select = c("SNP", "CHR", "BP", "P"))
    dt <- map_rsids_if_needed(dt)
    cand_snps <- unique(c(cand_snps, dt[grepl("^rs", SNP) & is.finite(P) & P < 5e-6]$SNP))
    rm(dt); gc(FALSE)
  }
  message(sprintf("[Stage 2] Track=%s candidate universe: %d rsIDs across %d traits.", track, length(cand_snps), length(avail)))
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
  if (nrow(sub) == 0) { assign(key, character(0), envir = clump_cache); return(character(0)) }
  tmp <- tempfile("clump_s2_"); dir.create(tmp)
  assoc_f <- file.path(tmp, "assoc.tsv"); out_p <- file.path(tmp, "out")
  fwrite(sub, assoc_f, sep = "\t")
  rc <- system2("plink", args = c(
    "--bfile", bfile, "--clump", assoc_f,
    "--clump-p1", as.character(p_thresh), "--clump-r2", "0.001", "--clump-kb", "10000",
    "--clump-snp-field", "SNP", "--clump-field", "P", "--out", out_p
  ), stdout = FALSE, stderr = FALSE)
  cf <- paste0(out_p, ".clumped")
  snps <- if (rc == 0 && file.exists(cf)) fread(cf)$SNP else character(0)
  unlink(tmp, recursive = TRUE)
  assign(key, snps, envir = clump_cache)
  snps
}

weighted_median_est <- function(beta_iv, weights) {
  ord <- order(beta_iv); b <- beta_iv[ord]; w <- weights[ord]
  cw <- (cumsum(w) - 0.5 * w) / sum(w)
  idx <- which(cw >= 0.5)[1]
  if (is.na(idx)) return(NA_real_)
  if (idx == 1) return(b[1])
  b[idx - 1] + (0.5 - cw[idx - 1]) / (cw[idx] - cw[idx - 1]) * (b[idx] - b[idx - 1])
}

run_mr_pair <- function(exp_trait, out_trait, track = "full", p_thresh = 5e-8, step_lbl = "StepA") {
  exp_dt <- load_gwas(exp_trait, track); out_dt <- load_gwas(out_trait, track)
  if (is.null(exp_dt) || is.null(out_dt)) return(NULL)
  ivs <- clump_trait(exp_trait, track, p_thresh)
  if (length(ivs) == 0) return(NULL)
  e <- exp_dt[J(ivs), nomatch = 0L]; o <- out_dt[J(e$SNP), nomatch = 0L]
  m <- merge(e, o, by = "SNP", suffixes = c("_exp", "_out"))
  if (nrow(m) == 0) return(NULL)
  same <- (m$A1_exp == m$A1_out) & (m$A2_exp == m$A2_out)
  swap <- (m$A1_exp == m$A2_out) & (m$A2_exp == m$A1_out)
  m <- m[same | swap]
  if (nrow(m) == 0) return(NULL)
  m[, BETA_out_h := ifelse(A1_exp == A1_out, BETA_out, -BETA_out)]
  m[, r2_exp := (Z_exp^2) / (Z_exp^2 + N_exp)]
  m[, r2_out := (Z_out^2) / (Z_out^2 + N_out)]
  m_st <- m[r2_exp > r2_out]
  if (nrow(m_st) == 0) return(NULL)

  bx <- m_st$BETA_exp; sex <- m_st$SE_exp; by <- m_st$BETA_out_h; sey <- m_st$SE_out
  nsnp <- nrow(m_st); mean_F <- mean((bx / sex)^2)

  # Record bivariate LDSC overlap intercept if available (key UKB overlap diagnostic)
  ldsc_I <- if (!is.null(I_mat) && exp_trait %in% rownames(I_mat) && out_trait %in% colnames(I_mat)) {
    I_mat[exp_trait, out_trait]
  } else NA_real_

  if (nsnp == 1) {
    ivw_b <- by / bx; ivw_se <- abs(sey / bx); ivw_p <- 2 * pnorm(-abs(ivw_b / ivw_se))
    Q_p <- NA_real_; wm_b <- NA_real_; wm_p <- NA_real_; eg_int_p <- NA_real_
  } else {
    w <- 1 / (sey^2)
    ivw_b <- sum(w * bx * by) / sum(w * bx^2)
    Q_stat <- sum(w * (by - ivw_b * bx)^2)
    Q_p <- pchisq(Q_stat, df = nsnp - 1, lower.tail = FALSE)
    ivw_se <- sqrt(max(1.0, Q_stat / (nsnp - 1)) / sum(w * bx^2))
    ivw_p <- 2 * pnorm(-abs(ivw_b / ivw_se))

    if (nsnp >= 3) {
      wm_b <- weighted_median_est(by / bx, (bx^2) / (sey^2))
      set.seed(42)
      boot_wm <- replicate(300, {
        bxs <- rnorm(nsnp, bx, sex); bys <- rnorm(nsnp, by, sey)
        weighted_median_est(bys / bxs, (bxs^2) / (sey^2))
      })
      wm_se <- sd(boot_wm, na.rm = TRUE)
      wm_p <- if (is.finite(wm_se) && wm_se > 0) 2 * pnorm(-abs(wm_b / wm_se)) else NA_real_
      sgn <- ifelse(bx < 0, -1, 1)
      fit_eg <- tryCatch(lm((by * sgn) ~ (bx * sgn), weights = w), error = function(e) NULL)
      if (!is.null(fit_eg)) {
        sm <- summary(fit_eg)$coefficients
        rse_scale <- max(1.0, summary(fit_eg)$sigma) / summary(fit_eg)$sigma
        eg_int_p <- 2 * pt(-abs(sm[1, 1] / (sm[1, 2] * rse_scale)), df = nsnp - 2)
      } else eg_int_p <- NA_real_
    } else {
      wm_b <- NA_real_; wm_p <- NA_real_; eg_int_p <- NA_real_
    }
  }

  # Overlap-bias diagnostic: Burgess et al. 2016 relative bias ~ rho_overlap / mean_F
  overlap_bias_flag <- if (!is.na(ldsc_I) && abs(ldsc_I) > 0.15 && mean_F < 30) "HIGH_OVERLAP_BIAS_RISK" else
                       if (!is.na(ldsc_I) && abs(ldsc_I) > 0.15) "MODERATE_OVERLAP_CHECK_MRLAP" else "LOW_OVERLAP"

  data.table(
    step = step_lbl, track = track, p_thresh = p_thresh,
    exposure = exp_trait, outcome = out_trait,
    n_iv = nsnp, mean_F = round(mean_F, 2),
    ldsc_overlap_rho = round(ldsc_I, 4),
    overlap_bias_flag = overlap_bias_flag,
    ivw_beta = ivw_b, ivw_se = ivw_se, ivw_p = ivw_p,
    wm_beta = wm_b, wm_p = wm_p,
    egger_int_p = eg_int_p, cochran_Q_p = Q_p
  )
}

mvmr_clump_cache <- new.env(parent = emptyenv())
clump_mvmr_exposures <- function(block_key, dts) {
  if (exists(block_key, envir = mvmr_clump_cache)) return(get(block_key, envir = mvmr_clump_cache))
  gws_union <- unique(unlist(lapply(dts, function(d) d[P < 5e-8]$SNP)))
  common_exp <- Reduce(intersect, lapply(dts, function(d) d$SNP))
  cand_snps <- intersect(gws_union, common_exp)
  if (length(cand_snps) < length(dts) + 3) {
    assign(block_key, character(0), envir = mvmr_clump_cache)
    return(character(0))
  }
  min_p <- rep(1.0, length(cand_snps))
  for (d in dts) min_p <- pmin(min_p, d[J(cand_snps)]$P, na.rm = TRUE)
  tmp <- tempfile("mvmr_s2_"); dir.create(tmp)
  assoc_f <- file.path(tmp, "joint.tsv"); out_p <- file.path(tmp, "clump")
  fwrite(data.table(SNP = cand_snps, P = min_p), assoc_f, sep = "\t")
  rc <- system2("plink", args = c(
    "--bfile", bfile, "--clump", assoc_f,
    "--clump-p1", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000",
    "--clump-snp-field", "SNP", "--clump-field", "P", "--out", out_p
  ), stdout = FALSE, stderr = FALSE)
  cf <- paste0(out_p, ".clumped")
  res <- if (rc == 0 && file.exists(cf)) fread(cf)$SNP else character(0)
  unlink(tmp, recursive = TRUE)
  assign(block_key, res, envir = mvmr_clump_cache)
  res
}

run_med_mvmr <- function(block_name, exp_traits, out_trait, track = "full") {
  dts <- lapply(exp_traits, function(tr) load_gwas(tr, track))
  out_dt <- load_gwas(out_trait, track)
  if (any(sapply(dts, is.null)) || is.null(out_dt)) return(NULL)
  names(dts) <- exp_traits
  k <- length(exp_traits)

  block_key <- paste(block_name, track, paste(exp_traits, collapse = "+"), sep = "__")
  clumped_all <- clump_mvmr_exposures(block_key, dts)
  clumped_snps <- intersect(clumped_all, out_dt$SNP)
  if (length(clumped_snps) < k + 3) return(NULL)

  ref <- dts[[1]][J(clumped_snps)]
  n_iv <- nrow(ref); BXG <- matrix(NA_real_, n_iv, k); seBXG <- matrix(NA_real_, n_iv, k); keep <- rep(TRUE, n_iv)
  BXG[, 1] <- ref$BETA; seBXG[, 1] <- ref$SE
  for (j in 2:k) {
    cur <- dts[[j]][J(clumped_snps)]
    same <- (cur$A1 == ref$A1) & (cur$A2 == ref$A2); swap <- (cur$A1 == ref$A2) & (cur$A2 == ref$A1)
    keep <- keep & (same | swap)
    BXG[, j] <- ifelse(same, cur$BETA, ifelse(swap, -cur$BETA, NA_real_)); seBXG[, j] <- cur$SE
  }
  o_cur <- out_dt[J(clumped_snps)]
  o_same <- (o_cur$A1 == ref$A1) & (o_cur$A2 == ref$A2); o_swap <- (o_cur$A1 == ref$A2) & (o_cur$A2 == ref$A1)
  keep <- keep & (o_same | o_swap)
  BYG <- ifelse(o_same, o_cur$BETA, ifelse(o_swap, -o_cur$BETA, NA_real_)); seBYG <- o_cur$SE
  BXG <- BXG[keep, , drop = FALSE]; seBXG <- seBXG[keep, , drop = FALSE]
  BYG <- BYG[keep]; seBYG <- seBYG[keep]; snps_ok <- clumped_snps[keep]
  if (nrow(BXG) < k + 3) return(NULL)

  p_cov <- diag(k)
  if (!is.null(I_mat) && all(exp_traits %in% rownames(I_mat))) p_cov <- I_mat[exp_traits, exp_traits, drop = FALSE]
  gencov_list <- phenocov_mvmr(p_cov, seBXG)
  r_in <- format_mvmr(BXGs = BXG, BYG = BYG, seBXGs = seBXG, seBYG = seBYG, RSID = snps_ok)
  sres <- tryCatch(suppressMessages(strength_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  pres <- tryCatch(suppressMessages(pleiotropy_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  ires <- tryCatch(suppressMessages(ivw_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  if (is.null(ires)) return(NULL)

  data.table(
    block = block_name, track = track, primary_mediator = exp_traits[1],
    exposure = exp_traits, outcome = out_trait, n_joint_iv = nrow(BXG),
    F_cond = if (!is.null(sres)) round(as.numeric(sres[1, ]), 2) else rep(NA_real_, k),
    mvmr_beta = as.numeric(ires[, 1]), mvmr_se = as.numeric(ires[, 2]), mvmr_p = as.numeric(ires[, 4]),
    Q_A = if (!is.null(pres)) round(as.numeric(pres$Qstat), 2) else NA_real_,
    Q_A_p = if (!is.null(pres)) as.numeric(pres$Qpval) else NA_real_
  )
}

message("=== Stage 2A, 2B & 2C: Bidirectional Step A/B & Mediator Atrophy MVMR (per track, low RAM) ===")
s2_rows <- list(); idx <- 1L
mvmr_rows <- list(); midx <- 1L
for (track in c("full", "noAPOE")) {
  gwas_store <<- preload_track(track)
  for (slp in sleep_traits) {
    pt_list <- if (length(clump_trait(slp, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (med in mediators) {
      for (pt in pt_list) {
        r <- run_mr_pair(slp, med, track, pt, "StepA_Forward")
        if (!is.null(r)) { s2_rows[[idx]] <- r; idx <- idx + 1L }
      }
    }
  }
  for (med in mediators) {
    pt_list <- if (length(clump_trait(med, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (slp in sleep_traits) {
      for (pt in pt_list) {
        r <- run_mr_pair(med, slp, track, pt, "StepA_Reverse")
        if (!is.null(r)) { s2_rows[[idx]] <- r; idx <- idx + 1L }
      }
    }
  }
  for (med in mediators) {
    pt_list <- if (length(clump_trait(med, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (out in ad_outcomes) {
      for (pt in pt_list) {
        r <- run_mr_pair(med, out, track, pt, "StepB_Forward")
        if (!is.null(r)) { s2_rows[[idx]] <- r; idx <- idx + 1L }
      }
    }
  }
  for (out in ad_outcomes) {
    for (med in mediators) {
      r <- run_mr_pair(out, med, track, 5e-8, "StepB_Reverse")
      if (!is.null(r)) { s2_rows[[idx]] <- r; idx <- idx + 1L }
    }
  }
  for (med in setdiff(mediators, "BAG_Jawinski2025_EUR")) {
    blocks <- list(
      MedBlock_Vascular = c(med, "SBP_Keaton2024", "WMH_BIG40"),
      MedBlock_Atrophy  = c(med, "LVV_LH_BIG40", "TBV_BrainSegNotVent_BIG40"),
      MedBlock_vs_BAG   = c(med, "BAG_Jawinski2025_EUR")
    )
    for (bname in names(blocks)) {
      for (out in ad_outcomes) {
        r <- run_med_mvmr(bname, blocks[[bname]], out, track)
        if (!is.null(r)) { mvmr_rows[[midx]] <- r; midx <- midx + 1L }
      }
    }
  }
  gwas_store <<- list(); gc(FALSE)
}

s2_mr <- rbindlist(s2_rows, fill = TRUE)
s2_mr[, ivw_fdr := p.adjust(ivw_p, method = "BH"), by = .(step, track, p_thresh)]
fwrite(s2_mr, file.path(out_dir, "Stage2_StepAB_Bidirectional_MR.csv"))
message(sprintf("[Stage 2A/B] Saved %d MR rows.", nrow(s2_mr)))

med_mvmr <- rbindlist(mvmr_rows, fill = TRUE)
fwrite(med_mvmr, file.path(out_dir, "Stage2_Mediator_Atrophy_MVMR.csv"))
message(sprintf("[Stage 2C] Saved %d mediator MVMR rows.", nrow(med_mvmr)))

message("=== Stage 2D: 2-Step Mediation Indirect Effect & Non-Collapsibility Guardrail ===")
stepA <- s2_mr[step == "StepA_Forward" & p_thresh == 5e-8,
               .(track, sleep = exposure, mediator = outcome,
                 beta1 = ivw_beta, se1 = ivw_se, p1 = ivw_p, n_iv1 = n_iv, overlap_flag = overlap_bias_flag)]
stepB <- s2_mr[step == "StepB_Forward" & p_thresh == 5e-8,
               .(track, mediator = exposure, outcome,
                 beta2 = ivw_beta, se2 = ivw_se, p2 = ivw_p, n_iv2 = n_iv)]
med_tab <- merge(stepA, stepB, by = c("track", "mediator"), allow.cartesian = TRUE)
med_tab[, indirect_beta := beta1 * beta2]
med_tab[, indirect_se := sqrt((beta1^2) * (se2^2) + (beta2^2) * (se1^2))]
med_tab[, indirect_z := indirect_beta / indirect_se]
med_tab[, indirect_p := 2 * pnorm(-abs(indirect_z))]
med_tab[, indirect_fdr := p.adjust(indirect_p, method = "BH"), by = track]

# Merge Stage 1 total effect to compute linear-scale mediation proportion ONLY for continuous CSF Core 1
if (file.exists(s1_mr_csv)) {
  s1 <- fread(s1_mr_csv)[direction == "forward" & p_thresh == 5e-8,
                         .(track, sleep = exposure, outcome, total_beta = ivw_beta, total_p = ivw_p)]
  med_tab <- merge(med_tab, s1, by = c("track", "sleep", "outcome"), all.x = TRUE)
  med_tab[, prop_mediated := ifelse(
    outcome %in% continuous_outcomes & is.finite(total_beta) & abs(total_beta) > 1e-6,
    round(indirect_beta / total_beta, 4),
    NA_real_
  )]
  med_tab[, mediation_scale_note := ifelse(
    outcome %in% continuous_outcomes,
    "LINEAR_CONTINUOUS_CSF",
    "BINARY_AD_INDIRECT_EFFECT_ONLY_NONCOLLAPSIBLE"
  )]
}

fwrite(med_tab[order(indirect_p)], file.path(out_dir, "Stage2_TwoStep_Mediation_Summary.csv"))
message(sprintf("[Stage 2D] Saved %d mediation triplets. Top hits (indirect_p < 0.05):", nrow(med_tab)))
print(med_tab[indirect_p < 0.05][order(indirect_p)][1:min(25, .N),
  .(track, sleep, mediator, outcome, indirect_beta = round(indirect_beta, 5),
    indirect_p = signif(indirect_p, 3), indirect_fdr = signif(indirect_fdr, 3), overlap_flag)])
