#!/usr/bin/env Rscript
# Stage 2B (v3.2 — CSF Core 1 Supplement after GRCh38 -> GRCh37 Liftover & rsID Mapping):
#   1. Total Effect MR: Sleep/Circadian <-> CSF Core 1 (CSF_Abeta42_Jansen2022, CSF_ptau_Jansen2022)
#   2. Step B MR: MRI Clearance Mediators (DTI-ALPS, PVS_WM/BG/HIP, CPV_LH/RH, BAG) <-> CSF Core 1
#   3. Step C Block-wise MVMR: Each mediator adjusted for Vascular (SBP+WMH), Atrophy (LVV+TBV), BAG -> CSF Core 1
#   4. Step D Exact Linear Mediation Proportion: combines Stage 2 Step A (Sleep -> Mediator),
#      Step B (Mediator -> CSF), and Total Effect (Sleep -> CSF) with Delta/Sobel SE & P.

suppressPackageStartupMessages({
  library(data.table)
  library(MVMR)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir   <- if (length(args) >= 1) args[1] else "work/clean"
bfile       <- if (length(args) >= 2) args[2] else "work/ref/g1000_eur"
ldsc_i_csv  <- if (length(args) >= 3) args[3] else "work/power_gate/Stage0_5_LDSC_Overlap_Intercepts_full.csv"
s2_stepa    <- if (length(args) >= 4) args[4] else "work/stage2_mediation/Stage2_StepAB_Bidirectional_MR.csv"
out_dir     <- if (length(args) >= 5) args[5] else "work/stage2_csf"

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

csf_outcomes <- c("CSF_Abeta42_Jansen2022", "CSF_ptau_Jansen2022")

I_mat <- NULL
if (file.exists(ldsc_i_csv)) {
  raw_I <- read.csv(ldsc_i_csv, row.names = 1, check.names = FALSE)
  I_mat <- as.matrix(raw_I)
  d_I <- sqrt(pmax(diag(I_mat), 1e-6))
  I_mat <- I_mat / outer(d_I, d_I)
  diag(I_mat) <- 1.0
  I_mat[I_mat > 1] <- 1.0; I_mat[I_mat < -1] <- -1.0
}

gwas_store  <- list()
clump_cache <- new.env(parent = emptyenv())
all_traits  <- unique(c(
  sleep_traits, mediators, csf_outcomes,
  "SBP_Keaton2024", "WMH_BIG40", "LVV_LH_BIG40", "TBV_BrainSegNotVent_BIG40"
))

bim_map <- fread(paste0(bfile, ".bim"), select = c(1, 2, 4, 5, 6),
                 col.names = c("CHR", "BIM_RSID", "BP", "BIM_A1", "BIM_A2"))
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
    message(sprintf("[WARN] Skipping %s: GRCh37 (CHR,BP) match rate %.3f < 0.35", tr_name, match_frac))
    return(dt[0])
  }
  m[, SNP := BIM_RSID]
  m[, c("BIM_RSID", "BIM_A1", "BIM_A2") := NULL]
  m[!duplicated(SNP)]
}

preload_track <- function(track) {
  message(sprintf("[Stage 2B-CSF] Pre-indexing candidate SNP universe (P < 5e-6) for track=%s...", track))
  cand_snps <- character(0); avail <- character(0)
  for (tr in all_traits) {
    fp <- file.path(clean_dir, paste0(tr, "_clean_", track, ".tsv.gz"))
    if (!file.exists(fp)) next
    avail <- c(avail, tr)
    dt <- fread(fp, select = c("SNP", "CHR", "BP", "P"))
    dt <- map_rsids_if_needed(dt, tr)
    cand_snps <- unique(c(cand_snps, dt[is.finite(P) & P < 5e-6 & grepl("^rs", SNP), SNP]))
  }
  message(sprintf("[Stage 2B-CSF] Track=%s candidate universe: %d rsIDs across %d traits.",
                  track, length(cand_snps), length(avail)))
  store <- list()
  for (tr in avail) {
    fp <- file.path(clean_dir, paste0(tr, "_clean_", track, ".tsv.gz"))
    dt <- fread(fp, select = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"))
    dt <- map_rsids_if_needed(dt, tr)
    dt <- dt[SNP %in% cand_snps & is.finite(BETA) & is.finite(SE) & SE > 0 & is.finite(P)]
    setkey(dt, SNP)
    store[[tr]] <- dt
  }
  gc(FALSE)
  store
}

load_gwas <- function(trait) gwas_store[[trait]]

clump_trait <- function(trait, track = "full", p_thresh = 5e-8) {
  key <- paste0(trait, "__", track, "__", p_thresh)
  if (exists(key, envir = clump_cache)) return(get(key, envir = clump_cache))
  dt <- load_gwas(trait)
  if (is.null(dt) || nrow(dt) == 0) return(character(0))
  sub <- dt[P < p_thresh, .(SNP, P)]
  if (nrow(sub) == 0) { assign(key, character(0), envir = clump_cache); return(character(0)) }
  tmp <- tempfile("clump_csf_"); dir.create(tmp)
  assoc_f <- file.path(tmp, "a.tsv"); out_p <- file.path(tmp, "c")
  fwrite(sub, assoc_f, sep = "\t")
  rc <- system2("plink", args = c(
    "--bfile", bfile, "--clump", assoc_f,
    "--clump-p1", as.character(p_thresh), "--clump-p2", as.character(p_thresh),
    "--clump-r2", "0.001", "--clump-kb", "10000", "--out", out_p
  ), stdout = FALSE, stderr = FALSE)
  res <- character(0)
  if (rc == 0 && file.exists(paste0(out_p, ".clumped"))) {
    cl <- tryCatch(fread(paste0(out_p, ".clumped")), error = function(e) NULL)
    if (!is.null(cl) && "SNP" %in% names(cl)) res <- cl$SNP
  }
  unlink(tmp, recursive = TRUE)
  assign(key, res, envir = clump_cache)
  res
}

harmonize_two <- function(e, o) {
  m <- merge(e, o, by = "SNP", suffixes = c("_e", "_o"))
  same <- (m$A1_e == m$A1_o & m$A2_e == m$A2_o)
  flip <- (m$A1_e == m$A2_o & m$A2_e == m$A1_o)
  m <- m[same | flip]
  m[A1_e == A2_o & A2_e == A1_o, BETA_o := -BETA_o]
  m
}

weighted_median_est <- function(bx, by, sy, n_boot = 300L) {
  b_iv <- by / bx
  w <- (bx / sy)^2
  w <- w / sum(w)
  calc_wm <- function(b_vec, w_vec) {
    ord <- order(b_vec); b_s <- b_vec[ord]; w_s <- w_vec[ord]
    cw <- cumsum(w_s) - 0.5 * w_s
    approx(cw, b_s, xout = 0.5, rule = 2)$y
  }
  est <- calc_wm(b_iv, w)
  set.seed(42)
  boots <- replicate(n_boot, calc_wm(rnorm(length(b_iv), b_iv, sy / abs(bx)), w))
  se <- sd(boots, na.rm = TRUE)
  c(b = est, se = se, p = 2 * pnorm(-abs(est / se)))
}

run_mr_pair <- function(exp_trait, out_trait, track = "full", p_thresh = 5e-8, step_lbl = "StepB") {
  exp_dt <- load_gwas(exp_trait); out_dt <- load_gwas(out_trait)
  if (is.null(exp_dt) || is.null(out_dt) || nrow(exp_dt) == 0 || nrow(out_dt) == 0) return(NULL)
  ivs <- clump_trait(exp_trait, track, p_thresh)
  if (length(ivs) == 0) return(NULL)
  e <- exp_dt[J(ivs), nomatch = 0L]; o <- out_dt[J(e$SNP), nomatch = 0L]
  m <- harmonize_two(e, o)
  n_iv <- nrow(m)
  if (n_iv < 1) return(NULL)

  bx <- m$BETA_e; sx <- m$SE_e; by <- m$BETA_o; sy <- m$SE_o
  f_mean <- mean((bx / sx)^2)

  if (n_iv == 1) {
    b <- by / bx; se <- abs(sy / bx); p <- 2 * pnorm(-abs(b / se))
    return(data.table(
      step = step_lbl, track = track, p_thresh = p_thresh,
      exposure = exp_trait, outcome = out_trait, n_iv = 1L, mean_F = round(f_mean, 2),
      ivw_beta = round(b, 5), ivw_se = round(se, 5), ivw_p = signif(p, 4),
      wm_beta = NA_real_, wm_p = NA_real_, egger_int_p = NA_real_,
      q_p = NA_real_, loo_max_p = signif(p, 4), method = "Wald_ratio"
    ))
  }

  w <- 1 / (sy^2)
  ivw_b <- sum(w * bx * by) / sum(w * bx^2)
  Q <- sum(w * (by - ivw_b * bx)^2)
  q_p <- pchisq(Q, df = n_iv - 1, lower.tail = FALSE)
  phi <- max(1, Q / (n_iv - 1))
  ivw_se <- sqrt(phi / sum(w * bx^2))
  ivw_p <- 2 * pnorm(-abs(ivw_b / ivw_se))

  wm_b <- wm_p <- eg_int_p <- loo_max_p <- NA_real_
  if (n_iv >= 3) {
    wm <- weighted_median_est(bx, by, sy)
    wm_b <- round(wm["b"], 5); wm_p <- signif(wm["p"], 4)
    eg_fit <- tryCatch(summary(lm(by ~ bx, weights = w)), error = function(e) NULL)
    if (!is.null(eg_fit) && nrow(eg_fit$coefficients) >= 2) {
      eg_int_p <- signif(eg_fit$coefficients[1, 4], 4)
    }
    loo_ps <- sapply(seq_len(n_iv), function(k) {
      wk <- w[-k]; bxk <- bx[-k]; byk <- by[-k]
      bk <- sum(wk * bxk * byk) / sum(wk * bxk^2)
      Qk <- sum(wk * (byk - bk * bxk)^2)
      sek <- sqrt(max(1, Qk / (length(wk) - 1)) / sum(wk * bxk^2))
      2 * pnorm(-abs(bk / sek))
    })
    loo_max_p <- signif(max(loo_ps, na.rm = TRUE), 4)
  }

  data.table(
    step = step_lbl, track = track, p_thresh = p_thresh,
    exposure = exp_trait, outcome = out_trait, n_iv = as.integer(n_iv), mean_F = round(f_mean, 2),
    ivw_beta = round(ivw_b, 5), ivw_se = round(ivw_se, 5), ivw_p = signif(ivw_p, 4),
    wm_beta = wm_b, wm_p = wm_p, egger_int_p = eg_int_p,
    q_p = signif(q_p, 4), loo_max_p = loo_max_p, method = "IVW_MRE"
  )
}

run_med_mvmr <- function(block_name, exp_traits, out_trait, track = "full") {
  dts <- lapply(exp_traits, load_gwas)
  out_dt <- load_gwas(out_trait)
  if (any(sapply(dts, function(x) is.null(x) || nrow(x) == 0)) || is.null(out_dt) || nrow(out_dt) == 0) return(NULL)
  names(dts) <- exp_traits
  k <- length(exp_traits)

  block_key <- paste(block_name, track, paste(exp_traits, collapse = "+"), sep = "__")
  clumped_all <- if (exists(block_key, envir = clump_cache)) {
    get(block_key, envir = clump_cache)
  } else {
    all_sig <- rbindlist(lapply(exp_traits, function(tr) dts[[tr]][P < 5e-8, .(SNP, P)]))
    if (nrow(all_sig) < k + 2) {
      all_sig <- rbindlist(lapply(exp_traits, function(tr) dts[[tr]][P < 5e-6, .(SNP, P)]))
    }
    if (nrow(all_sig) < k + 2) {
      assign(block_key, character(0), envir = clump_cache); return(NULL)
    }
    all_sig <- all_sig[, .(P = min(P)), by = SNP]
    tmp <- tempfile("mvmr_csf_"); dir.create(tmp)
    af <- file.path(tmp, "u.tsv"); op <- file.path(tmp, "c")
    fwrite(all_sig, af, sep = "\t")
    rc <- system2("plink", args = c(
      "--bfile", bfile, "--clump", af,
      "--clump-p1", "5e-6", "--clump-p2", "5e-6",
      "--clump-r2", "0.001", "--clump-kb", "10000", "--out", op
    ), stdout = FALSE, stderr = FALSE)
    res_c <- character(0)
    if (rc == 0 && file.exists(paste0(op, ".clumped"))) {
      cl <- tryCatch(fread(paste0(op, ".clumped")), error = function(e) NULL)
      if (!is.null(cl) && "SNP" %in% names(cl)) res_c <- cl$SNP
    }
    unlink(tmp, recursive = TRUE)
    assign(block_key, res_c, envir = clump_cache)
    res_c
  }
  if (length(clumped_all) < k + 2) return(NULL)

  base <- dts[[1]][J(clumped_all), nomatch = 0L, .(SNP, A1_ref = A1, A2_ref = A2, B1 = BETA, S1 = SE)]
  for (j in 2:k) {
    dj <- dts[[j]][J(base$SNP), nomatch = 0L, .(SNP, A1, A2, BETA, SE)]
    base <- merge(base, dj, by = "SNP")
    same <- (base$A1_ref == base$A1 & base$A2_ref == base$A2)
    flip <- (base$A1_ref == base$A2 & base$A2_ref == base$A1)
    base <- base[same | flip]
    base[A1_ref == A2 & A2_ref == A1, BETA := -BETA]
    setnames(base, c("BETA", "SE"), c(paste0("B", j), paste0("S", j)))
    base[, c("A1", "A2") := NULL]
  }
  do <- out_dt[J(base$SNP), nomatch = 0L, .(SNP, A1, A2, BETA, SE)]
  base <- merge(base, do, by = "SNP")
  same <- (base$A1_ref == base$A1 & base$A2_ref == base$A2)
  flip <- (base$A1_ref == base$A2 & base$A2_ref == base$A1)
  base <- base[same | flip]
  base[A1_ref == A2 & A2_ref == A1, BETA := -BETA]
  if (nrow(base) < k + 3) return(NULL)

  BXGs <- as.matrix(base[, paste0("B", 1:k), with = FALSE])
  seBXGs <- as.matrix(base[, paste0("S", 1:k), with = FALSE])
  f_dat <- format_mvmr(BXGs = BXGs, BYG = base$BETA, seBXGs = seBXGs, seBYG = base$SE, RSID = base$SNP)

  gencov <- 0
  if (!is.null(I_mat) && all(exp_traits %in% rownames(I_mat))) {
    p_cov <- I_mat[exp_traits, exp_traits, drop = FALSE]
    gencov <- tryCatch(phenocov_mvmr(p_cov, seBXGs), error = function(e) 0)
  }
  sres <- tryCatch(strength_mvmr(r_input = f_dat, gencov = gencov), error = function(e) NULL)
  mres <- tryCatch(ivw_mvmr(r_input = f_dat, gencov = gencov), error = function(e) NULL)
  if (is.null(mres)) return(NULL)
  f_cond <- if (!is.null(sres)) as.numeric(sres[1, ]) else rep(NA_real_, k)

  data.table(
    block = block_name, track = track, outcome = out_trait,
    exposure = exp_traits, n_iv_union = nrow(base),
    mvmr_beta = round(mres[, 1], 5), mvmr_se = round(mres[, 2], 5), mvmr_p = signif(mres[, 4], 4),
    cond_F = round(f_cond, 2),
    mvmr_status = ifelse(is.finite(f_cond) & f_cond >= 10, "VALID_STRONG_MVMR", "WEAK_COND_IV")
  )
}

tot_rows <- list(); tidx <- 1L
sb_rows  <- list(); sidx <- 1L
mv_rows  <- list(); midx <- 1L

for (track in c("full", "noAPOE")) {
  gwas_store <<- preload_track(track)

  # 1. Total Effect: Sleep <-> CSF Core 1
  for (slp in sleep_traits) {
    pt_list <- if (length(clump_trait(slp, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (out in csf_outcomes) {
      for (pt in pt_list) {
        r <- run_mr_pair(slp, out, track, pt, "Total_Sleep_to_CSF")
        if (!is.null(r)) { tot_rows[[tidx]] <- r; tidx <- tidx + 1L }
      }
    }
  }
  for (out in csf_outcomes) {
    pt_list <- if (length(clump_trait(out, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (slp in sleep_traits) {
      for (pt in pt_list) {
        r <- run_mr_pair(out, slp, track, pt, "Reverse_CSF_to_Sleep")
        if (!is.null(r)) { tot_rows[[tidx]] <- r; tidx <- tidx + 1L }
      }
    }
  }

  # 2. Step B: Mediator <-> CSF Core 1
  for (med in mediators) {
    pt_list <- if (length(clump_trait(med, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (out in csf_outcomes) {
      for (pt in pt_list) {
        r <- run_mr_pair(med, out, track, pt, "StepB_Forward_CSF")
        if (!is.null(r)) { sb_rows[[sidx]] <- r; sidx <- sidx + 1L }
      }
    }
  }
  for (out in csf_outcomes) {
    pt_list <- if (length(clump_trait(out, track, 5e-8)) < 3) c(5e-8, 5e-6) else c(5e-8)
    for (med in mediators) {
      for (pt in pt_list) {
        r <- run_mr_pair(out, med, track, pt, "StepB_Reverse_CSF")
        if (!is.null(r)) { sb_rows[[sidx]] <- r; sidx <- sidx + 1L }
      }
    }
  }

  # 3. Step C: Block-wise MVMR adjusting mediators for Vascular / Atrophy / BAG -> CSF Core 1
  for (med in setdiff(mediators, "BAG_Jawinski2025_EUR")) {
    blocks <- list(
      MedBlock_Vascular = c(med, "SBP_Keaton2024", "WMH_BIG40"),
      MedBlock_Atrophy  = c(med, "LVV_LH_BIG40", "TBV_BrainSegNotVent_BIG40"),
      MedBlock_vs_BAG   = c(med, "BAG_Jawinski2025_EUR")
    )
    for (bname in names(blocks)) {
      for (out in csf_outcomes) {
        r <- run_med_mvmr(bname, blocks[[bname]], out, track)
        if (!is.null(r)) { mv_rows[[midx]] <- r; midx <- midx + 1L }
      }
    }
  }

  gwas_store <<- list(); gc(FALSE)
}

tot_dt <- if (length(tot_rows) > 0) rbindlist(tot_rows, fill = TRUE) else data.table()
if (nrow(tot_dt) > 0) tot_dt[, fdr := signif(p.adjust(ivw_p, method = "BH"), 4), by = .(step, track, p_thresh)]
fwrite(tot_dt, file.path(out_dir, "Stage2_CSF_TotalEffect_MR.csv"))

sb_dt <- if (length(sb_rows) > 0) rbindlist(sb_rows, fill = TRUE) else data.table()
if (nrow(sb_dt) > 0) sb_dt[, fdr := signif(p.adjust(ivw_p, method = "BH"), 4), by = .(step, track, p_thresh)]
fwrite(sb_dt, file.path(out_dir, "Stage2_CSF_StepB_MR.csv"))

mv_dt <- if (length(mv_rows) > 0) rbindlist(mv_rows, fill = TRUE) else data.table()
fwrite(mv_dt, file.path(out_dir, "Stage2_CSF_Mediator_Atrophy_MVMR.csv"))

# 4. Step D: Exact Linear Mediation Proportion (Sleep -> Mediator -> Continuous CSF Core 1)
med_tab <- data.table()
if (file.exists(s2_stepa) && nrow(sb_dt) > 0) {
  s2a <- fread(s2_stepa)
  stepA <- s2a[step == "StepA_Forward" & p_thresh == 5e-8,
               .(track, sleep = exposure, mediator = outcome,
                 beta1 = ivw_beta, se1 = ivw_se, p1 = ivw_p, n_iv1 = n_iv)]
  stepB <- sb_dt[step == "StepB_Forward_CSF" & p_thresh == 5e-8,
                 .(track, mediator = exposure, outcome,
                   beta2 = ivw_beta, se2 = ivw_se, p2 = ivw_p, n_iv2 = n_iv)]
  if (nrow(stepA) > 0 && nrow(stepB) > 0) {
    med_tab <- merge(stepA, stepB, by = c("track", "mediator"), allow.cartesian = TRUE)
    med_tab[, indirect_beta := round(beta1 * beta2, 6)]
    med_tab[, indirect_se := round(sqrt((beta1^2) * (se2^2) + (beta2^2) * (se1^2)), 6)]
    med_tab[, indirect_z := round(indirect_beta / indirect_se, 3)]
    med_tab[, indirect_p := signif(2 * pnorm(-abs(indirect_z)), 4)]
    med_tab[, indirect_fdr := signif(p.adjust(indirect_p, method = "BH"), 4), by = track]

    if (nrow(tot_dt) > 0) {
      t_sub <- tot_dt[step == "Total_Sleep_to_CSF" & p_thresh == 5e-8,
                      .(track, sleep = exposure, outcome,
                        total_beta = ivw_beta, total_se = ivw_se, total_p = ivw_p)]
      med_tab <- merge(med_tab, t_sub, by = c("track", "sleep", "outcome"), all.x = TRUE)
      med_tab[, prop_mediated := ifelse(
        is.finite(total_beta) & abs(total_beta) > 1e-4 & sign(indirect_beta) == sign(total_beta) & total_p < 0.10,
        round(indirect_beta / total_beta, 4),
        NA_real_
      )]
      med_tab[, prop_mediated_raw := ifelse(
        is.finite(total_beta) & abs(total_beta) > 1e-6,
        round(indirect_beta / total_beta, 4),
        NA_real_
      )]
      med_tab[, mediation_note := ifelse(
        !is.finite(total_beta), "NO_TOTAL_EFFECT",
        ifelse(total_p >= 0.10, "LINEAR_CSF_TOTAL_EFFECT_NULL_PM_UNSTABLE",
        ifelse(sign(indirect_beta) != sign(total_beta), "LINEAR_CSF_INCONSISTENT_SUPPRESSION",
               "LINEAR_CONTINUOUS_CSF_VALID_PM"))
      )]
    }
    med_tab <- med_tab[order(indirect_p)]
  }
}
fwrite(med_tab, file.path(out_dir, "Stage2_CSF_Linear_Mediation_Summary.csv"))

message(sprintf("[Stage 2B-CSF] Done: TotalEffect=%d, StepB=%d, MVMR=%d, LinearMediation=%d.",
                nrow(tot_dt), nrow(sb_dt), nrow(mv_dt), nrow(med_tab)))
