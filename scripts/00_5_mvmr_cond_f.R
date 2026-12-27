#!/usr/bin/env Rscript
# Stage 0.5B (v3.2 — Fast 2-Pass GWS-Universe Cache): Block-Wise MVMR Sanderson-Windmeijer Conditional F
# Implements Sanderson et al., Statistics in Medicine (2021) using WSpiller/MVMR:
#   - Pass 1: Collects union of GWS SNPs (P < 5e-8) across all traits participating in MVMR blocks.
#   - Pass 2: Loads each trait ONCE filtered to the GWS universe (~10-20 MB/trait -> <500 MB RAM total).
#   - Runs PLINK 1.9 re-clumping + allele harmonization + LDSC overlap phenocov_mvmr + strength_mvmr
#     across all 50 blocks in ~2-4 minutes total.

suppressPackageStartupMessages({
  library(data.table)
  library(MVMR)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir   <- if (length(args) >= 1) args[1] else "work/clean"
bfile       <- if (length(args) >= 2) args[2] else "work/ref/g1000_eur"
ldsc_i_csv  <- if (length(args) >= 3) args[3] else "work/power_gate/Stage0_5_LDSC_Overlap_Intercepts_full.csv"
out_csv     <- if (length(args) >= 4) args[4] else "work/power_gate/Stage0_5_MVMR_Conditional_F.csv"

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

sleep_candidates <- c(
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

build_blocks <- function(clean_dir, track = "full") {
  avail <- sub(paste0("_clean_", track, "\\.tsv\\.gz$"), "",
               list.files(clean_dir, pattern = paste0("_clean_", track, "\\.tsv\\.gz$")))
  blocks <- list()
  for (slp in intersect(sleep_candidates, avail)) {
    cand_models <- list(
      ModelA_PsychMetab   = c(slp, "MDD_PGC2025_noUKB", "BMI_Yengo2018"),
      ModelB_Vascular     = c(slp, "SBP_Keaton2024", "WMH_BIG40"),
      ModelC_ALPS_Atrophy = c(slp, "DTI_ALPS_Mean_Huang2025", "LVV_LH_BIG40", "TBV_BrainSegNotVent_BIG40"),
      ModelD_CPV_Atrophy  = c(slp, "CPV_LH_BIG40", "LVV_LH_BIG40", "TBV_BrainSegNotVent_BIG40"),
      ModelE_Lipids       = c(slp, "LDL_GLGC2021_EUR", "HDL_GLGC2021_EUR", "TG_GLGC2021_EUR")
    )
    for (mname in names(cand_models)) {
      trs <- cand_models[[mname]]
      if (all(trs %in% avail)) {
        blocks[[paste0(mname, "__", slp)]] <- list(model = mname, traits = trs, track = track)
      }
    }
  }
  blocks
}

blocks <- build_blocks(clean_dir, track = "full")
if (length(blocks) == 0) {
  message("[MVMR Cond-F] No complete MVMR blocks available yet in ", clean_dir)
  fwrite(data.table(model=character(), track=character(), exposure=character(),
                    n_joint_iv=integer(), F_cond=numeric(), min_block_F_cond=numeric(), status=character()), out_csv)
  quit(save = "no", status = 0)
}

needed_traits <- sort(unique(unlist(lapply(blocks, function(b) b$traits))))
message(sprintf("[MVMR Cond-F] Pre-indexing GWS universe across %d unique traits (%d blocks)...",
                length(needed_traits), length(blocks)))

# Pass 1: Collect GWS SNP universe (P < 5e-8) across all participating traits
gws_snps <- character(0)
for (tr in needed_traits) {
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  dt <- fread(fp, select = c("SNP", "P"))
  hits <- dt[grepl("^rs", SNP) & is.finite(P) & P < 5e-8]$SNP
  gws_snps <- unique(c(gws_snps, hits))
  rm(dt); gc(FALSE)
}
message(sprintf("[MVMR Cond-F] GWS universe size: %d unique rsIDs.", length(gws_snps)))

# Pass 2: Load each trait ONCE restricted to gws_snps (~10 MB each)
trait_store <- list()
for (tr in needed_traits) {
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  dt <- fread(fp, select = c("SNP", "A1", "A2", "BETA", "SE", "P"))
  dt <- dt[SNP %chin% gws_snps & is.finite(BETA) & is.finite(SE) & SE > 0]
  setkey(dt, SNP)
  trait_store[[tr]] <- dt
}
gc(FALSE)
message("[MVMR Cond-F] Cached all traits in memory. Evaluating blocks...")

run_block_cond_f <- function(model_name, traits, track, bfile, I_mat) {
  dts <- trait_store[traits]
  gws_union <- unique(unlist(lapply(dts, function(d) d[P < 5e-8]$SNP)))
  common_snps <- Reduce(intersect, lapply(dts, function(d) d$SNP))
  cand_snps <- intersect(gws_union, common_snps)
  if (length(cand_snps) < length(traits) + 2) {
    return(data.frame(
      model = model_name, track = track, exposure = traits,
      n_joint_iv = length(cand_snps), F_cond = NA_real_,
      min_block_F_cond = NA_real_, status = "INSUFFICIENT_JOINT_IV",
      stringsAsFactors = FALSE
    ))
  }

  min_p <- rep(1.0, length(cand_snps))
  for (d in dts) {
    sub_d <- d[J(cand_snps)]
    min_p <- pmin(min_p, sub_d$P, na.rm = TRUE)
  }

  tmp <- tempfile("mvmr_clump_")
  dir.create(tmp)
  assoc_f <- file.path(tmp, "joint.tsv")
  out_p   <- file.path(tmp, "clump")
  fwrite(data.table(SNP = cand_snps, P = min_p), assoc_f, sep = "\t")

  rc <- system2("plink", args = c(
    "--bfile", bfile, "--clump", assoc_f,
    "--clump-p1", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000",
    "--clump-snp-field", "SNP", "--clump-field", "P", "--out", out_p
  ), stdout = FALSE, stderr = FALSE)

  clumped_f <- paste0(out_p, ".clumped")
  if (rc != 0 || !file.exists(clumped_f)) {
    unlink(tmp, recursive = TRUE)
    return(data.frame(
      model = model_name, track = track, exposure = traits,
      n_joint_iv = NA_integer_, F_cond = NA_real_,
      min_block_F_cond = NA_real_, status = paste0("PLINK_ERROR_RC_", rc),
      stringsAsFactors = FALSE
    ))
  }

  clumped_snps <- fread(clumped_f)$SNP
  unlink(tmp, recursive = TRUE)
  if (length(clumped_snps) < length(traits) + 2) {
    return(data.frame(
      model = model_name, track = track, exposure = traits,
      n_joint_iv = length(clumped_snps), F_cond = NA_real_,
      min_block_F_cond = NA_real_, status = "INSUFFICIENT_CLUMPED_IV",
      stringsAsFactors = FALSE
    ))
  }

  ref <- dts[[1]][J(clumped_snps)]
  k <- length(traits)
  n_iv <- nrow(ref)
  BXG   <- matrix(NA_real_, nrow = n_iv, ncol = k)
  seBXG <- matrix(NA_real_, nrow = n_iv, ncol = k)
  keep  <- rep(TRUE, n_iv)
  BXG[, 1]   <- ref$BETA
  seBXG[, 1] <- ref$SE

  for (j in 2:k) {
    cur <- dts[[j]][J(clumped_snps)]
    same <- (cur$A1 == ref$A1) & (cur$A2 == ref$A2)
    swap <- (cur$A1 == ref$A2) & (cur$A2 == ref$A1)
    keep <- keep & (same | swap)
    BXG[, j]   <- ifelse(same, cur$BETA, ifelse(swap, -cur$BETA, NA_real_))
    seBXG[, j] <- cur$SE
  }

  BXG   <- BXG[keep, , drop = FALSE]
  seBXG <- seBXG[keep, , drop = FALSE]
  snps_ok <- clumped_snps[keep]
  n_ok <- nrow(BXG)

  if (n_ok < k + 2) {
    return(data.frame(
      model = model_name, track = track, exposure = traits,
      n_joint_iv = n_ok, F_cond = NA_real_,
      min_block_F_cond = NA_real_, status = "INSUFFICIENT_HARMONIZED_IV",
      stringsAsFactors = FALSE
    ))
  }

  p_cov <- diag(k)
  if (!is.null(I_mat) && all(traits %in% rownames(I_mat))) {
    p_cov <- I_mat[traits, traits, drop = FALSE]
  }
  gencov_list <- phenocov_mvmr(p_cov, seBXG)

  r_in <- format_mvmr(BXGs = BXG, BYG = rep(0, n_ok), seBXGs = seBXG, seBYG = rep(1, n_ok), RSID = snps_ok)
  sres <- tryCatch(suppressMessages(strength_mvmr(r_input = r_in, gencov = gencov_list)), error = function(e) NULL)
  if (is.null(sres)) {
    return(data.frame(
      model = model_name, track = track, exposure = traits,
      n_joint_iv = n_ok, F_cond = NA_real_, min_block_F_cond = NA_real_,
      status = "STRENGTH_MVMR_ERR", stringsAsFactors = FALSE
    ))
  }
  f_vals <- as.numeric(sres[1, ])
  min_f  <- min(f_vals, na.rm = TRUE)

  data.frame(
    model = model_name,
    track = track,
    exposure = traits,
    n_joint_iv = n_ok,
    F_cond = round(f_vals, 3),
    min_block_F_cond = round(min_f, 3),
    status = ifelse(f_vals > 10 & min_f > 10, "PASS", ifelse(f_vals > 10, "BLOCK_HAS_WEAK_COVAR", "WEAK_COND_IV")),
    stringsAsFactors = FALSE
  )
}

res_list <- lapply(blocks, function(b) run_block_cond_f(b$model, b$traits, b$track, bfile, I_mat))
res_all  <- rbindlist(res_list)
fwrite(res_all, out_csv)
message(sprintf("[MVMR Cond-F] Completed %d rows across %d blocks.", nrow(res_all), length(blocks)))
print(res_all[1:min(40, .N)])
