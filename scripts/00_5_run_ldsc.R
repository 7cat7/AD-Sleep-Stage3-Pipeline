#!/usr/bin/env Rscript
# Stage 0.5B (v3.2): Dual-Track (full & noAPOE) Liability-Scale GenomicSEM::ldsc
# Computes univariate h2_SNP, Z_h2, LDSC intercepts, bivariate sample-overlap intercept matrix I,
# and genetic correlation matrix rg across all rsID-valid harmonized traits.

suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir <- if (length(args) >= 1) args[1] else "work/clean"
ref_dir   <- if (length(args) >= 2) args[2] else "work/ref"
out_dir   <- if (length(args) >= 3) args[3] else "work/power_gate"
munge_root <- if (length(args) >= 4) args[4] else "work/munged"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(munge_root, recursive = TRUE, showWarnings = FALSE)

gate_csv <- file.path(out_dir, "Stage0_5_GoNoGo_Summary.csv")
gate_df  <- fread(gate_csv)
valid_traits <- sort(unique(gate_df[rsid_frac >= 0.50]$trait))
if (length(valid_traits) < 2) stop("Need at least 2 traits with rsIDs >= 50% for LDSC.")
message(sprintf("[LDSC] Running on %d valid traits: %s", length(valid_traits), paste(valid_traits, collapse = ", ")))

# Binary trait sample & population prevalences for liability-scale h2 (continuous = NA)
prev_map <- list(
  AD_Bellenguez2022    = c(sample = 0.176, pop = 0.05),
  AD_IGAP_Kunkle2019   = c(sample = 0.344, pop = 0.05),
  AD_FinnGen_R12       = c(sample = 0.035, pop = 0.05),
  MDD_PGC2025_EUR      = c(sample = 0.280, pop = 0.15),
  MDD_PGC2025_noUKB    = c(sample = 0.250, pop = 0.15),
  Insomnia_Watanabe2022= c(sample = 0.283, pop = 0.15),
  OSA_FinnGen_R12      = c(sample = 0.105, pop = 0.05),
  PVS_BG_Duperron2023  = c(sample = 0.230, pop = 0.23),
  PVS_WM_Duperron2023  = c(sample = 0.250, pop = 0.25),
  PVS_HIP_Duperron2023 = c(sample = 0.250, pop = 0.25)
)

hm3_path <- normalizePath(file.path(ref_dir, "w_hm3.snplist"), mustWork = TRUE)
ld_path  <- paste0(normalizePath(file.path(ref_dir, "eur_w_ld_chr"), mustWork = TRUE), "/")
out_abs  <- normalizePath(out_dir, mustWork = TRUE)
clean_abs <- normalizePath(clean_dir, mustWork = TRUE)

all_h2 <- list()
orig_wd <- getwd()

for (track in c("full", "noAPOE")) {
  files <- file.path(clean_abs, paste0(valid_traits, "_clean_", track, ".tsv.gz"))
  keep  <- file.exists(files)
  files <- files[keep]
  tr    <- valid_traits[keep]
  if (length(tr) < 2) next

  message(sprintf("\n[LDSC] === Track: %s (%d traits) ===", track, length(tr)))
  munge_dir <- file.path(normalizePath(munge_root, mustWork = TRUE), track)
  dir.create(munge_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(munge_dir)

  munge(
    files = files,
    hm3 = hm3_path,
    trait.names = tr,
    info.filter = 0.8,
    maf.filter = 0.01
  )

  sumstats_files <- paste0(tr, ".sumstats.gz")
  ok_m <- file.exists(sumstats_files)
  tr <- tr[ok_m]
  sumstats_files <- sumstats_files[ok_m]

  s_prev <- sapply(tr, function(x) if (x %in% names(prev_map)) prev_map[[x]][["sample"]] else NA_real_)
  p_prev <- sapply(tr, function(x) if (x %in% names(prev_map)) prev_map[[x]][["pop"]]    else NA_real_)
  h2_scale <- ifelse(is.na(s_prev), "observed", "liability")

  ldsc_out <- ldsc(
    traits = sumstats_files,
    sample.prev = unname(s_prev),
    population.prev = unname(p_prev),
    ld = ld_path,
    wld = ld_path,
    trait.names = tr
  )

  saveRDS(ldsc_out, file.path(out_abs, paste0("Stage0_5_GenomicSEM_LDSC_", track, ".rds")))

  I_mat <- ldsc_out$I
  rownames(I_mat) <- tr; colnames(I_mat) <- tr
  write.csv(round(I_mat, 4), file.path(out_abs, paste0("Stage0_5_LDSC_Overlap_Intercepts_", track, ".csv")))

  S_mat <- ldsc_out$S
  rownames(S_mat) <- tr; colnames(S_mat) <- tr
  rg_mat <- cov2cor(S_mat)
  write.csv(round(rg_mat, 4), file.path(out_abs, paste0("Stage0_5_LDSC_Genetic_Correlations_", track, ".csv")))

  # Exact SE extraction from lower-triangular V matrix
  k <- nrow(S_mat)
  se_mat <- matrix(0, k, k)
  se_mat[lower.tri(se_mat, diag = TRUE)] <- sqrt(diag(ldsc_out$V))
  h2_est <- diag(S_mat)
  h2_se  <- diag(se_mat)
  h2_z   <- h2_est / h2_se

  all_h2[[track]] <- data.frame(
    trait = tr,
    track = track,
    h2_scale = h2_scale,
    h2_obs = ifelse(h2_scale == "observed", round(h2_est, 4), NA_real_),
    h2_liab = ifelse(h2_scale == "liability", round(h2_est, 4), NA_real_),
    h2_est = round(h2_est, 4),
    h2_se = round(h2_se, 4),
    h2_z = round(h2_z, 2),
    ldsc_intercept = round(diag(I_mat), 4),
    stringsAsFactors = FALSE
  )
}

setwd(orig_wd)
h2_combined <- rbindlist(all_h2)
fwrite(h2_combined, file.path(out_abs, "Stage0_5_LDSC_Univariate_h2.csv"))
print(h2_combined)
