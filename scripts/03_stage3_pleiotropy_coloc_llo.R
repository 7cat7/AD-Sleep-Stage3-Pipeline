#!/usr/bin/env Rscript
# Stage 3 (v3.2 — Low-Memory <2 GB RAM): Vertical Causality vs. Horizontal Pleiotropy Dissection
#   1. Restricts LAVA inputs to HapMap3-tagged GRCh37 SNPs (~1.1M SNPs/trait, 6 cols -> ~0.8 GB total RAM
#      for 11 traits in LAVA::process.input, preventing 16 GB OOM on GitHub Actions runners).
#   2. Runs LAVA local genetic correlation across 2,495 LD blocks with Stage 0.5 LDSC overlap matrix.
#   3. Runs full-density pairwise coloc::coloc.abf (PP.H4 > 0.80) inside all LAVA-FDR<0.05 (or top 40 P<0.01) blocks.
#   4. Runs Leave-Locus-Out MR (LLO-MR) excluding all LAVA/coloc-positive shared blocks.

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
  library(LAVA)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir  <- if (length(args) >= 1) args[1] else "work/clean"
ref_dir    <- if (length(args) >= 2) args[2] else "work/ref"
ldsc_i_csv <- if (length(args) >= 3) args[3] else "work/power_gate/Stage0_5_LDSC_Overlap_Intercepts_full.csv"
loci_file  <- if (length(args) >= 4) args[4] else "work/ref/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"
out_dir    <- if (length(args) >= 5) args[5] else "work/stage3_pleiotropy"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
bfile <- file.path(ref_dir, "g1000_eur")

# 10 verified traits with >1.1M HM3 rsIDs each (CSF_ptau_Jansen2022 excluded here because its
# EBI harmonised file has GRCh38 coords & rsid_frac=0, which would collapse LAVA's 11-way SNP intersection)
lava_traits <- c(
  "Accel_SleepFrag_Jones2019",
  "Chronotype_Jones2019",
  "Daytime_Nap_Dashti2021",
  "Insomnia_Watanabe2022",
  "DTI_ALPS_Mean_Huang2025",
  "PVS_WM_Duperron2023",
  "CPV_LH_BIG40",
  "AD_IGAP_Kunkle2019",
  "AD_FinnGen_R12",
  "AD_Bellenguez2022"
)

# Load HapMap3 SNP list + 1000G EUR bim restricted to HM3 (~1.1M SNPs -> <60 MB RAM!)
message("[Stage 3] Loading HapMap3-restricted 1000G EUR bim for low-RAM LAVA alignment...")
hm3_file <- file.path(ref_dir, "w_hm3.snplist")
hm3_snps <- if (file.exists(hm3_file)) fread(hm3_file, select = "SNP")$SNP else NULL

bim <- fread(paste0(bfile, ".bim"), select = c(1, 2, 4), col.names = c("CHR37", "SNP", "BP37"))
if (!is.null(hm3_snps)) {
  bim <- bim[SNP %chin% hm3_snps]
}
bim <- bim[!duplicated(SNP)]
setkey(bim, SNP)
bim_bp <- bim[!duplicated(bim[, .(CHR37, BP37)])]
setkey(bim_bp, CHR37, BP37)
message(sprintf("[Stage 3] Reference panel indexed: %d HM3-tagged GRCh37 SNPs.", nrow(bim)))

lava_ss_dir <- file.path(out_dir, "lava_sumstats")
dir.create(lava_ss_dir, recursive = TRUE, showWarnings = FALSE)

avail_traits <- character(0)
ss_paths <- character(0)
for (tr in lava_traits) {
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  if (!file.exists(fp)) next
  dt <- fread(fp, select = c("SNP", "CHR", "BP", "A1", "A2", "Z", "P", "N"))
  dt <- dt[is.finite(Z) & is.finite(N) & N > 0]
  rs_frac <- mean(grepl("^rs", head(dt$SNP, 5000)))
  if (!is.finite(rs_frac) || rs_frac < 0.50) {
    message(sprintf("[Stage 3] SKIPPING %s: rsid_frac=%.3f (<0.50; unsafe for coordinate join without liftover)", tr, rs_frac))
    rm(dt); gc(FALSE); next
  }
  dt <- dt[SNP %chin% bim$SNP]
  m <- dt[, .(SNP, A1, A2, N, Z, P)]
  if (nrow(m) < 500000) {
    message(sprintf("[Stage 3] SKIPPING %s: only %d HM3 SNPs matched (<500k)", tr, nrow(m)))
    rm(dt, m); gc(FALSE); next
  }
  out_ss <- file.path(lava_ss_dir, paste0(tr, ".lava.tsv.gz"))
  fwrite(m, out_ss, sep = "\t")
  message(sprintf("  [LAVA prep] %s: %d HM3 SNPs retained", tr, nrow(m)))
  avail_traits <- c(avail_traits, tr)
  ss_paths <- c(ss_paths, out_ss)
  rm(dt, m); gc(FALSE)
}
# Free bim before LAVA::process.input to keep RAM minimal
rm(bim, bim_bp, hm3_snps); gc(TRUE)
message(sprintf("[Stage 3] Prepared %d minimal HM3-tagged LAVA files.", length(avail_traits)))

case_map <- list(
  AD_IGAP_Kunkle2019    = c(cases = 21982, controls = 41944),
  AD_FinnGen_R12        = c(cases = 15880, controls = 437853),
  AD_Bellenguez2022     = c(cases = 85934, controls = 401577),
  Insomnia_Watanabe2022 = c(cases = 109548, controls = 277440),
  PVS_WM_Duperron2023   = c(cases = 10024, controls = 30071)
)

info_df <- data.frame(
  phenotype = avail_traits,
  cases     = sapply(avail_traits, function(x) if (x %in% names(case_map)) case_map[[x]][["cases"]] else NA_real_),
  controls  = sapply(avail_traits, function(x) if (x %in% names(case_map)) case_map[[x]][["controls"]] else NA_real_),
  filename  = ss_paths,
  stringsAsFactors = FALSE
)
info_file <- file.path(out_dir, "lava_input_info.txt")
write.table(info_df, info_file, row.names = FALSE, quote = FALSE, sep = "\t")

overlap_file <- NULL
if (file.exists(ldsc_i_csv)) {
  raw_I <- as.matrix(read.csv(ldsc_i_csv, row.names = 1, check.names = FALSE))
  k_av <- length(avail_traits)
  sub_I <- diag(k_av)
  rownames(sub_I) <- avail_traits; colnames(sub_I) <- avail_traits
  present <- intersect(avail_traits, rownames(raw_I))
  if (length(present) >= 2) {
    tmp_I <- raw_I[present, present, drop = FALSE]
    d_I <- sqrt(pmax(diag(tmp_I), 1e-6))
    tmp_I <- tmp_I / outer(d_I, d_I)
    diag(tmp_I) <- 1.0
    tmp_I[tmp_I > 1] <- 1.0; tmp_I[tmp_I < -1] <- -1.0
    sub_I[present, present] <- tmp_I
    overlap_file <- file.path(out_dir, "lava_overlap_matrix.txt")
    write.table(round(sub_I, 5), overlap_file, quote = FALSE, sep = "\t")
  }
}

message("[Stage 3A] Running LAVA across 2,495 LD blocks...")
loci <- read.loci(loci_file)
input <- process.input(
  input.info.file = info_file,
  sample.overlap.file = overlap_file,
  ref.prefix = bfile,
  phenos = avail_traits
)
n_common <- nrow(input$sum.stats[[1]])
message(sprintf("[Stage 3A] LAVA::process.input aligned %d common SNPs across %d traits.", n_common, length(avail_traits)))
if (n_common < 500000) stop(sprintf("FATAL: Only %d common SNPs in LAVA intersection (expected >= 500,000)!", n_common))

n_loci <- nrow(loci)
univ_p_thresh <- 0.05 / n_loci

# Parallelize across CPU cores safely (disable nested OpenMP/BLAS/DT threads before fork)
data.table::setDTthreads(1L)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
n_cores <- max(1L, min(4L, parallel::detectCores(logical = TRUE)))
message(sprintf("[Stage 3A] Scanning %d loci across %d forked worker(s)...", n_loci, n_cores))

run_one_locus <- function(i) {
  locus <- tryCatch(
    suppressMessages(suppressWarnings(process.locus(loci[i, ], input))),
    error = function(e) NULL
  )
  if (is.null(locus)) return(NULL)
  loc_info <- data.frame(
    locus = locus$id, chr = locus$chr, start = locus$start, stop = locus$stop,
    n.snps = locus$n.snps, n.pcs = locus$K
  )
  ub <- tryCatch(
    suppressMessages(suppressWarnings(run.univ.bivar(locus, univ.thresh = univ_p_thresh))),
    error = function(e) NULL
  )
  if (is.null(ub)) return(NULL)
  list(
    univ  = if (!is.null(ub$univ)  && nrow(ub$univ)  > 0) cbind(loc_info, ub$univ)  else NULL,
    bivar = if (!is.null(ub$bivar) && nrow(ub$bivar) > 0) cbind(loc_info, ub$bivar) else NULL
  )
}

univ_list <- list(); bivar_list <- list()
u_idx <- 1L; b_idx <- 1L
chunk_size <- 250L
for (s in seq(1L, n_loci, by = chunk_size)) {
  e <- min(n_loci, s + chunk_size - 1L)
  idx_chunk <- seq.int(s, e)
  res_chunk <- if (n_cores > 1L) {
    parallel::mclapply(idx_chunk, run_one_locus, mc.cores = n_cores, mc.preschedule = TRUE)
  } else {
    lapply(idx_chunk, run_one_locus)
  }
  for (item in res_chunk) {
    if (is.null(item) || inherits(item, "try-error")) next
    if (!is.null(item$univ))  { univ_list[[u_idx]]  <- item$univ;  u_idx <- u_idx + 1L }
    if (!is.null(item$bivar)) { bivar_list[[b_idx]] <- item$bivar; b_idx <- b_idx + 1L }
  }
  message(sprintf("  LAVA progress: %d / %d blocks (univ=%d, bivar=%d)", e, n_loci, u_idx - 1L, b_idx - 1L))
}

# Free LAVA input object immediately before Stage 3B/3C
rm(input); gc(TRUE)

univ_df  <- if (length(univ_list) > 0) rbindlist(univ_list, fill = TRUE) else data.table()
bivar_df <- if (length(bivar_list) > 0) rbindlist(bivar_list, fill = TRUE) else data.table()
if (nrow(bivar_df) > 0) {
  bivar_df[, fdr := p.adjust(p, method = "BH")]
  bivar_df <- bivar_df[order(p)]
}
fwrite(univ_df,  file.path(out_dir, "Stage3_LAVA_Univariate.csv"))
fwrite(bivar_df, file.path(out_dir, "Stage3_LAVA_Bivariate.csv"))
message(sprintf("[Stage 3A] LAVA complete: %d univariate rows, %d bivariate tests (%d BH-FDR < 0.05).",
                nrow(univ_df), nrow(bivar_df), if (nrow(bivar_df) > 0) sum(bivar_df$fdr < 0.05, na.rm = TRUE) else 0L))

message("[Stage 3B] Running full-density pairwise coloc.abf on LAVA FDR < 0.05 (or top 40 P < 0.01) pairs...")
coloc_targets <- if (nrow(bivar_df) > 0) {
  sig <- bivar_df[fdr < 0.05]
  if (nrow(sig) > 0) sig[1:min(80, .N)] else bivar_df[p < 0.01][1:min(40, .N)]
} else data.table()

# Build compact coordinate map ONLY for SNPs inside target blocks + GWS SNPs (for LLO-MR)
bim_full <- fread(paste0(bfile, ".bim"), select = c(1, 2, 4), col.names = c("CHR37", "SNP", "BP37"))
bim_full <- bim_full[!duplicated(SNP)]
setkey(bim_full, CHR37, BP37)

target_snps <- character(0)
if (nrow(coloc_targets) > 0) {
  u_blk <- unique(coloc_targets[, .(chr, start, stop)])
  for (k in seq_len(nrow(u_blk))) {
    target_snps <- c(target_snps, bim_full[CHR37 == u_blk$chr[k] & BP37 >= u_blk$start[k] & BP37 <= u_blk$stop[k]]$SNP)
  }
}
target_snps <- unique(target_snps)

# Also collect GWS SNPs across avail_traits for LLO-MR
gws_snps <- character(0)
for (tr in avail_traits) {
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  if (!file.exists(fp)) next
  dt <- fread(fp, select = c("SNP", "P"))
  gws_snps <- unique(c(gws_snps, dt[grepl("^rs", SNP) & is.finite(P) & P < 5e-8]$SNP))
  rm(dt); gc(FALSE)
}
keep_snps <- unique(c(target_snps, gws_snps))
bim_sub <- bim_full[SNP %chin% keep_snps]
setkey(bim_sub, SNP)
bim_sub_bp <- bim_sub[!duplicated(bim_sub[, .(CHR37, BP37)])]
setkey(bim_sub_bp, CHR37, BP37)
rm(bim_full); gc(TRUE)

# Load ONLY keep_snps for each trait (~5-15 MB/trait -> <200 MB total!)
ss_store <- list()
for (tr in avail_traits) {
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  if (!file.exists(fp)) next
  dt <- fread(fp, select = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P", "N", "EAF"))
  dt <- dt[is.finite(BETA) & is.finite(SE) & SE > 0]
  rs_frac <- mean(grepl("^rs", head(dt$SNP, 5000)))
  if (is.finite(rs_frac) && rs_frac >= 0.50) {
    dt <- dt[SNP %chin% keep_snps]
    m <- merge(dt[, !c("CHR", "BP")], bim_sub[, .(SNP, CHR = CHR37, BP = BP37)], by = "SNP")
  } else {
    m <- merge(dt[, !c("SNP")], bim_sub_bp[, .(CHR = CHR37, BP = BP37, SNP)], by = c("CHR", "BP"))
    m <- m[!duplicated(SNP)]
  }
  setkey(m, CHR, BP)
  ss_store[[tr]] <- m
  rm(dt); gc(FALSE)
}

coloc_rows <- list(); c_idx <- 1L
if (nrow(coloc_targets) > 0) {
  for (r in seq_len(nrow(coloc_targets))) {
    row_i <- coloc_targets[r]
    t1 <- as.character(row_i$phen1); t2 <- as.character(row_i$phen2)
    ch <- as.integer(row_i$chr); st <- as.integer(row_i$start); en <- as.integer(row_i$stop)
    if (!(t1 %in% names(ss_store)) || !(t2 %in% names(ss_store))) next
    d1 <- ss_store[[t1]][CHR == ch & BP >= st & BP <= en]
    d2 <- ss_store[[t2]][CHR == ch & BP >= st & BP <= en]
    m <- merge(d1, d2, by = "SNP", suffixes = c("_1", "_2"))
    if (nrow(m) < 20) next
    same <- (m$A1_1 == m$A1_2) & (m$A2_1 == m$A2_2)
    swap <- (m$A1_1 == m$A2_2) & (m$A2_1 == m$A1_2)
    m <- m[same | swap]
    if (nrow(m) < 20) next
    m[, BETA_2h := ifelse(A1_1 == A1_2, BETA_2, -BETA_2)]
    maf1 <- ifelse(is.finite(m$EAF_1) & m$EAF_1 > 0 & m$EAF_1 < 1, pmin(m$EAF_1, 1 - m$EAF_1), 0.2)
    maf2 <- ifelse(is.finite(m$EAF_2) & m$EAF_2 > 0 & m$EAF_2 < 1, pmin(m$EAF_2, 1 - m$EAF_2), 0.2)

    ds1 <- list(beta = m$BETA_1, varbeta = m$SE_1^2, snp = m$SNP, MAF = maf1, N = median(m$N_1, na.rm = TRUE),
                type = if (t1 %in% names(case_map)) "cc" else "quant")
    if (ds1$type == "cc") ds1$s <- case_map[[t1]][["cases"]] / (case_map[[t1]][["cases"]] + case_map[[t1]][["controls"]])
    ds2 <- list(beta = m$BETA_2h, varbeta = m$SE_2^2, snp = m$SNP, MAF = maf2, N = median(m$N_2, na.rm = TRUE),
                type = if (t2 %in% names(case_map)) "cc" else "quant")
    if (ds2$type == "cc") ds2$s <- case_map[[t2]][["cases"]] / (case_map[[t2]][["cases"]] + case_map[[t2]][["controls"]])

    res <- tryCatch(suppressWarnings(coloc.abf(ds1, ds2)), error = function(e) NULL)
    if (is.null(res)) next
    sm <- res$summary
    coloc_rows[[c_idx]] <- data.table(
      locus = row_i$locus, chr = ch, start = st, stop = en,
      phen1 = t1, phen2 = t2, lava_rho = round(row_i$rho, 4), lava_p = row_i$p, lava_fdr = row_i$fdr,
      nsnps = as.integer(sm["nsnps"]),
      PP.H0 = round(sm["PP.H0.abf"], 4), PP.H1 = round(sm["PP.H1.abf"], 4),
      PP.H2 = round(sm["PP.H2.abf"], 4), PP.H3 = round(sm["PP.H3.abf"], 4),
      PP.H4 = round(sm["PP.H4.abf"], 4),
      coloc_verdict = ifelse(sm["PP.H4.abf"] >= 0.80, "COLOCALIZED_H4",
                      ifelse(sm["PP.H3.abf"] >= 0.80, "DISTINCT_VARIANTS_H3", "INCONCLUSIVE"))
    )
    c_idx <- c_idx + 1L
  }
}

coloc_df <- if (length(coloc_rows) > 0) rbindlist(coloc_rows)[order(-PP.H4)] else data.table()
fwrite(coloc_df, file.path(out_dir, "Stage3_Pairwise_Coloc_Results.csv"))
message(sprintf("[Stage 3B] Saved %d coloc results (%d with PP.H4 >= 0.80).",
                nrow(coloc_df), if (nrow(coloc_df) > 0) sum(coloc_df$PP.H4 >= 0.80) else 0L))

message("[Stage 3C] Running Leave-Locus-Out MR (LLO-MR)...")
shared_blocks <- unique(rbind(
  if (nrow(bivar_df) > 0) bivar_df[fdr < 0.05, .(chr, start, stop)] else data.table(chr=integer(), start=integer(), stop=integer()),
  if (nrow(coloc_df) > 0) coloc_df[PP.H4 >= 0.50, .(chr, start, stop)] else data.table(chr=integer(), start=integer(), stop=integer())
))

run_llo_pair <- function(exp_t, out_t) {
  if (!(exp_t %in% names(ss_store)) || !(out_t %in% names(ss_store))) return(NULL)
  e <- ss_store[[exp_t]]; o <- ss_store[[out_t]]
  sub <- e[P < 5e-8, .(SNP, P)]
  if (nrow(sub) < 3) return(NULL)
  tmp <- tempfile("llo_"); dir.create(tmp)
  fwrite(sub, file.path(tmp, "a.tsv"), sep = "\t")
  rc <- system2("plink", args = c("--bfile", bfile, "--clump", file.path(tmp, "a.tsv"),
    "--clump-p1", "5e-8", "--clump-r2", "0.001", "--clump-kb", "10000",
    "--clump-snp-field", "SNP", "--clump-field", "P", "--out", file.path(tmp, "o")),
    stdout = FALSE, stderr = FALSE)
  cf <- file.path(tmp, "o.clumped")
  if (rc != 0 || !file.exists(cf)) { unlink(tmp, recursive = TRUE); return(NULL) }
  ivs <- fread(cf)$SNP; unlink(tmp, recursive = TRUE)

  m <- merge(e[SNP %chin% ivs], o[SNP %chin% ivs], by = "SNP", suffixes = c("_e", "_o"))
  same <- (m$A1_e == m$A1_o) & (m$A2_e == m$A2_o); swap <- (m$A1_e == m$A2_o) & (m$A2_e == m$A1_o)
  m <- m[same | swap]
  if (nrow(m) < 3) return(NULL)
  m[, BETA_oh := ifelse(A1_e == A1_o, BETA_o, -BETA_o)]

  ivw_calc <- function(df) {
    if (nrow(df) < 2) return(c(b = NA_real_, se = NA_real_, p = NA_real_))
    w <- 1 / (df$SE_o^2)
    b <- sum(w * df$BETA_e * df$BETA_oh) / sum(w * df$BETA_e^2)
    q <- sum(w * (df$BETA_oh - b * df$BETA_e)^2)
    se <- sqrt(max(1.0, q / (nrow(df) - 1)) / sum(w * df$BETA_e^2))
    c(b = b, se = se, p = 2 * pnorm(-abs(b / se)))
  }

  orig <- ivw_calc(m)
  in_shared <- rep(FALSE, nrow(m))
  if (nrow(shared_blocks) > 0) {
    for (k in seq_len(nrow(shared_blocks))) {
      in_shared <- in_shared | (m$CHR_e == shared_blocks$chr[k] & m$BP_e >= shared_blocks$start[k] & m$BP_e <= shared_blocks$stop[k])
    }
  }
  llo <- ivw_calc(m[!in_shared])
  data.table(
    exposure = exp_t, outcome = out_t,
    n_iv_orig = nrow(m), n_iv_removed = sum(in_shared), n_iv_llo = sum(!in_shared),
    orig_beta = round(orig["b"], 4), orig_p = signif(orig["p"], 3),
    llo_beta = round(llo["b"], 4), llo_p = signif(llo["p"], 3),
    pleiotropy_verdict = ifelse(
      sum(in_shared) == 0, "NO_SHARED_BLOCK_OVERLAP",
      ifelse(is.finite(orig["p"]) & orig["p"] < 0.05 & is.finite(llo["p"]) & llo["p"] < 0.05,
             "POLYGENIC_VERTICAL_PERSISTS",
             ifelse(is.finite(orig["p"]) & orig["p"] < 0.05 & (!is.finite(llo["p"]) | llo["p"] >= 0.05),
                    "COLLAPSED_LOCAL_PLEIOTROPY", "NULL_BOTH"))
    )
  )
}

llo_pairs <- list(
  c("Chronotype_Jones2019", "AD_IGAP_Kunkle2019"),
  c("Chronotype_Jones2019", "AD_FinnGen_R12"),
  c("Chronotype_Jones2019", "AD_Bellenguez2022"),
  c("Daytime_Nap_Dashti2021", "AD_IGAP_Kunkle2019"),
  c("Daytime_Nap_Dashti2021", "AD_FinnGen_R12"),
  c("Daytime_Nap_Dashti2021", "AD_Bellenguez2022"),
  c("Insomnia_Watanabe2022", "AD_IGAP_Kunkle2019"),
  c("Insomnia_Watanabe2022", "AD_FinnGen_R12"),
  c("Insomnia_Watanabe2022", "AD_Bellenguez2022"),
  c("DTI_ALPS_Mean_Huang2025", "AD_IGAP_Kunkle2019"),
  c("DTI_ALPS_Mean_Huang2025", "AD_FinnGen_R12"),
  c("CPV_LH_BIG40", "AD_IGAP_Kunkle2019"),
  c("CPV_LH_BIG40", "AD_FinnGen_R12"),
  c("PVS_WM_Duperron2023", "AD_IGAP_Kunkle2019")
)

llo_res <- rbindlist(lapply(llo_pairs, function(p) run_llo_pair(p[1], p[2])), fill = TRUE)
fwrite(llo_res, file.path(out_dir, "Stage3_LeaveLocusOut_MR.csv"))
print(llo_res)
