#!/usr/bin/env Rscript
# Stage 5 (v3.2 — RQ3 Translation): Targeted Brain Cell-Type sn-eQTL Colocalization (Bryois et al. 2022, Nat Neurosci)
# Downloads ONLY the chromosome-level Bryois 2022 sn-eQTL files (Zenodo 5543735) for chromosomes containing
# Stage 3 LAVA/coloc-validated shared loci (or top AD/Sleep/Glymphatic loci), and runs coloc.abf + SMR Wald test
# across all 8 brain cell types:
#   Astrocytes, Endothelial.cells, Excitatory.neurons, Inhibitory.neurons,
#   Microglia, Oligodendrocytes, OPCs...COPs, Pericytes.

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

args <- commandArgs(trailingOnly = TRUE)
clean_dir  <- if (length(args) >= 1) args[1] else "work/clean"
bim_file   <- if (length(args) >= 2) args[2] else "work/ref/g1000_eur.bim"
s3_coloc   <- if (length(args) >= 3) args[3] else "work/stage3_pleiotropy/Stage3_Pairwise_Coloc_Results.csv"
s3_lava    <- if (length(args) >= 4) args[4] else "work/stage3_pleiotropy/Stage3_LAVA_Bivariate.csv"
out_dir    <- if (length(args) >= 5) args[5] else "work/stage5_eqtl"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
eqtl_dir <- file.path(out_dir, "bryois_cache")
dir.create(eqtl_dir, recursive = TRUE, showWarnings = FALSE)

cell_types <- c(
  "Astrocytes", "Endothelial.cells", "Excitatory.neurons", "Inhibitory.neurons",
  "Microglia", "Oligodendrocytes", "OPCs...COPs", "Pericytes"
)

# 1. Select candidate loci from Stage 3 (coloc PP.H4 >= 0.50 or LAVA FDR < 0.05; top 25 loci)
loci_dt <- data.table()
if (file.exists(s3_coloc)) {
  c3 <- fread(s3_coloc)
  if (nrow(c3) > 0) {
    sig_c <- c3[PP.H4 >= 0.50 | lava_fdr < 0.05][order(-PP.H4)][1:min(20, .N)]
    if (nrow(sig_c) > 0) {
      loci_dt <- rbind(loci_dt, sig_c[, .(chr, start, stop, trait = phen1, partner = phen2, source = "Stage3_Coloc_LAVA")])
      loci_dt <- rbind(loci_dt, sig_c[, .(chr, start, stop, trait = phen2, partner = phen1, source = "Stage3_Coloc_LAVA")])
    }
  }
}
if (nrow(loci_dt) == 0 && file.exists(s3_lava)) {
  l3 <- fread(s3_lava)
  if (nrow(l3) > 0) {
    top_l <- l3[order(p)][1:min(15, .N)]
    loci_dt <- rbind(
      top_l[, .(chr, start, stop, trait = phen1, partner = phen2, source = "Stage3_LAVA_Top")],
      top_l[, .(chr, start, stop, trait = phen2, partner = phen1, source = "Stage3_LAVA_Top")]
    )
  }
}
loci_dt <- unique(loci_dt, by = c("chr", "start", "stop", "trait"))
if (nrow(loci_dt) == 0) {
  message("[Stage 5] No Stage 3 loci found; exiting cleanly.")
  fwrite(data.table(), file.path(out_dir, "Stage5_Bryois_Brain_sneQTL_Coloc.csv"))
  quit(save = "no", status = 0)
}
message(sprintf("[Stage 5] Evaluating %d unique (locus, trait) targets across %d chromosomes.",
                nrow(loci_dt), length(unique(loci_dt$chr))))

# Load BIM for GRCh37 coordinates
bim <- fread(bim_file, col.names = c("CHR37", "SNP", "CM", "BP37", "A1_B", "A2_B"))
setkey(bim, SNP)

gwas_cache <- new.env(parent = emptyenv())
load_gwas <- function(tr) {
  if (exists(tr, envir = gwas_cache)) return(get(tr, envir = gwas_cache))
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  if (!file.exists(fp)) return(NULL)
  dt <- fread(fp, select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF"))
  dt <- dt[grepl("^rs", SNP) & is.finite(BETA) & is.finite(SE) & SE > 0]
  m <- merge(dt, bim[, .(SNP, CHR = CHR37, BP = BP37)], by = "SNP")
  setkey(m, CHR, BP)
  assign(tr, m, envir = gwas_cache)
  m
}

case_traits <- c("AD_IGAP_Kunkle2019", "AD_FinnGen_R12", "AD_Bellenguez2022", "Insomnia_Watanabe2022", "PVS_WM_Duperron2023")
res_list <- list(); r_idx <- 1L

for (ch in sort(unique(loci_dt$chr))) {
  sub_loci <- loci_dt[chr == ch]
  for (ct in cell_types) {
    fname <- sprintf("%s.%d.gz", ct, ch)
    fpath <- file.path(eqtl_dir, fname)
    url   <- sprintf("https://zenodo.org/api/records/5543735/files/%s/content", fname)
    if (!file.exists(fpath)) {
      rc <- system2("curl", args = c("-fsSL", "--retry", "5", "--retry-delay", "5", "-o", fpath, url))
      if (rc != 0 || !file.exists(fpath) || file.info(fpath)$size < 1000) next
    }
    # Bryois 2022 columns (headerless 5-col: gene_id, snp_id, dist_tss, pval, beta)
    eq <- tryCatch(fread(fpath, header = FALSE, col.names = c("GENE", "SNP", "DIST_TSS", "EQTL_P", "EQTL_BETA")),
                   error = function(e) NULL)
    if (is.null(eq) || nrow(eq) == 0) next
    eq <- eq[grepl("^rs", SNP) & is.finite(EQTL_P) & EQTL_P > 0 & EQTL_P < 1 & is.finite(EQTL_BETA)]
    # Compute SE from beta and P (N ~ 192 individuals in Bryois 2022)
    eq[, EQTL_Z := qnorm(EQTL_P / 2, lower.tail = FALSE) * sign(EQTL_BETA)]
    eq[, EQTL_SE := abs(EQTL_BETA / ifelse(abs(EQTL_Z) > 1e-6, EQTL_Z, NA_real_))]
    eq <- eq[is.finite(EQTL_SE) & EQTL_SE > 0]
    setkey(eq, SNP)

    for (li in seq_len(nrow(sub_loci))) {
      tr <- sub_loci$trait[li]; st <- sub_loci$start[li]; en <- sub_loci$stop[li]
      gdt <- load_gwas(tr)
      if (is.null(gdt)) next
      gw <- gdt[CHR == ch & BP >= st & BP <= en]
      if (nrow(gw) < 20) next
      ov <- merge(gw, eq, by = "SNP")
      if (nrow(ov) < 20) next

      # Test genes with at least one eQTL P < 1e-3 in the locus
      cand_genes <- unique(ov[EQTL_P < 1e-3]$GENE)
      for (g in cand_genes) {
        sub_g <- ov[GENE == g]
        if (nrow(sub_g) < 15) next
        maf <- ifelse(is.finite(sub_g$EAF) & sub_g$EAF > 0 & sub_g$EAF < 1, pmin(sub_g$EAF, 1 - sub_g$EAF), 0.2)
        ds_gw <- list(beta = sub_g$BETA, varbeta = sub_g$SE^2, snp = sub_g$SNP, MAF = maf,
                      N = median(sub_g$N, na.rm = TRUE), type = if (tr %in% case_traits) "cc" else "quant")
        if (ds_gw$type == "cc") ds_gw$s <- 0.25
        ds_eq <- list(beta = sub_g$EQTL_BETA, varbeta = sub_g$EQTL_SE^2, snp = sub_g$SNP, MAF = maf,
                      N = 192, type = "quant")

        cres <- tryCatch(suppressWarnings(coloc.abf(ds_gw, ds_eq)), error = function(e) NULL)
        if (is.null(cres)) next
        sm <- cres$summary
        if (sm["PP.H4.abf"] >= 0.50 || min(sub_g$EQTL_P) < 1e-5) {
          top_i <- which.min(sub_g$EQTL_P)
          smr_b <- sub_g$BETA[top_i] / sub_g$EQTL_BETA[top_i]
          smr_z2 <- 1 / ((sub_g$SE[top_i] / sub_g$BETA[top_i])^2 + (sub_g$EQTL_SE[top_i] / sub_g$EQTL_BETA[top_i])^2)
          smr_p <- pchisq(smr_z2, df = 1, lower.tail = FALSE)
          res_list[[r_idx]] <- data.table(
            chr = ch, start = st, stop = en, trait = tr, partner = sub_loci$partner[li],
            cell_type = ct, gene = g, nsnps = as.integer(sm["nsnps"]),
            top_eqtl_snp = sub_g$SNP[top_i], top_eqtl_p = signif(sub_g$EQTL_P[top_i], 3),
            PP.H3 = round(sm["PP.H3.abf"], 4), PP.H4 = round(sm["PP.H4.abf"], 4),
            smr_beta = round(smr_b, 4), smr_p = signif(smr_p, 3),
            verdict = ifelse(sm["PP.H4.abf"] >= 0.80, "COLOC_H4_STRONG",
                      ifelse(sm["PP.H4.abf"] >= 0.50, "COLOC_H4_SUGGESTIVE", "LOW_H4"))
          )
          r_idx <- r_idx + 1L
        }
      }
    }
    unlink(fpath) # free disk immediately after each cell-type chr file
  }
}

out_dt <- if (length(res_list) > 0) rbindlist(res_list)[order(-PP.H4, smr_p)] else data.table()
fwrite(out_dt, file.path(out_dir, "Stage5_Bryois_Brain_sneQTL_Coloc.csv"))
message(sprintf("[Stage 5] Done. Saved %d brain sn-eQTL coloc results (%d strong PP.H4 >= 0.80).",
                nrow(out_dt), if (nrow(out_dt) > 0) sum(out_dt$PP.H4 >= 0.80) else 0L))
if (nrow(out_dt) > 0) print(out_dt[1:min(30, .N)])
