#!/usr/bin/env Rscript
# Stage 5 (v3.2 — RQ3 Translation): Targeted Brain Cell-Type sn-eQTL Colocalization (Bryois et al. 2022, Nat Neurosci)
# Low-RAM (< 1 GB) architecture: pre-filters 1000G EUR BIM, Bryois snp_pos, GWAS sumstats, and
# per-chr Bryois sn-eQTL files strictly to SNPs falling inside Stage 3 target loci.
# Evaluates:
#   - ALL Stage 3 cross-domain (AD-SLEEP, AD-GLYM, GLYM-SLEEP) LAVA/coloc loci
#   - ALL Stage 3 GLYM-GLYM strong coloc (PP.H4 >= 0.80) loci (DTI_ALPS <-> CPV_LH)
#   - Top 12 AD-AD coloc positive-control loci
# across all 8 brain cell types with strict allele-harmonized SMR Wald tests + BH-FDR.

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

sleep_set <- c("Accel_SleepFrag_Jones2019", "Chronotype_Jones2019", "Daytime_Nap_Dashti2021", "Insomnia_Watanabe2022")
glym_set  <- c("DTI_ALPS_Mean_Huang2025", "PVS_WM_Duperron2023", "CPV_LH_BIG40")
ad_set    <- c("AD_IGAP_Kunkle2019", "AD_FinnGen_R12", "AD_Bellenguez2022")
get_dom <- function(x) ifelse(x %in% sleep_set, "SLEEP", ifelse(x %in% glym_set, "GLYM", "AD"))

# 1. Build comprehensive target locus list from Stage 3 (cross-domain + GLYM-GLYM H4 + AD-AD controls)
loci_dt <- data.table()
if (file.exists(s3_coloc)) {
  c3 <- fread(s3_coloc)
  if (nrow(c3) > 0) {
    c3[, d1 := get_dom(phen1)]
    c3[, d2 := get_dom(phen2)]
    c3[, pair_cat := paste(pmin(d1, d2), pmax(d1, d2), sep = "-")]

    # A) All cross-domain coloc/LAVA pairs
    cross_c <- c3[d1 != d2]
    # B) All GLYM-GLYM strong coloc (PP.H4 >= 0.80)
    glym_c  <- c3[pair_cat == "GLYM-GLYM" & PP.H4 >= 0.80]
    # C) Top 12 AD-AD strong coloc positive controls
    ad_c    <- c3[pair_cat == "AD-AD" & PP.H4 >= 0.80][order(-PP.H4, lava_p)][1:min(12, .N)]
    sel_c   <- unique(rbindlist(list(cross_c, glym_c, ad_c), fill = TRUE))
    if (nrow(sel_c) > 0) {
      loci_dt <- rbind(
        loci_dt,
        sel_c[, .(chr, start, stop, trait = phen1, partner = phen2, source = paste0("S3_", pair_cat))],
        sel_c[, .(chr, start, stop, trait = phen2, partner = phen1, source = paste0("S3_", pair_cat))]
      )
    }
  }
}
if (file.exists(s3_lava)) {
  l3 <- fread(s3_lava)
  if (nrow(l3) > 0 && "fdr" %in% names(l3)) {
    l3[, d1 := get_dom(phen1)]
    l3[, d2 := get_dom(phen2)]
    # Add any remaining cross-domain LAVA FDR < 0.05 loci not in top-80 coloc
    cross_l <- l3[d1 != d2 & fdr < 0.05][order(p)][1:min(20, .N)]
    if (nrow(cross_l) > 0) {
      loci_dt <- rbind(
        loci_dt,
        cross_l[, .(chr, start, stop, trait = phen1, partner = phen2, source = "S3_LAVA_CROSS")],
        cross_l[, .(chr, start, stop, trait = phen2, partner = phen1, source = "S3_LAVA_CROSS")]
      )
    }
  }
}
if (nrow(loci_dt) > 0) {
  loci_dt <- unique(loci_dt, by = c("chr", "start", "stop", "trait"))
}
if (nrow(loci_dt) == 0) {
  message("[Stage 5] No Stage 3 loci found; exiting cleanly.")
  fwrite(data.table(), file.path(out_dir, "Stage5_Bryois_Brain_sneQTL_Coloc.csv"))
  quit(save = "no", status = 0)
}
u_regions <- unique(loci_dt[, .(chr, start, stop)])
message(sprintf("[Stage 5] Evaluating %d unique (locus, trait) targets across %d regions on %d chromosomes.",
                nrow(loci_dt), nrow(u_regions), length(unique(loci_dt$chr))))

# 2. Load 1000G EUR BIM and immediately restrict to SNPs inside target regions (~100k SNPs -> < 10 MB!)
bim <- fread(bim_file, select = c(1, 2, 4), col.names = c("CHR37", "SNP", "BP37"))
bim <- bim[grepl("^rs", SNP) & !duplicated(SNP)]
setkey(bim, CHR37, BP37)
bim_parts <- vector("list", nrow(u_regions))
for (k in seq_len(nrow(u_regions))) {
  r <- u_regions[k]
  bim_parts[[k]] <- bim[CHR37 == r$chr & BP37 >= r$start & BP37 <= r$stop]
}
bim_target <- unique(rbindlist(bim_parts), by = "SNP")
setkey(bim_target, SNP)
target_snp_vec <- bim_target$SNP
rm(bim, bim_parts); gc(TRUE)
message(sprintf("[Stage 5] Restricted BIM universe to %d target-region rsIDs (< 15 MB RAM).", nrow(bim_target)))

# Robust resumable downloader for Zenodo (supports Accept-Ranges: bytes, NO hard --max-time cutoff!)
download_zenodo_resumable <- function(fname, dest_path, verify_gzip = FALSE, max_attempts = 10L) {
  urls <- c(
    sprintf("https://zenodo.org/records/5543735/files/%s?download=1", fname),
    sprintf("https://zenodo.org/api/records/5543735/files/%s/content", fname)
  )
  for (att in seq_len(max_attempts)) {
    u <- urls[((att - 1L) %% 2L) + 1L]
    if (att > 1L) Sys.sleep(min(30, 4 * att))
    rc <- system2("curl", args = c(
      "-fsSL", "-C", "-",
      "--connect-timeout", "20",
      "--speed-limit", "5000", "--speed-time", "45",
      "-o", dest_path, u
    ))
    if (rc == 0 && file.exists(dest_path) && file.info(dest_path)$size >= 1000) {
      if (!verify_gzip) return(TRUE)
      gz_ok <- system2("gzip", args = c("-t", dest_path)) == 0
      if (gz_ok) return(TRUE)
      message(sprintf("  [WARN] %s failed gzip -t on attempt %d; removing corrupt partial file.", fname, att))
      unlink(dest_path)
    } else if (rc == 33 || rc == 22) {
      # HTTP 416 range error (33) or HTTP 4xx/5xx (22): if tiny error body, clear it
      if (file.exists(dest_path) && file.info(dest_path)$size < 10000) unlink(dest_path)
    }
  }
  unlink(dest_path)
  FALSE
}

# 3. Download Bryois 2022 snp_pos.txt with byte-range resume (204 MB @ ~0.9 MB/s -> ~220s, never cut off)
snp_pos_path <- file.path(eqtl_dir, "snp_pos.txt")
if (!file.exists(snp_pos_path) || file.info(snp_pos_path)$size < 1e8) {
  message("[Stage 5] Downloading Bryois 2022 snp_pos.txt (204 MB) with byte-range resume...")
  ok_sp <- download_zenodo_resumable("snp_pos.txt", snp_pos_path, verify_gzip = FALSE, max_attempts = 12L)
  if (!ok_sp || file.info(snp_pos_path)$size < 1e8) {
    stop("Failed to download complete Bryois 2022 snp_pos.txt from Zenodo 5543735")
  }
}
snp_pos <- fread(snp_pos_path, select = c("SNP", "effect_allele", "other_allele"))
snp_pos <- snp_pos[SNP %chin% target_snp_vec]
snp_pos[, `:=`(EA_EQ = toupper(effect_allele), OA_EQ = toupper(other_allele))]
snp_pos <- snp_pos[!duplicated(SNP), .(SNP, EA_EQ, OA_EQ)]
setkey(snp_pos, SNP)
unlink(snp_pos_path)
gc(TRUE)
message(sprintf("[Stage 5] Retained %d Bryois allele-annotated SNPs inside target regions.", nrow(snp_pos)))

# 4. Preload ONLY target-region SNPs for each needed GWAS (~5 MB/trait -> < 60 MB total!)
gwas_cache <- new.env(parent = emptyenv())
needed_traits <- unique(loci_dt$trait)
for (tr in needed_traits) {
  fp <- file.path(clean_dir, paste0(tr, "_clean_full.tsv.gz"))
  if (!file.exists(fp)) next
  dt <- fread(fp, select = c("SNP", "A1", "A2", "BETA", "SE", "P", "N", "EAF"))
  dt <- dt[SNP %chin% target_snp_vec & is.finite(BETA) & is.finite(SE) & SE > 0]
  dt[, `:=`(A1 = toupper(A1), A2 = toupper(A2))]
  dt <- dt[!duplicated(SNP)]
  m <- merge(dt, bim_target[, .(SNP, CHR = CHR37, BP = BP37)], by = "SNP")
  setkey(m, CHR, BP)
  assign(tr, m, envir = gwas_cache)
  rm(dt, m)
}
gc(TRUE)
message(sprintf("[Stage 5] Preloaded compact target-region GWAS slices for %d traits.", length(ls(gwas_cache))))

case_traits <- c(
  "AD_IGAP_Kunkle2019", "AD_FinnGen_R12", "AD_Bellenguez2022",
  "Insomnia_Watanabe2022", "PVS_WM_Duperron2023", "OSA_FinnGen_R12"
)
res_list <- list(); r_idx <- 1L
dl_ok <- 0L; dl_fail <- 0L

for (ch in sort(unique(loci_dt$chr))) {
  sub_loci <- loci_dt[chr == ch]
  chr_snps <- bim_target[CHR37 == ch]$SNP
  message(sprintf("[Stage 5] Processing chr%d (%d target locus-traits, %d target SNPs)...",
                  ch, nrow(sub_loci), length(chr_snps)))
  for (ct in cell_types) {
    fname <- sprintf("%s.%d.gz", ct, ch)
    fpath <- file.path(eqtl_dir, fname)
    if (!file.exists(fpath)) {
      Sys.sleep(1.5) # polite pacing to avoid Zenodo 504/429 gateway throttling
      ok_dl <- download_zenodo_resumable(fname, fpath, verify_gzip = TRUE, max_attempts = 8L)
      if (!ok_dl) {
        dl_fail <- dl_fail + 1L
        message(sprintf("  [WARN] Failed to download %s after 8 resumable attempts; skipping.", fname))
        next
      }
    }
    dl_ok <- dl_ok + 1L
    eq <- tryCatch(
      fread(fpath, header = FALSE, col.names = c("GENE", "SNP", "DIST_TSS", "EQTL_P", "EQTL_BETA")),
      error = function(e) NULL
    )
    unlink(fpath) # free disk immediately
    if (is.null(eq) || nrow(eq) == 0) next
    eq <- eq[SNP %chin% chr_snps & is.finite(EQTL_P) & EQTL_P > 0 & EQTL_P < 1 & is.finite(EQTL_BETA)]
    if (nrow(eq) == 0) { rm(eq); next }
    eq[, EQTL_Z := qnorm(EQTL_P / 2, lower.tail = FALSE) * sign(EQTL_BETA)]
    eq[, EQTL_SE := abs(EQTL_BETA / ifelse(abs(EQTL_Z) > 1e-6, EQTL_Z, NA_real_))]
    eq <- eq[is.finite(EQTL_SE) & EQTL_SE > 0]
    eq <- merge(eq, snp_pos, by = "SNP")
    setkey(eq, SNP)

    for (li in seq_len(nrow(sub_loci))) {
      tr <- sub_loci$trait[li]; st <- sub_loci$start[li]; en <- sub_loci$stop[li]
      if (!exists(tr, envir = gwas_cache)) next
      gdt <- get(tr, envir = gwas_cache)
      gw <- gdt[CHR == ch & BP >= st & BP <= en]
      if (nrow(gw) < 20) next
      ov <- merge(gw, eq, by = "SNP", allow.cartesian = TRUE)
      if (nrow(ov) < 20) next

      same_dir <- (ov$A1 == ov$EA_EQ & ov$A2 == ov$OA_EQ)
      flip_dir <- (ov$A1 == ov$OA_EQ & ov$A2 == ov$EA_EQ)
      ov <- ov[same_dir | flip_dir]
      if (nrow(ov) < 20) next
      ov[A1 == OA_EQ & A2 == EA_EQ, EQTL_BETA := -EQTL_BETA]

      cand_genes <- unique(ov[EQTL_P < 1e-3]$GENE)
      for (g in cand_genes) {
        sub_g <- unique(ov[GENE == g], by = "SNP")
        if (nrow(sub_g) < 15) next
        maf <- ifelse(is.finite(sub_g$EAF) & sub_g$EAF > 0 & sub_g$EAF < 1,
                      pmin(sub_g$EAF, 1 - sub_g$EAF), 0.2)
        maf <- pmin(pmax(maf, 1e-4), 0.5 - 1e-4)

        ds_gw <- list(
          beta = sub_g$BETA, varbeta = sub_g$SE^2, snp = sub_g$SNP, MAF = maf,
          N = median(sub_g$N, na.rm = TRUE),
          type = if (tr %in% case_traits) "cc" else "quant"
        )
        if (ds_gw$type == "cc") ds_gw$s <- 0.25
        ds_eq <- list(
          beta = sub_g$EQTL_BETA, varbeta = sub_g$EQTL_SE^2, snp = sub_g$SNP, MAF = maf,
          N = 192, type = "quant"
        )

        cr <- tryCatch({
          out_tmp <- NULL
          invisible(capture.output(out_tmp <- suppressMessages(suppressWarnings(coloc.abf(ds_gw, ds_eq)))))
          out_tmp
        }, error = function(e) NULL)
        if (is.null(cr)) next
        sm <- cr$summary
        rm(cr)
        if (sm["PP.H4.abf"] >= 0.50 || min(sub_g$EQTL_P) < 1e-5) {
          top_i <- which.min(sub_g$EQTL_P)
          smr_b <- sub_g$BETA[top_i] / sub_g$EQTL_BETA[top_i]
          z_gw  <- sub_g$BETA[top_i] / sub_g$SE[top_i]
          z_eq  <- sub_g$EQTL_BETA[top_i] / sub_g$EQTL_SE[top_i]
          smr_z2 <- (z_gw^2 * z_eq^2) / (z_gw^2 + z_eq^2)
          smr_p <- pchisq(smr_z2, df = 1, lower.tail = FALSE)
          res_list[[r_idx]] <- data.table(
            chr = ch, start = st, stop = en, trait = tr, partner = sub_loci$partner[li],
            locus_source = sub_loci$source[li],
            cell_type = ct, gene = g, nsnps = as.integer(sm["nsnps"]),
            top_eqtl_snp = sub_g$SNP[top_i],
            top_eqtl_p = signif(sub_g$EQTL_P[top_i], 3),
            top_eqtl_gwas_p = signif(sub_g$P[top_i], 3),
            gwas_beta = round(sub_g$BETA[top_i], 5),
            eqtl_beta_aligned = round(sub_g$EQTL_BETA[top_i], 5),
            PP.H0 = round(sm["PP.H0.abf"], 4),
            PP.H1 = round(sm["PP.H1.abf"], 4),
            PP.H2 = round(sm["PP.H2.abf"], 4),
            PP.H3 = round(sm["PP.H3.abf"], 4),
            PP.H4 = round(sm["PP.H4.abf"], 4),
            smr_beta = round(smr_b, 4),
            smr_p = signif(smr_p, 3),
            verdict = ifelse(sm["PP.H4.abf"] >= 0.80, "COLOC_H4_STRONG",
                      ifelse(sm["PP.H4.abf"] >= 0.50, "COLOC_H4_SUGGESTIVE", "LOW_H4"))
          )
          r_idx <- r_idx + 1L
        }
      }
    }
    rm(eq); gc(FALSE)
  }
  # Checkpoint partial CSV after every chromosome
  if (length(res_list) > 0) {
    tmp_out <- rbindlist(res_list)[order(-PP.H4, smr_p)]
    fwrite(tmp_out, file.path(out_dir, "Stage5_Bryois_Brain_sneQTL_Coloc.csv"))
  }
  message(sprintf("  [Stage 5] Finished chr%d (cumulative downloads: %d OK / %d fail, hits=%d)",
                  ch, dl_ok, dl_fail, length(res_list)))
}

out_dt <- if (length(res_list) > 0) rbindlist(res_list)[order(-PP.H4, smr_p)] else data.table()
if (nrow(out_dt) > 0) {
  out_dt[, smr_fdr := signif(p.adjust(smr_p, method = "BH"), 3)]
}
fwrite(out_dt, file.path(out_dir, "Stage5_Bryois_Brain_sneQTL_Coloc.csv"))
message(sprintf("[Stage 5] Done. Downloads: %d OK / %d failed. Saved %d brain sn-eQTL coloc results (%d strong PP.H4 >= 0.80, %d suggestive PP.H4 >= 0.50).",
                dl_ok, dl_fail, nrow(out_dt),
                if (nrow(out_dt) > 0) sum(out_dt$PP.H4 >= 0.80) else 0L,
                if (nrow(out_dt) > 0) sum(out_dt$PP.H4 >= 0.50) else 0L))
if (nrow(out_dt) > 0) print(out_dt[1:min(30, .N)])
