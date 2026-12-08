#!/usr/bin/env python3
"""
Stage 4 (v3.2 — RQ3 Mechanism): Pan-Lineage Cortical & Choroid Plexus Cellular Grounding
Computes gene-level association Z-scores (from full-genome GRCh37-aligned GWAS using GENCODE v19
+/- 35kb/10kb gene windows) and runs MAGMA-style competitive gene-set enrichment regression
(adjusting for log(n_snps) and log(gene_length)) across 11 pan-lineage neuro-vascular-immune
cell-type & state programs:
  1. Excitatory Neurons
  2. Inhibitory Neurons
  3. AQP4+ Perivascular Astrocytes (Glymphatic endfeet)
  4. Vascular Endothelial & BBB
  5. Pericytes & VSMC (Vasomotion)
  6. Homeostatic Microglia
  7. Complement-Activated Microglia
  8. Disease-Associated Microglia (DAM)
  9. ACSL1+ Lipid-Droplet-Accumulating Microglia (LDAM; Haney et al., Nature 2024)
 10. Choroid Plexus Epithelial (CSF production/barrier)
 11. Border-Associated Macrophages (BAMs; perivascular/CP immune)
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm, t as t_dist

# Curated canonical human neuro-vascular-immune & LDAM/CP/BAM gene programs
CELL_PROGRAMS: dict[str, list[str]] = {
    "Excitatory_Neurons": [
        "SLC17A7", "SATB2", "CAMK2A", "TBR1", "RORB", "CUX2", "FEZF2", "BCL11B", "NRGN", "SYT1",
        "SNAP25", "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "DLG4", "SHANK3", "HOMER1", "SV2A",
        "RBFOX3", "MAP2", "NEFL", "NEFM", "STMN2", "VSNL1", "ENC1", "PCP4", "THEMIS", "FOXP2",
    ],
    "Inhibitory_Neurons": [
        "GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP", "LAMP5", "ADARB2", "LHX6", "SOX6",
        "ERBB4", "TAC1", "NPY", "CALB1", "CALB2", "RELN", "CCK", "CNR1", "KCNC1", "KCNAB1",
        "SCG2", "PROX1", "HTR3A", "NDNF", "PAX6", "DLX1", "DLX2", "DLX5", "DLX6", "SYNPR",
    ],
    "AQP4_Astrocytes_Glymphatic": [
        "AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1", "GJB6", "SOX9", "S100B", "GLUL",
        "CLU", "APOE", "SNTA1", "DAG1", "DMD", "DTNA", "MLC1", "HEPACAM", "KCNJ10", "ATP1A2",
        "FGFR3", "BMPR1B", "NFIA", "NFIB", "SLC4A4", "AGT", "SPARCL1", "GPM6A", "C3", "SERPINA3",
    ],
    "Vascular_Endothelial_BBB": [
        "CLDN5", "OCLN", "TJP1", "PECAM1", "CDH5", "VWF", "FLT1", "KDR", "TIE1", "TEK",
        "SLC2A1", "ABCB1", "ABCG2", "MFSD2A", "SLCO1A2", "SLCO2B1", "BSG", "ESAM", "ENG", "ERG",
        "EPAS1", "NOS3", "ICAM1", "VCAM1", "SELE", "SELP", "EDN1", "PLVAP", "ERG", "ADGRL4",
    ],
    "Pericytes_VSMC_Vasomotion": [
        "PDGFRB", "CSPG4", "RGS5", "ACTA2", "MYH11", "TAGLN", "CNN1", "NOTCH3", "ABCC9", "KCNJ8",
        "MCAM", "ANPEP", "VTN", "COL4A1", "COL4A2", "LAMA2", "MYLK", "MYL9", "TPM2", "CALD1",
        "EDNRA", "ADRA1A", "ADRA1B", "ADRA1D", "GUCY1A1", "GUCY1B1", "PRKG1", "TBX18", "FOXC1", "HIGD1B",
    ],
    "Homeostatic_Microglia": [
        "P2RY12", "TMEM119", "CX3CR1", "CSF1R", "TREM2", "HEXB", "GPR34", "OLFML3", "SALL1", "SELPLG",
        "AIF1", "ITGAM", "C1QA", "C1QB", "C1QC", "SPI1", "IRF8", "RUNX1", "MEF2C", "INPP5D",
        "BIN1", "CD33", "MS4A4A", "MS4A6A", "PLCG2", "ABI3", "PTPRC", "TYROBP", "FCER1G", "LAPTM5",
    ],
    "Complement_Microglia": [
        "C1QA", "C1QB", "C1QC", "C3", "C3AR1", "CR1", "ITGAM", "ITGB2", "ITGAX", "C5AR1",
        "CFH", "CFI", "C4A", "C4B", "CLU", "SERPING1", "CD46", "CD55", "CD59", "VSIG4",
        "C1R", "C1S", "C2", "CFB", "CFD", "PROS1", "MERTK", "AXL", "GAS6", "TYRO3",
    ],
    "DAM_Microglia": [
        "TREM2", "APOE", "LPL", "CST7", "SPP1", "GPNMB", "ITGAX", "CLEC7A", "CD9", "CD63",
        "CTSB", "CTSD", "CTSL", "CTSZ", "TYROBP", "B2M", "FTH1", "FTL", "LGALS3", "FABP5",
        "AXL", "CSF1", "CCL3", "CCL4", "IL1B", "IGF1", "TIMP2", "CD68", "GRN", "PLD3",
    ],
    "ACSL1_LDAM_Microglia": [
        "ACSL1", "PLIN2", "PLIN3", "NAMPT", "DPYD", "CD163", "ABCA1", "ABCG1", "APOE", "APOC1",
        "LPL", "DGAT1", "DGAT2", "SOAT1", "FASN", "SCD", "SREBF1", "SREBF2", "PPARG", "RXRA",
        "NPC1", "NPC2", "LIPA", "PSAP", "GRN", "CH25H", "CYBB", "SOD2", "HMOX1", "FTH1",
    ],
    "Choroid_Plexus_Epithelial": [
        "TTR", "FOLR1", "AQP1", "CLIC6", "HTR2C", "KCNJ13", "KL", "OTX2", "PRLR", "SLC4A10",
        "SLC4A5", "SLC12A2", "ATP1A1", "ATP1B1", "CA2", "CA12", "CLDN1", "CLDN2", "CLDN3", "ECSCR",
        "FOXJ1", "DNAH5", "RSPH1", "IGF2", "IGFBP2", "SPARC", "SFRP1", "WNT5A", "BMP4", "MSX1",
    ],
    "Border_Associated_Macrophages_BAMs": [
        "MRC1", "CD163", "LYVE1", "MS4A7", "F13A1", "STAB1", "SIGLEC1", "FOLR2", "COLEC12", "DAB2",
        "CD209", "HLA-DRA", "HLA-DRB1", "CD74", "MAF", "MAFB", "CSF1R", "C1QA", "C1QB", "C1QC",
        "APOE", "GPNMB", "SPP1", "TREM2", "CYBB", "FCGR2A", "FCGR3A", "PF4", "C3AR1", "CCL2",
    ],
}

CORE_TRAITS = [
    "Accel_SleepFrag_Jones2019",
    "Accel_SleepEff_Jones2019",
    "Accel_SleepDur_Jones2019",
    "Circadian_RA_Ferguson2018",
    "Chronotype_Jones2019",
    "Daytime_Nap_Dashti2021",
    "Insomnia_Watanabe2022",
    "OSA_FinnGen_R12",
    "DTI_ALPS_Mean_Huang2025",
    "PVS_WM_Duperron2023",
    "CPV_LH_BIG40",
    "BAG_Jawinski2025_EUR",
    "AD_IGAP_Kunkle2019",
    "AD_FinnGen_R12",
    "AD_Bellenguez2022",
    "CSF_Abeta42_Jansen2022",
    "CSF_ptau_Jansen2022",
]


def load_gene_table(gene_bed: Path) -> pd.DataFrame:
    df = pd.read_csv(
        gene_bed, sep="\t", header=None,
        names=["CHR", "START", "END", "GENE"],
        dtype={"CHR": str, "START": int, "END": int, "GENE": str},
    )
    df["CHR"] = df["CHR"].str.replace("^chr", "", case=False, regex=True)
    df = df[df["CHR"].isin([str(c) for c in range(1, 23)])].copy()
    df["CHR"] = df["CHR"].astype(int)
    df["WIN_START"] = np.maximum(0, df["START"] - 35_000)
    df["WIN_END"] = df["END"] + 10_000
    df["GENE_LEN"] = np.maximum(1, df["END"] - df["START"])
    return df.drop_duplicates(subset=["GENE"]).reset_index(drop=True)


def compute_gene_z(gwas_df: pd.DataFrame, genes_df: pd.DataFrame) -> pd.DataFrame:
    """Fast vectorized per-chromosome gene-level association (mean chi2 -> Z, plus top SNP P)."""
    records = []
    for ch, g_ch in genes_df.groupby("CHR"):
        s_ch = gwas_df[gwas_df["CHR"] == ch]
        if s_ch.empty:
            continue
        bps = s_ch["BP"].to_numpy()
        z2s = (s_ch["Z"].to_numpy(dtype=np.float64)) ** 2
        order = np.argsort(bps)
        bps = bps[order]
        z2s = z2s[order]

        starts = np.searchsorted(bps, g_ch["WIN_START"].to_numpy(), side="left")
        ends = np.searchsorted(bps, g_ch["WIN_END"].to_numpy(), side="right")
        gnames = g_ch["GENE"].to_numpy()
        glens = g_ch["GENE_LEN"].to_numpy()

        for gname, glen, st, en in zip(gnames, glens, starts, ends):
            n_snps = en - st
            if n_snps < 1:
                continue
            seg = z2s[st:en]
            mean_z2 = float(np.mean(seg))
            max_z2 = float(np.max(seg))
            # Satterthwaite/probit-normalized gene score proxy
            gene_score = float(np.log1p(mean_z2))
            records.append((gname, int(ch), int(glen), int(n_snps), mean_z2, max_z2, gene_score))

    gdf = pd.DataFrame(records, columns=["GENE", "CHR", "GENE_LEN", "N_SNPS", "MEAN_CHI2", "MAX_CHI2", "GENE_SCORE"])
    # Rank-based inverse normal transform -> standard normal gene Z (matches MAGMA ZSTAT scale)
    ranks = gdf["MEAN_CHI2"].rank(method="average")
    gdf["ZSTAT"] = norm.ppf(ranks / (len(gdf) + 1.0))
    return gdf


def competitive_enrichment(gdf: pd.DataFrame, gene_set: list[str]) -> tuple[int, float, float, float]:
    """MAGMA-style OLS: ZSTAT ~ in_set + log(N_SNPS) + log(GENE_LEN) (one-sided positive enrichment)."""
    in_set = gdf["GENE"].isin(set(gene_set)).astype(float).to_numpy()
    n_found = int(in_set.sum())
    if n_found < 5:
        return n_found, np.nan, np.nan, np.nan

    y = gdf["ZSTAT"].to_numpy(dtype=np.float64)
    X = np.column_stack([
        np.ones(len(gdf)),
        in_set,
        np.log1p(gdf["N_SNPS"].to_numpy(dtype=np.float64)),
        np.log1p(gdf["GENE_LEN"].to_numpy(dtype=np.float64)),
    ])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = len(y) - X.shape[1]
    s2 = float(np.sum(resid ** 2) / df)
    cov = s2 * np.linalg.inv(X.T @ X)
    b_set = float(beta[1])
    se_set = float(np.sqrt(cov[1, 1]))
    t_val = b_set / se_set
    p_one = float(t_dist.sf(t_val, df=df))
    return n_found, b_set, se_set, p_one


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--clean-dir", type=Path, required=True)
    parser.add_argument("--bim", type=Path, required=True)
    parser.add_argument("--gene-bed", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    genes_df = load_gene_table(args.gene_bed)
    print(f"[Stage 4] Loaded {len(genes_df):,} autosomal genes from {args.gene_bed}")

    # Load GRCh37 BIM coordinates for uniform alignment across GRCh37/GRCh38 traits
    bim = pd.read_csv(
        args.bim, sep=r"\s+", header=None, usecols=[0, 1, 3],
        names=["CHR37", "SNP", "BP37"], low_memory=False,
    )
    bim = bim.drop_duplicates(subset=["SNP"])

    enrich_rows = []
    top_gene_rows = []

    for trait in CORE_TRAITS:
        fp = args.clean_dir / f"{trait}_clean_full.tsv.gz"
        if not fp.exists():
            continue
        print(f"[Stage 4] Computing gene scores & pan-lineage enrichment for {trait}...")
        df = pd.read_csv(fp, sep="\t", usecols=["SNP", "Z"], low_memory=False)
        df = df[df["SNP"].astype(str).str.startswith("rs") & np.isfinite(df["Z"])]
        m = df.merge(bim, on="SNP", how="inner")
        m = m.rename(columns={"CHR37": "CHR", "BP37": "BP"})
        if len(m) < 50_000:
            continue

        gdf = compute_gene_z(m, genes_df)
        # Save top 30 genes per trait
        top30 = gdf.sort_values("MEAN_CHI2", ascending=False).head(30).copy()
        top30.insert(0, "trait", trait)
        top_gene_rows.append(top30)

        for prog_name, gset in CELL_PROGRAMS.items():
            n_f, b, se, p = competitive_enrichment(gdf, gset)
            enrich_rows.append({
                "trait": trait,
                "cell_program": prog_name,
                "n_genes_mapped": n_f,
                "beta": round(b, 4) if pd.notna(b) else np.nan,
                "se": round(se, 4) if pd.notna(se) else np.nan,
                "t_stat": round(b / se, 3) if pd.notna(b) and pd.notna(se) and se > 0 else np.nan,
                "p_one_sided": p,
            })

    edf = pd.DataFrame(enrich_rows)
    if not edf.empty:
        # BH-FDR across all tests
        pvals = edf["p_one_sided"].fillna(1.0).to_numpy()
        n = len(pvals)
        order = np.argsort(pvals)
        fdr = np.empty(n)
        prev = 1.0
        for rank_idx in range(n - 1, -1, -1):
            i = order[rank_idx]
            val = min(prev, pvals[i] * n / (rank_idx + 1))
            fdr[i] = val
            prev = val
        edf["fdr"] = fdr
        edf = edf.sort_values("p_one_sided")

    edf.to_csv(args.outdir / "Stage4_PanLineage_CellProgram_Enrichment.csv", index=False)
    if top_gene_rows:
        pd.concat(top_gene_rows, ignore_index=True).to_csv(args.outdir / "Stage4_Top30_Genes_Per_Trait.csv", index=False)
    print(f"[Stage 4] Done. Saved {len(edf)} enrichment tests. Top hits (p < 0.05):")
    print(edf[edf["p_one_sided"] < 0.05].head(30).to_string(index=False))


if __name__ == "__main__":
    main()
