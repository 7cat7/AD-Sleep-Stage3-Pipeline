#!/usr/bin/env python3
"""
Stage 0 (v3.1): Streaming Full-Genome GWAS Summary Statistics QC & Harmonization
Optimized for Google Colab Free (12.7 GB RAM) via chunked C-engine parsing.

Key safeguards (v3.1):
  1. Uses full genome-wide summary statistics (5M-12M SNPs; never top-hit tables).
  2. Preserves true effect/other alleles (A1/A2); never fabricates complementary bases.
  3. Supports GWAS Catalog harmonised (hm_*), standard GWAS Catalog, FinnGen, SDKP,
     UKB/BIG40, PGC, GIANT, CHARGE, and GLGC schemas.
  4. Computes Z = BETA/SE or log(OR)/SE directly; never truncates |Z| > 10.
  5. Filters MAF < 0.01, INFO < 0.80, non-ACGT/multiallelic, and palindromic SNPs
     (A/T, C/G) with 0.42 <= EAF <= 0.58.
  6. Exports dual tracks:
       - <trait>_clean_full.tsv.gz    (MHC chr6:25-34 Mb masked)
       - <trait>_clean_noAPOE.tsv.gz  (MHC + APOE chr19:44-46 Mb masked)
     plus <trait>_qc_summary.json for Stage 0.5 Go/No-Go auditing.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2

VALID_BASES = {"A", "C", "G", "T"}
PALINDROMIC_PAIRS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

# Exclusion windows (Mb) for GRCh37 and GRCh38 (44-46 Mb covers APOE +/- ~1 Mb in both)
MHC_WINDOWS = {
    "GRCh37": (6, 25_000_000, 34_000_000),
    "GRCh38": (6, 25_000_000, 34_000_000),
}
APOE_WINDOWS = {
    "GRCh37": (19, 44_000_000, 46_000_000),
    "GRCh38": (19, 44_000_000, 46_000_000),
}

# Ordered by priority: GWAS Catalog harmonised (hm_*) first, then standard schemas
COL_ALIASES = {
    "SNP": [
        "hm_rsid", "SNP", "rsid", "RSID", "rs_id", "rsids",
        "variant_id", "MARKERNAME", "MarkerName", "ID", "Name",
    ],
    "CHR": ["hm_chrom", "CHR", "#chrom", "chrom", "CHROM", "chromosome", "chr"],
    "BP": ["hm_pos", "BP", "pos", "POS", "base_pair_location", "position", "bp"],
    "A1": [
        "hm_effect_allele", "A1", "EFFECT_ALLELE", "effect_allele",
        "alt", "ALT", "EA", "Allele1", "allele1", "tested_allele",
    ],
    "A2": [
        "hm_other_allele", "A2", "OTHER_ALLELE", "other_allele", "ALLELE0", "allele0", "a0", "A0",
        "Non_Effect_allele", "non_effect_allele", "ref", "REF", "NEA", "Allele2", "allele2",
    ],
    "BETA": ["hm_beta", "BETA", "beta", "beta1", "BETA1", "EFFECT", "Effect", "b", "logOR", "LOGOR"],
    "OR": ["hm_odds_ratio", "OR", "odds_ratio", "OddsRatio"],
    "SE": ["SE", "se", "standard_error", "sebeta", "LOGOR_SE", "logor_se", "StdErr", "STDERR", "se_gc"],
    "Z": ["Z", "Zscore", "zscore", "z_score", "Z_STAT", "z"],
    "P": [
        "P", "p_value", "Pvalue", "PVAL", "pval", "P_VALUE", "P-value",
        "P_BOLT_LMM", "P_BOLT_LMM_INF", "P_LINREG", "p", "neg_log_10_p_value", "pval(-log10)",
    ],
    "EAF": [
        "hm_effect_allele_frequency", "EAF", "effect_allele_frequency", "A1FREQ", "a1freq",
        "af_alt", "FRQ", "AF", "AF1", "Freq1", "MAF", "eaf", "freq",
    ],
    "N": ["N", "n", "sample_size", "N_TOTAL", "Neff", "N_eff", "OBS_CT", "n_complete_samples"],
    "INFO": ["INFO", "info", "IMPINFO", "Rsq", "RSQ", "imp_info"],
}


def is_gzip_file(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def detect_delimiter(path: Path) -> str:
    opener = gzip.open if is_gzip_file(path) else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline()
    if "\t" in header:
        return "\t"
    if "," in header:
        return ","
    return r"\s+"


def resolve_columns(columns: list[str]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    cols_lower = {c.lower(): c for c in columns}
    for std_col, aliases in COL_ALIASES.items():
        for alias in aliases:
            if alias in columns:
                mapping[std_col] = alias
                break
            if alias.lower() in cols_lower:
                mapping[std_col] = cols_lower[alias.lower()]
                break
    return mapping


def clean_chunk(
    df: pd.DataFrame,
    colmap: dict[str, str],
    default_n: int | None,
    maf_min: float,
    info_min: float,
    pal_band: tuple[float, float],
    mhc_win: tuple[int, int, int],
    apoe_win: tuple[int, int, int],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    out = pd.DataFrame(index=df.index)
    out["CHR"] = pd.to_numeric(
        df[colmap["CHR"]].astype(str).str.replace("^chr", "", case=False, regex=True),
        errors="coerce",
    )
    out["BP"] = pd.to_numeric(df[colmap["BP"]], errors="coerce")
    # Oxford BIG40 uses a2 as the effect allele and a1 as the reference/other allele
    is_big40_schema = colmap.get("P", "").lower() == "pval(-log10)"
    if is_big40_schema:
        out["A1"] = df[colmap["A2"]].astype(str).str.strip().str.upper()
        out["A2"] = df[colmap["A1"]].astype(str).str.strip().str.upper()
    else:
        out["A1"] = df[colmap["A1"]].astype(str).str.strip().str.upper()
        out["A2"] = df[colmap["A2"]].astype(str).str.strip().str.upper()

    p_col = colmap["P"]
    if p_col.lower() in {"neg_log_10_p_value", "pval(-log10)"}:
        neg_log_p = pd.to_numeric(df[p_col], errors="coerce")
        out["P"] = np.power(10.0, -neg_log_p)
    else:
        out["P"] = pd.to_numeric(df[p_col], errors="coerce")

    out["EAF"] = pd.to_numeric(df[colmap["EAF"]], errors="coerce") if "EAF" in colmap else np.nan
    out["N"] = pd.to_numeric(df[colmap["N"]], errors="coerce") if "N" in colmap else float(default_n)
    out["INFO"] = pd.to_numeric(df[colmap["INFO"]], errors="coerce") if "INFO" in colmap else 1.0

    # Derive BETA/SE/Z cleanly (supports Z-only sumstats via Zhu et al. 2016 standardized formula)
    if "SE" in colmap and ("BETA" in colmap or "OR" in colmap):
        out["SE"] = pd.to_numeric(df[colmap["SE"]], errors="coerce")
        if "BETA" in colmap:
            out["BETA"] = pd.to_numeric(df[colmap["BETA"]], errors="coerce")
        else:
            or_vals = pd.to_numeric(df[colmap["OR"]], errors="coerce")
            out["BETA"] = np.where(or_vals > 0, np.log(or_vals), np.nan)
        out["Z"] = out["BETA"] / out["SE"]
    elif "Z" in colmap:
        z_vals = pd.to_numeric(df[colmap["Z"]], errors="coerce")
        out["Z"] = z_vals
        eaf_v = out["EAF"].to_numpy(dtype=np.float64)
        n_v = out["N"].to_numpy(dtype=np.float64)
        z_v = z_vals.to_numpy(dtype=np.float64)
        denom = 2.0 * eaf_v * (1.0 - eaf_v) * (n_v + z_v * z_v)
        out["SE"] = np.where(denom > 0, 1.0 / np.sqrt(denom), np.nan)
        out["BETA"] = z_v * out["SE"]
    else:
        raise ValueError("GWAS file must contain (BETA/OR + SE) or (Z + EAF + N).")

    if "SNP" in colmap:
        # Handle FinnGen multi-rsid strings like "rs123,rs456" -> keep first
        snp_series = df[colmap["SNP"]].astype(str).str.strip().str.split(",").str[0]
        missing_snp = snp_series.isin(["", "nan", "None", "NA", "."])
        fallback_id = (
            "chr" + out["CHR"].fillna(-1).astype(int).astype(str)
            + ":" + out["BP"].fillna(-1).astype(int).astype(str)
            + ":" + out["A1"] + ":" + out["A2"]
        )
        out["SNP"] = np.where(missing_snp, fallback_id, snp_series)
    else:
        out["SNP"] = (
            "chr" + out["CHR"].fillna(-1).astype(int).astype(str)
            + ":" + out["BP"].fillna(-1).astype(int).astype(str)
            + ":" + out["A1"] + ":" + out["A2"]
        )

    # Core validity filters
    valid = (
        out["SNP"].notna()
        & out["CHR"].between(1, 22)
        & out["BP"].notna()
        & out["BETA"].notna()
        & (out["SE"] > 0)
        & (out["P"] > 0)
        & (out["P"] <= 1.0)
        & (out["N"] > 0)
        & out["A1"].isin(VALID_BASES)
        & out["A2"].isin(VALID_BASES)
        & (out["A1"] != out["A2"])
        & (out["INFO"] >= info_min)
    )
    out = out.loc[valid].copy()
    if out.empty:
        return out, out

    # MAF & strand-ambiguous palindromic filter
    has_eaf = out["EAF"].notna()
    if has_eaf.any():
        eaf = out["EAF"].to_numpy()
        maf = np.minimum(eaf, 1.0 - eaf)
        keep_maf = (~has_eaf.to_numpy()) | (maf >= maf_min)
        is_pal = np.array([(a, b) in PALINDROMIC_PAIRS for a, b in zip(out["A1"], out["A2"])])
        in_band = has_eaf.to_numpy() & (eaf >= pal_band[0]) & (eaf <= pal_band[1])
        keep = keep_maf & ~(is_pal & in_band)
        out = out.loc[keep].copy()

    if out.empty:
        return out, out

    out["Z"] = out["BETA"] / out["SE"]
    out["CHR"] = out["CHR"].astype(int)
    out["BP"] = out["BP"].astype(int)

    in_mhc = (out["CHR"] == mhc_win[0]) & (out["BP"] >= mhc_win[1]) & (out["BP"] <= mhc_win[2])
    full_df = out.loc[~in_mhc].copy()

    in_apoe = (
        (full_df["CHR"] == apoe_win[0])
        & (full_df["BP"] >= apoe_win[1])
        & (full_df["BP"] <= apoe_win[2])
    )
    no_apoe_df = full_df.loc[~in_apoe].copy()
    return full_df, no_apoe_df


def harmonize_gwas(
    input_path: Path,
    output_dir: Path,
    trait_name: str,
    build: str = "GRCh37",
    default_n: int | None = None,
    maf_min: float = 0.01,
    info_min: float = 0.80,
    palindromic_eaf_band: tuple[float, float] = (0.42, 0.58),
    chunksize: int = 1_000_000,
) -> dict:
    print(f"\n[Stage 0 QC] Loading {trait_name} ({build}) from {input_path}")
    sep = detect_delimiter(input_path)
    comp = "gzip" if is_gzip_file(input_path) else None
    header_df = pd.read_csv(input_path, sep=sep, compression=comp, nrows=5, low_memory=False)
    colmap = resolve_columns(list(header_df.columns))

    required = ["CHR", "BP", "A1", "A2", "P"]
    missing = [c for c in required if c not in colmap]
    if missing:
        raise ValueError(f"Missing required columns {missing}. Found: {list(header_df.columns)}")
    has_beta_se = ("SE" in colmap) and ("BETA" in colmap or "OR" in colmap)
    has_z_only = ("Z" in colmap) and ("EAF" in colmap)
    if not (has_beta_se or has_z_only):
        raise ValueError(f"GWAS file must contain (BETA/OR + SE) or (Z + EAF). Found: {list(header_df.columns)}")
    if "N" not in colmap and default_n is None:
        raise ValueError("No N column found; supply --default-n.")

    print(f"  Resolved schema: {colmap}")
    usecols = sorted(set(colmap.values()))
    mhc_win = MHC_WINDOWS[build]
    apoe_win = APOE_WINDOWS[build]
    out_cols = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "Z", "P", "EAF", "N"]

    output_dir.mkdir(parents=True, exist_ok=True)
    full_path = output_dir / f"{trait_name}_clean_full.tsv.gz"
    no_apoe_path = output_dir / f"{trait_name}_clean_noAPOE.tsv.gz"

    seen_snps: set[str] = set()
    raw_rows = 0
    full_rows = 0
    no_apoe_rows = 0
    chi2_vals_full: list[np.ndarray] = []
    n_gws_full = 0
    n_gws_no_apoe = 0
    max_abs_z = 0.0

    with gzip.open(full_path, "wt", encoding="utf-8") as fh_full, gzip.open(
        no_apoe_path, "wt", encoding="utf-8"
    ) as fh_noapoe:
        fh_full.write("\t".join(out_cols) + "\n")
        fh_noapoe.write("\t".join(out_cols) + "\n")

        reader = pd.read_csv(
            input_path,
            sep=sep,
            compression=comp,
            usecols=usecols,
            chunksize=chunksize,
            low_memory=False,
        )
        for chunk in reader:
            raw_rows += len(chunk)
            full_c, no_apoe_c = clean_chunk(
                chunk, colmap, default_n, maf_min, info_min,
                palindromic_eaf_band, mhc_win, apoe_win,
            )
            if full_c.empty:
                continue

            # Deduplicate SNPs across chunks
            full_c = full_c.drop_duplicates(subset=["SNP"], keep="first")
            is_new = ~full_c["SNP"].isin(seen_snps)
            full_c = full_c.loc[is_new]
            if full_c.empty:
                continue
            seen_snps.update(full_c["SNP"].tolist())

            no_apoe_c = no_apoe_c.loc[no_apoe_c["SNP"].isin(full_c["SNP"])]

            full_c[out_cols].to_csv(fh_full, sep="\t", index=False, header=False)
            if not no_apoe_c.empty:
                no_apoe_c[out_cols].to_csv(fh_noapoe, sep="\t", index=False, header=False)

            z_arr = full_c["Z"].to_numpy(dtype=np.float64)
            chi2_vals_full.append(z_arr * z_arr)
            full_rows += len(full_c)
            no_apoe_rows += len(no_apoe_c)
            n_gws_full += int((full_c["P"] < 5e-8).sum())
            n_gws_no_apoe += int((no_apoe_c["P"] < 5e-8).sum())
            max_abs_z = max(max_abs_z, float(np.nanmax(np.abs(z_arr))))

    all_chi2 = np.concatenate(chi2_vals_full) if chi2_vals_full else np.array([np.nan])
    lambda_gc = float(np.nanmedian(all_chi2) / chi2.ppf(0.5, df=1))
    mean_chi2 = float(np.nanmean(all_chi2))

    summary = {
        "trait": trait_name,
        "genome_build": build,
        "raw_rows": raw_rows,
        "clean_full_rows": full_rows,
        "clean_noAPOE_rows": no_apoe_rows,
        "lambda_gc_full": round(lambda_gc, 4),
        "mean_chi2_full": round(mean_chi2, 4),
        "n_gws_snps_full": n_gws_full,
        "n_gws_snps_noAPOE": n_gws_no_apoe,
        "max_abs_z_full": round(max_abs_z, 2),
        "full_path": str(full_path),
        "no_apoe_path": str(no_apoe_path),
    }

    summary_path = output_dir / f"{trait_name}_qc_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(
        f"  Raw: {raw_rows:,} -> Clean full: {full_rows:,} -> noAPOE: {no_apoe_rows:,}\n"
        f"  lambda_GC={lambda_gc:.3f} | mean_chi2={mean_chi2:.3f} | "
        f"GWS SNPs (full/noAPOE)={n_gws_full:,}/{n_gws_no_apoe:,} | max|Z|={max_abs_z:.2f}"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 0 streaming GWAS QC & harmonization (v3.1).")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, default=Path("data/clean_gwas"))
    parser.add_argument("--trait", type=str, required=True)
    parser.add_argument("--build", choices=["GRCh37", "GRCh38"], default="GRCh37")
    parser.add_argument("--default-n", type=int, default=None)
    parser.add_argument("--maf-min", type=float, default=0.01)
    parser.add_argument("--info-min", type=float, default=0.80)
    parser.add_argument("--chunksize", type=int, default=1_000_000)
    args = parser.parse_args()

    harmonize_gwas(
        input_path=args.input,
        output_dir=args.outdir,
        trait_name=args.trait,
        build=args.build,
        default_n=args.default_n,
        maf_min=args.maf_min,
        info_min=args.info_min,
        chunksize=args.chunksize,
    )


if __name__ == "__main__":
    main()
