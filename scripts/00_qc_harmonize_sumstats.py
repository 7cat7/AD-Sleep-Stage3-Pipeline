#!/usr/bin/env python3
"""
Stage 0 (v3.2 — Statistically Audited): Streaming Full-Genome GWAS QC & Harmonization
Implements all P0/P1 audit fixes:
  1. Preserves P == 0 numerical underflow SNPs (e.g., extreme APOE signals with |Z| > 37)
     instead of dropping them; flags underflow count in qc_summary.json.
  2. Never treats unsigned MAF as directional EAF.
  3. Leaves missing INFO as NaN (never fabricates INFO = 1.0); filters INFO >= info_min
     only when INFO is actually present.
  4. Deduplicates both full and noAPOE tracks cleanly across chunks.
  5. Records Wald P vs. reported P concordance (compatible with SPA / mixed-model GWAS).
  6. Fixes Oxford BIG40 allele orientation (a2 = effect allele, a1 = reference allele).
  7. Explicitly flags genome_build and needs_grch37_liftover_for_lava in qc_summary.json.
"""

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

VALID_BASES = {"A", "C", "G", "T"}
PALINDROMIC_PAIRS = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}

MHC_WINDOWS = {
    "GRCh37": (6, 25_000_000, 34_000_000),
    "GRCh38": (6, 25_000_000, 34_000_000),
}
APOE_WINDOWS = {
    "GRCh37": (19, 44_000_000, 46_000_000),
    "GRCh38": (19, 44_000_000, 46_000_000),
}

# Note: unsigned 'MAF' is intentionally excluded from directional EAF aliases
COL_ALIASES = {
    "SNP": [
        "hm_rsid", "RSID_UKB", "SNP", "rsid", "RSID", "rs_id", "rsids",
        "variant_id", "MARKERNAME", "MarkerName", "ID", "Name",
    ],
    "CHR": ["hm_chrom", "CHR", "#chrom", "chrom", "CHROM", "chromosome", "chr"],
    "BP": ["hm_pos", "POS_b37", "BP", "pos", "POS", "base_pair_location", "position", "bp"],
    "A1": [
        "hm_effect_allele", "A1", "EFFECT_ALLELE", "effect_allele",
        "alt", "ALT", "EA", "Allele1", "allele1", "tested_allele",
    ],
    "A2": [
        "hm_other_allele", "A2", "OTHER_ALLELE", "other_allele", "ALLELE0", "allele0", "a0", "A0",
        "Non_Effect_allele", "non_effect_allele", "ref", "REF", "NEA", "Allele2", "allele2",
    ],
    "BETA": ["hm_beta", "EFFECT_SIZE", "BETA_SLEEPDURATION", "BETA", "beta", "beta1", "BETA1", "EFFECT", "Effect", "b", "logOR", "LOGOR"],
    "OR": ["hm_odds_ratio", "OR", "odds_ratio", "OddsRatio"],
    "SE": ["SE_SLEEPDURATION", "SE", "se", "standard_error", "sebeta", "LOGOR_SE", "logor_se", "StdErr", "STDERR", "se_gc"],
    "Z": ["Z", "Zscore", "zscore", "z_score", "Z_STAT", "z"],
    "P": [
        "P_SLEEPDURATION", "P", "p_value", "Pvalue", "PVAL", "pval", "P_VALUE", "P-value",
        "P_BOLT_LMM", "P_BOLT_LMM_INF", "P_LINREG", "p", "neg_log_10_p_value", "pval(-log10)",
    ],
    "EAF": [
        "hm_effect_allele_frequency", "POOLED_ALT_AF", "A1_FREQ", "EAF", "effect_allele_frequency",
        "A1FREQ", "a1freq", "af_alt", "FRQ", "AF", "AF1", "Freq1", "eaf", "freq",
    ],
    "N": ["N", "n", "sample_size", "N_TOTAL", "Neff", "N_eff", "OBS_CT", "NMISS", "n_complete_samples"],
    "INFO": ["INFO", "INFO_UKB", "info", "IMPINFO", "Rsq", "RSQ", "imp_info"],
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


def resolve_columns(columns: list[str], col_prefix: str = "") -> dict[str, str]:
    mapping: dict[str, str] = {}
    cols_lower = {c.lower(): c for c in columns}
    if col_prefix:
        for std_col, suffixes in (
            ("BETA", ("BETA", "EFFECT")),
            ("SE", ("SE",)),
            ("P", ("P", "PVAL", "P_VALUE")),
            ("EAF", ("A1FREQ", "EAF", "AF")),
            ("N", ("N",)),
        ):
            for sfx in suffixes:
                cand = f"{col_prefix}{sfx}"
                if cand in columns:
                    mapping[std_col] = cand
                    break
                if cand.lower() in cols_lower:
                    mapping[std_col] = cols_lower[cand.lower()]
                    break
    for std_col, aliases in COL_ALIASES.items():
        if std_col in mapping:
            continue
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
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    out = pd.DataFrame(index=df.index)
    out["CHR"] = pd.to_numeric(
        df[colmap["CHR"]].astype(str).str.replace("^chr", "", case=False, regex=True),
        errors="coerce",
    )
    out["BP"] = pd.to_numeric(df[colmap["BP"]], errors="coerce")

    # Oxford BIG40 convention: a2 = effect allele, a1 = reference/other allele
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
        out["P"] = np.where(neg_log_p >= 0, np.power(10.0, -np.minimum(neg_log_p, 308.0)), np.nan)
    else:
        out["P"] = pd.to_numeric(df[p_col], errors="coerce")

    out["EAF"] = pd.to_numeric(df[colmap["EAF"]], errors="coerce") if "EAF" in colmap else np.nan
    out["N"] = pd.to_numeric(df[colmap["N"]], errors="coerce") if "N" in colmap else float(default_n)
    out["INFO"] = pd.to_numeric(df[colmap["INFO"]], errors="coerce") if "INFO" in colmap else np.nan

    # Effect size / SE / Z derivation
    scale_note = "beta_se"
    if "SE" in colmap and ("BETA" in colmap or "OR" in colmap):
        out["SE"] = pd.to_numeric(df[colmap["SE"]], errors="coerce")
        if "BETA" in colmap:
            out["BETA"] = pd.to_numeric(df[colmap["BETA"]], errors="coerce")
        else:
            or_vals = pd.to_numeric(df[colmap["OR"]], errors="coerce")
            out["BETA"] = np.where(or_vals > 0, np.log(or_vals), np.nan)
            scale_note = "logOR_from_OR_assuming_logOR_SE"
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
        scale_note = "std_beta_se_reconstructed_from_Z_EAF_N"
    else:
        raise ValueError("GWAS file must contain (BETA/OR + SE) or (Z + EAF + N).")

    if "SNP" in colmap:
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

    # Preserve numerical underflow P == 0 when |Z| > 10 (e.g., extreme APOE hits)
    p_underflow = (out["P"] == 0.0) & (out["Z"].abs() > 10.0)
    n_p_underflow = int(p_underflow.sum())
    p_valid = ((out["P"] > 0.0) & (out["P"] <= 1.0)) | p_underflow

    # Filter INFO only when non-null
    info_valid = out["INFO"].isna() | (out["INFO"] >= info_min)

    valid = (
        out["SNP"].notna()
        & out["CHR"].between(1, 22)
        & out["BP"].notna()
        & out["BETA"].notna()
        & np.isfinite(out["BETA"])
        & (out["SE"] > 0)
        & np.isfinite(out["SE"])
        & np.isfinite(out["Z"])
        & p_valid
        & (out["N"] > 0)
        & out["A1"].isin(VALID_BASES)
        & out["A2"].isin(VALID_BASES)
        & (out["A1"] != out["A2"])
        & info_valid
    )
    out = out.loc[valid].copy()
    if out.empty:
        return out, out, {"n_p_underflow": n_p_underflow, "n_pz_discordant": 0, "scale_note": scale_note}

    # Replace P == 0 underflow with safe positive floor 1e-300 (preserves SNP for PLINK/MR while retaining exact Z)
    out["P_UNDERFLOW"] = (out["P"] == 0.0).astype(int)
    out.loc[out["P"] == 0.0, "P"] = 1e-300

    # MAF & strand-ambiguous palindromic filter (only when directional EAF is available)
    has_eaf = out["EAF"].notna() & (out["EAF"] > 0) & (out["EAF"] < 1)
    if has_eaf.any():
        eaf = out["EAF"].to_numpy()
        maf = np.minimum(eaf, 1.0 - eaf)
        keep_maf = (~has_eaf.to_numpy()) | (maf >= maf_min)
        is_pal = np.array([(a, b) in PALINDROMIC_PAIRS for a, b in zip(out["A1"], out["A2"])])
        in_band = has_eaf.to_numpy() & (eaf >= pal_band[0]) & (eaf <= pal_band[1])
        keep = keep_maf & ~(is_pal & in_band)
        out = out.loc[keep].copy()

    if out.empty:
        return out, out, {"n_p_underflow": n_p_underflow, "n_pz_discordant": 0, "scale_note": scale_note}

    # Wald P vs reported P diagnostic (do not overwrite reported P; allows SPA/LMM)
    p_wald = np.maximum(2.0 * norm.sf(np.abs(out["Z"].to_numpy(dtype=np.float64))), 1e-300)
    p_rep = np.maximum(out["P"].to_numpy(dtype=np.float64), 1e-300)
    n_pz_discordant = int((np.abs(np.log10(p_rep) - np.log10(p_wald)) > 1.0).sum())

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

    diag = {
        "n_p_underflow": n_p_underflow,
        "n_pz_discordant": n_pz_discordant,
        "scale_note": scale_note,
    }
    return full_df, no_apoe_df, diag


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
    col_prefix: str = "",
) -> dict:
    print(f"\n[Stage 0 QC v3.2] Loading {trait_name} ({build}) from {input_path}")
    sep = detect_delimiter(input_path)
    comp = "gzip" if is_gzip_file(input_path) else None
    header_df = pd.read_csv(input_path, sep=sep, compression=comp, nrows=5, low_memory=False)
    colmap = resolve_columns(list(header_df.columns), col_prefix=col_prefix)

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
    out_cols = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "Z", "P", "EAF", "N", "INFO", "P_UNDERFLOW"]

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
    total_p_underflow = 0
    total_pz_discordant = 0
    max_abs_z = 0.0
    scale_note = ""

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
            full_c, no_apoe_c, diag = clean_chunk(
                chunk, colmap, default_n, maf_min, info_min,
                palindromic_eaf_band, mhc_win, apoe_win,
            )
            total_p_underflow += diag["n_p_underflow"]
            total_pz_discordant += diag["n_pz_discordant"]
            scale_note = diag["scale_note"]
            if full_c.empty:
                continue

            # Deduplicate SNPs strictly in both full and noAPOE tracks
            full_c = full_c.drop_duplicates(subset=["SNP"], keep="first")
            is_new = ~full_c["SNP"].isin(seen_snps)
            full_c = full_c.loc[is_new]
            if full_c.empty:
                continue
            new_ids = set(full_c["SNP"].tolist())
            seen_snps.update(new_ids)

            no_apoe_c = no_apoe_c.drop_duplicates(subset=["SNP"], keep="first")
            no_apoe_c = no_apoe_c.loc[no_apoe_c["SNP"].isin(new_ids)]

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
        "needs_grch37_liftover_for_lava": build != "GRCh37",
        "has_info_col": "INFO" in colmap,
        "has_eaf_col": "EAF" in colmap,
        "effect_scale_note": scale_note,
        "raw_rows": raw_rows,
        "clean_full_rows": full_rows,
        "clean_noAPOE_rows": no_apoe_rows,
        "n_p_underflow_preserved": total_p_underflow,
        "p_z_discordant_frac": round(total_pz_discordant / max(full_rows, 1), 6),
        "lambda_gc_full": round(lambda_gc, 6),
        "mean_chi2_full": round(mean_chi2, 6),
        "n_gws_snps_full": n_gws_full,
        "n_gws_snps_noAPOE": n_gws_no_apoe,
        "max_abs_z_full": round(max_abs_z, 4),
        "full_path": str(full_path),
        "no_apoe_path": str(no_apoe_path),
    }

    summary_path = output_dir / f"{trait_name}_qc_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(
        f"  Raw: {raw_rows:,} -> Clean full: {full_rows:,} -> noAPOE: {no_apoe_rows:,}\n"
        f"  lambda_GC={lambda_gc:.4f} | mean_chi2={mean_chi2:.4f} | "
        f"P_underflow_saved={total_p_underflow} | P_Z_disc={summary['p_z_discordant_frac']:.4f} | "
        f"GWS(full/noAPOE)={n_gws_full:,}/{n_gws_no_apoe:,} | max|Z|={max_abs_z:.2f}"
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 0 streaming GWAS QC & harmonization (v3.2 audited).")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, default=Path("data/clean_gwas"))
    parser.add_argument("--trait", type=str, required=True)
    parser.add_argument("--build", choices=["GRCh37", "GRCh38"], default="GRCh37")
    parser.add_argument("--default-n", type=int, default=None)
    parser.add_argument("--maf-min", type=float, default=0.01)
    parser.add_argument("--info-min", type=float, default=0.80)
    parser.add_argument("--chunksize", type=int, default=1_000_000)
    parser.add_argument("--col-prefix", type=str, default="")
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
        col_prefix=args.col_prefix,
    )


if __name__ == "__main__":
    main()
