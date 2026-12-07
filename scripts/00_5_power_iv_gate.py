#!/usr/bin/env python3
"""
Stage 0.5 (v3.2 — Statistically Audited): Multi-Dimensional Go/No-Go Gate & MR Power/MDE Calculator

Implements all P0/P1 audit fixes:
  1. Separates orthogonal eligibility axes (QC_Status, UVMR_Exposure_Status, MVMR_Status,
     LDSC_Status, CAUSE_LHC_MR_Status, Outcome_Eligibility, Power_Status) instead of
     compressing everything into a single Go_NoGo_Route.
  2. Never claims PASS_MVMR from marginal F > 10: MVMR_Status stays PENDING_COND_F until
     actual block-wise Sanderson-Windmeijer conditional F CSV (Stage0_5_MVMR_Conditional_F.csv)
     is merged and verified (min_k F_cond > 10).
  3. Distinguishes PLINK execution failure (plink_status = 'ERROR') from genuine 0 IVs.
  4. Uses unrounded floating-point values for all threshold comparisons (formats only in Markdown).
  5. Correctly labels R2_approx = Z^2 / (Z^2 + N) and F_marginal_wald = Z^2 (descriptive only).
  6. Computes LDSC Attenuation Ratio AR = (I - 1) / (mean_chi2 - 1), flagging AR_UNSTABLE when
     mean_chi2 < 1.05.
  7. Computes formal statistical power / Minimum Detectable Effect (MDE_std for continuous
     outcomes; Min_Detectable_OR via Brion et al. 2013 mRnd approximation for binary AD
     outcomes) at 80% and 90% power under nominal (0.05) and Bonferroni-adjusted alpha.
"""

from __future__ import annotations

import argparse
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

# Reference outcomes for formal MDE / Min-OR power grid
POWER_OUTCOMES = [
    {"outcome": "AD_IGAP_Kunkle2019", "type": "binary", "N": 63926, "case_prop": 0.344},
    {"outcome": "AD_FinnGen_R12", "type": "binary", "N": 453733, "case_prop": 0.035},
    {"outcome": "AD_Bellenguez2022", "type": "binary", "N": 487511, "case_prop": 0.176},
    {"outcome": "CSF_ptau_Jansen2022", "type": "continuous", "N": 13116, "case_prop": np.nan},
    {"outcome": "DTI_ALPS_Mean_Huang2025", "type": "continuous", "N": 30353, "case_prop": np.nan},
    {"outcome": "CPV_BIG40", "type": "continuous", "N": 33224, "case_prop": np.nan},
]


def compute_basic_stats(tsv_path: Path) -> dict:
    df = pd.read_csv(tsv_path, sep="\t", usecols=["SNP", "Z", "P", "N"], low_memory=False)
    z = df["Z"].to_numpy(dtype=np.float64)
    p = df["P"].to_numpy(dtype=np.float64)
    chi2_vals = z * z
    rsid_frac = float(df["SNP"].astype(str).str.startswith("rs").mean())
    return {
        "n_snps": int(len(df)),
        "rsid_frac": rsid_frac,
        "median_n": float(np.nanmedian(df["N"].to_numpy(dtype=np.float64))),
        "lambda_gc": float(np.nanmedian(chi2_vals) / chi2.ppf(0.5, df=1)),
        "mean_chi2": float(np.nanmean(chi2_vals)),
        "n_snps_5e8": int((p < 5e-8).sum()),
        "n_snps_5e6": int((p < 5e-6).sum()),
        "max_abs_z": float(np.nanmax(np.abs(z))),
    }


def run_plink_clump(
    tsv_path: Path,
    plink_bin: str,
    bfile_prefix: Path,
    p_thresh: float = 5e-8,
    r2: float = 0.001,
    kb: int = 10000,
) -> dict:
    """Run PLINK 1.9 clumping with explicit error detection (never silently returns 0 on crash)."""
    df = pd.read_csv(tsv_path, sep="\t", usecols=["SNP", "Z", "P", "N"], low_memory=False)
    sub = df.loc[(df["P"] < p_thresh) & df["SNP"].astype(str).str.startswith("rs")].copy()
    if sub.empty:
        return {
            "plink_status": "OK_NO_HITS",
            "n_iv": 0,
            "mean_F_marginal": np.nan,
            "min_F_marginal": np.nan,
            "sum_R2_approx": 0.0,
        }

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        assoc_file = tmp / "assoc.tsv"
        out_prefix = tmp / "clump_out"
        sub[["SNP", "P"]].to_csv(assoc_file, sep="\t", index=False)

        cmd = [
            plink_bin,
            "--bfile", str(bfile_prefix),
            "--clump", str(assoc_file),
            "--clump-p1", str(p_thresh),
            "--clump-r2", str(r2),
            "--clump-kb", str(kb),
            "--clump-snp-field", "SNP",
            "--clump-field", "P",
            "--out", str(out_prefix),
        ]
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
        if proc.returncode != 0:
            return {
                "plink_status": f"ERROR_RC_{proc.returncode}",
                "n_iv": np.nan,
                "mean_F_marginal": np.nan,
                "min_F_marginal": np.nan,
                "sum_R2_approx": np.nan,
            }

        clumped_file = Path(f"{out_prefix}.clumped")
        if not clumped_file.exists():
            # PLINK exited 0 but matched 0 SNPs in reference panel
            return {
                "plink_status": "OK_ZERO_MATCH_IN_REF",
                "n_iv": 0,
                "mean_F_marginal": np.nan,
                "min_F_marginal": np.nan,
                "sum_R2_approx": 0.0,
            }

        clumped = pd.read_csv(clumped_file, sep=r"\s+")
        iv_snps = set(clumped["SNP"].astype(str))
        iv_df = sub.loc[sub["SNP"].astype(str).isin(iv_snps)]
        if iv_df.empty:
            return {
                "plink_status": "OK_ZERO_MATCH_IN_REF",
                "n_iv": 0,
                "mean_F_marginal": np.nan,
                "min_F_marginal": np.nan,
                "sum_R2_approx": 0.0,
            }

        z2 = (iv_df["Z"].to_numpy(dtype=np.float64)) ** 2
        n_arr = iv_df["N"].to_numpy(dtype=np.float64)
        # Approximate variance explained (linear approximation); F_marginal = Z^2 (Wald)
        r2_approx = z2 / (z2 + n_arr)
        return {
            "plink_status": "OK",
            "n_iv": int(len(iv_df)),
            "mean_F_marginal": float(np.mean(z2)),
            "min_F_marginal": float(np.min(z2)),
            "sum_R2_approx": float(np.sum(r2_approx)),
        }


def compute_mde_power_table(summary_rows: list[dict], alpha_bonf: float = 0.05 / 20.0) -> pd.DataFrame:
    """
    Compute Minimum Detectable Effect (MDE_std for continuous outcomes; Min_OR for binary AD
    via Brion et al. 2013 mRnd approximation) at 80% and 90% power.
    """
    z80 = norm.ppf(0.80)
    z90 = norm.ppf(0.90)
    z_nom = norm.ppf(1.0 - 0.05 / 2.0)
    z_adj = norm.ppf(1.0 - alpha_bonf / 2.0)

    out_rows = []
    for r in summary_rows:
        r2 = r.get("sum_R2_approx_5e8", np.nan)
        n_iv = r.get("n_iv_5e8", np.nan)
        if pd.isna(r2) or r2 <= 0 or pd.isna(n_iv) or n_iv < 1:
            continue

        for oc in POWER_OUTCOMES:
            ny = oc["N"]
            if oc["type"] == "continuous":
                mde80_nom = (z_nom + z80) / np.sqrt(ny * r2)
                mde90_nom = (z_nom + z90) / np.sqrt(ny * r2)
                mde80_adj = (z_adj + z80) / np.sqrt(ny * r2)
                out_rows.append({
                    "exposure": r["trait"],
                    "track": r["track"],
                    "n_iv_5e8": int(n_iv),
                    "sum_R2_approx": r2,
                    "outcome": oc["outcome"],
                    "outcome_type": "continuous",
                    "outcome_N": ny,
                    "MDE80_alpha005": mde80_nom,
                    "MDE90_alpha005": mde90_nom,
                    "MDE80_alphaBonf": mde80_adj,
                    "MinOR80_alpha005": np.nan,
                    "MinOR90_alpha005": np.nan,
                    "MinOR80_alphaBonf": np.nan,
                })
            else:
                k = oc["case_prop"]
                # Brion et al. 2013 (mRnd) log-OR MDE approximation: beta_logOR = (z_a + z_b) / sqrt(N * K * (1-K) * R2)
                denom = np.sqrt(ny * k * (1.0 - k) * r2)
                or80_nom = float(np.exp((z_nom + z80) / denom))
                or90_nom = float(np.exp((z_nom + z90) / denom))
                or80_adj = float(np.exp((z_adj + z80) / denom))
                out_rows.append({
                    "exposure": r["trait"],
                    "track": r["track"],
                    "n_iv_5e8": int(n_iv),
                    "sum_R2_approx": r2,
                    "outcome": oc["outcome"],
                    "outcome_type": "binary",
                    "outcome_N": ny,
                    "MDE80_alpha005": np.nan,
                    "MDE90_alpha005": np.nan,
                    "MDE80_alphaBonf": np.nan,
                    "MinOR80_alpha005": or80_nom,
                    "MinOR90_alpha005": or90_nom,
                    "MinOR80_alphaBonf": or80_adj,
                })
    return pd.DataFrame(out_rows)


def evaluate_statuses(rec: dict, cond_f_map: dict[str, str]) -> None:
    """Assign 7 orthogonal eligibility statuses using unrounded numeric comparisons."""
    # 1. QC_Status
    if rec["rsid_frac"] < 0.50:
        rec["QC_Status"] = "NEEDS_RSID_MAP"
    else:
        rec["QC_Status"] = "PASS"

    # 2. Outcome_Eligibility (independent of own IV count!)
    rec["Outcome_Eligibility"] = "ELIGIBLE" if rec["QC_Status"] == "PASS" else "NEEDS_RSID_MAP"

    # 3. UVMR_Exposure_Status
    ps = rec.get("plink_status_5e8", "NOT_RUN")
    n_iv = rec.get("n_iv_5e8", np.nan)
    if rec["QC_Status"] != "PASS":
        rec["UVMR_Exposure_Status"] = "BLOCKED_QC"
    elif str(ps).startswith("ERROR"):
        rec["UVMR_Exposure_Status"] = f"PLINK_{ps}"
    elif pd.notna(n_iv) and n_iv >= 10:
        rec["UVMR_Exposure_Status"] = "ELIGIBLE_STRONG_IV_COUNT"
    elif pd.notna(n_iv) and n_iv >= 3:
        rec["UVMR_Exposure_Status"] = "LOW_IV_EXPLORATORY_ONLY"
    else:
        rec["UVMR_Exposure_Status"] = "INSUFFICIENT_IV (<3)"

    # 4. LDSC_Status + Attenuation Ratio
    h2_z = rec.get("h2_z", np.nan)
    h2_se = rec.get("h2_se", np.nan)
    inter = rec.get("ldsc_intercept", np.nan)
    mchi2 = rec.get("mean_chi2", np.nan)
    if pd.notna(inter) and pd.notna(mchi2) and mchi2 >= 1.05:
        rec["ldsc_attenuation_ratio"] = (inter - 1.0) / (mchi2 - 1.0)
    else:
        rec["ldsc_attenuation_ratio"] = np.nan

    if pd.isna(h2_z):
        rec["LDSC_Status"] = "PENDING"
    elif pd.isna(h2_se) or h2_se <= 0:
        rec["LDSC_Status"] = "ERROR_INVALID_SE"
    elif h2_z >= 4.0:
        rec["LDSC_Status"] = "PASS (h2_z>=4)"
    else:
        rec["LDSC_Status"] = "LOW_POWER (h2_z<4)"

    # 5. CAUSE_LHC_MR_Status (polygenic whole-genome methods; valid even when n_iv < 10)
    if rec["QC_Status"] != "PASS":
        rec["CAUSE_LHC_MR_Status"] = "BLOCKED_QC"
    elif rec["LDSC_Status"] == "PASS (h2_z>=4)":
        rec["CAUSE_LHC_MR_Status"] = "ELIGIBLE"
    elif rec["LDSC_Status"] == "PENDING":
        rec["CAUSE_LHC_MR_Status"] = "PENDING_LDSC"
    else:
        rec["CAUSE_LHC_MR_Status"] = "LOW_POLYGENIC_SIGNAL"

    # 6. MVMR_Status (NEVER inferred from marginal F; strictly driven by Sanderson-Windmeijer F_cond)
    key = f"{rec['trait']}|{rec['track']}"
    rec["MVMR_Status"] = cond_f_map.get(key, "PENDING_COND_F")

    # 7. Power_Status (flags whether R2_approx can detect OR <= 1.25 at 80% power in IGAP N=63,926)
    r2 = rec.get("sum_R2_approx_5e8", np.nan)
    if pd.isna(r2) or r2 <= 0:
        rec["Power_Status"] = "NO_IV_R2"
    else:
        # Check MinOR80 in IGAP (N=63926, K=0.344) at alpha=0.05
        min_or_igap = float(np.exp((norm.ppf(0.975) + norm.ppf(0.80)) / np.sqrt(63926 * 0.344 * 0.656 * r2)))
        if min_or_igap <= 1.25:
            rec["Power_Status"] = f"ADEQUATE (IGAP_MinOR80={min_or_igap:.2f})"
        elif min_or_igap <= 1.50:
            rec["Power_Status"] = f"MODERATE (IGAP_MinOR80={min_or_igap:.2f})"
        else:
            rec["Power_Status"] = f"UNDERPOWERED (IGAP_MinOR80={min_or_igap:.2f})"


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 0.5 Audited Go/No-Go Gate & MDE Power Analysis (v3.2).")
    parser.add_argument("--clean-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--plink", type=str, default=None)
    parser.add_argument("--bfile", type=Path, default=None)
    parser.add_argument("--ldsc-csv", type=Path, default=None)
    parser.add_argument("--cond-f-csv", type=Path, default=None, help="Stage 0.5C MVMR Sanderson-Windmeijer F_cond CSV")
    args = parser.parse_args()

    files = sorted(args.clean_dir.glob("*_clean_*.tsv.gz"))
    if not files:
        raise FileNotFoundError(f"No *_clean_*.tsv.gz files found in {args.clean_dir}")

    ldsc_map: dict[tuple[str, str], dict] = {}
    if args.ldsc_csv and args.ldsc_csv.exists():
        ldsc_df = pd.read_csv(args.ldsc_csv)
        for _, r in ldsc_df.iterrows():
            ldsc_map[(str(r["trait"]), str(r["track"]))] = {
                "h2_obs": float(r["h2_obs"]) if pd.notna(r.get("h2_obs")) else np.nan,
                "h2_liab": float(r["h2_liab"]) if pd.notna(r.get("h2_liab")) else np.nan,
                "h2_se": float(r["h2_se"]) if pd.notna(r.get("h2_se")) else np.nan,
                "h2_z": float(r["h2_z"]) if pd.notna(r.get("h2_z")) else np.nan,
                "ldsc_intercept": float(r["ldsc_intercept"]) if pd.notna(r.get("ldsc_intercept")) else np.nan,
            }

    cond_f_map: dict[str, str] = {}
    if args.cond_f_csv and args.cond_f_csv.exists():
        cf_df = pd.read_csv(args.cond_f_csv)
        for (tr, trk), grp in cf_df.groupby(["exposure", "track"]):
            parts = [f"{row['model']}:{row['status']}(Fcond={row['F_cond']:.1f})" for _, row in grp.iterrows()]
            cond_f_map[f"{tr}|{trk}"] = "; ".join(parts)

    rows: list[dict] = []
    for fpath in files:
        stem = fpath.name.replace(".tsv.gz", "")
        if stem.endswith("_clean_full"):
            trait, track = stem[:-11], "full"
        elif stem.endswith("_clean_noAPOE"):
            trait, track = stem[:-13], "noAPOE"
        else:
            trait, track = stem, "unknown"

        print(f"[Stage 0.5 v3.2] Auditing {trait} ({track})...")
        rec = {"trait": trait, "track": track}
        rec.update(compute_basic_stats(fpath))

        if args.plink and args.bfile and rec["rsid_frac"] >= 0.50:
            c8 = run_plink_clump(fpath, args.plink, args.bfile, p_thresh=5e-8)
            rec["plink_status_5e8"] = c8["plink_status"]
            rec["n_iv_5e8"] = c8["n_iv"]
            rec["mean_F_marginal_5e8"] = c8["mean_F_marginal"]
            rec["min_F_marginal_5e8"] = c8["min_F_marginal"]
            rec["sum_R2_approx_5e8"] = c8["sum_R2_approx"]
        else:
            rec["plink_status_5e8"] = "SKIPPED_LOW_RSID" if rec["rsid_frac"] < 0.50 else "NOT_RUN"
            rec["n_iv_5e8"] = np.nan
            rec["mean_F_marginal_5e8"] = np.nan
            rec["min_F_marginal_5e8"] = np.nan
            rec["sum_R2_approx_5e8"] = np.nan

        if (trait, track) in ldsc_map:
            rec.update(ldsc_map[(trait, track)])

        evaluate_statuses(rec, cond_f_map)
        rows.append(rec)

    res_df = pd.DataFrame(rows)
    mde_df = compute_mde_power_table(rows)

    args.outdir.mkdir(parents=True, exist_ok=True)
    csv_path = args.outdir / "Stage0_5_GoNoGo_Summary.csv"
    mde_path = args.outdir / "Stage0_5_Power_MDE_Matrix.csv"
    md_path = args.outdir / "Stage0_5_GoNoGo_Report.md"

    # Save unrounded full-precision numeric tables
    res_df.to_csv(csv_path, index=False)
    mde_df.to_csv(mde_path, index=False)

    # Format only for human-readable Markdown report
    disp = res_df.copy()
    for col in disp.select_dtypes(include=[np.floating]).columns:
        disp[col] = disp[col].map(lambda x: f"{x:.4f}" if pd.notna(x) else "NA")

    md_lines = [
        "# Stage 0.5 Audited Go/No-Go Eligibility & Power Report (v3.2)",
        "",
        disp.to_markdown(index=False),
        "",
        "## Methodological Notes",
        "- `R2_approx` = sum of `Z^2 / (Z^2 + N)` across independent GWS IVs (linear approximation; not exact across binary/LMM/meta schemas).",
        "- `F_marginal_5e8` = Wald `Z^2` (descriptive only; all GWS SNPs at `P < 5e-8` automatically have `Z^2 > 29.72`).",
        "- `MVMR_Status` is **never** assigned from marginal F; it requires block-wise Sanderson-Windmeijer `F_cond > 10` (`Stage0_5_MVMR_Conditional_F.csv`).",
        "- `Outcome_Eligibility` is evaluated independently of a trait's own IV count.",
        "- Full Exposure x Outcome MDE (continuous) & Min-OR (binary AD, Brion 2013 mRnd) at 80%/90% power are saved in `Stage0_5_Power_MDE_Matrix.csv`.",
    ]
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"\n[Stage 0.5 v3.2] Saved:\n  - {csv_path}\n  - {mde_path}\n  - {md_path}")


if __name__ == "__main__":
    main()
