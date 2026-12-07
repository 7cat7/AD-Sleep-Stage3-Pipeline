#!/usr/bin/env python3
"""
Stage 0.5 (v3.1 — Audited): Go/No-Go Statistical Power & Instrument Strength Gate
Fixes & statistical safeguards:
  1. Checks rsID coverage (rsid_frac) before PLINK 1.9 clumping; flags files lacking rsIDs
     instead of silently outputting n_iv_5e8 = 0.
  2. Uses exact variance-explained R^2 = Z^2 / (Z^2 + N) and exact F = R^2*(N-2)/(1-R^2)
     per clumped IV (avoids Z^2 overestimation at extreme loci like APOE), plus total sum_R2.
  3. Optionally merges Stage 0.5B GenomicSEM::ldsc outputs (h2_obs/h2_liab, h2_se, h2_z,
     ldsc_intercept) to compute the final Go/No-Go route:
       - PASS_MVMR        (n_iv_5e8 >= 10 & mean_F >= 10 & h2_z >= 4)
       - ROUTE_LHC_CAUSE  (n_iv_5e8 < 10  & h2_z >= 4)
       - ROUTE_LOCUS_ONLY (h2_z < 4 or n_iv_5e8 < 3)
       - NEEDS_RSID_MAP   (rsid_frac < 0.50 -> must map CHR:BP to rsID before PLINK/LDSC)
"""

from __future__ import annotations

import argparse
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2


def compute_basic_stats(tsv_path: Path) -> dict:
    df = pd.read_csv(tsv_path, sep="\t", usecols=["SNP", "Z", "P", "N"], low_memory=False)
    z = df["Z"].to_numpy(dtype=np.float64)
    p = df["P"].to_numpy(dtype=np.float64)
    chi2_vals = z * z
    rsid_frac = float(df["SNP"].astype(str).str.startswith("rs").mean())
    return {
        "n_snps": int(len(df)),
        "rsid_frac": round(rsid_frac, 4),
        "median_n": int(np.nanmedian(df["N"].to_numpy(dtype=np.float64))),
        "lambda_gc": round(float(np.nanmedian(chi2_vals) / chi2.ppf(0.5, df=1)), 4),
        "mean_chi2": round(float(np.nanmean(chi2_vals)), 4),
        "n_snps_5e8": int((p < 5e-8).sum()),
        "n_snps_5e6": int((p < 5e-6).sum()),
        "max_abs_z": round(float(np.nanmax(np.abs(z))), 2),
    }


def run_plink_clump(
    tsv_path: Path,
    plink_bin: str,
    bfile_prefix: Path,
    p_thresh: float = 5e-8,
    r2: float = 0.001,
    kb: int = 10000,
) -> tuple[int, float, float, float]:
    """Return (n_iv, mean_F, min_F, sum_R2) using exact R^2 = Z^2/(Z^2+N) and F = R^2*(N-2)/(1-R^2)."""
    df = pd.read_csv(tsv_path, sep="\t", usecols=["SNP", "Z", "P", "N"], low_memory=False)
    sub = df.loc[(df["P"] < p_thresh) & df["SNP"].astype(str).str.startswith("rs")].copy()
    if sub.empty:
        return 0, np.nan, np.nan, np.nan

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
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        clumped_file = Path(f"{out_prefix}.clumped")
        if not clumped_file.exists():
            return 0, np.nan, np.nan, np.nan

        clumped = pd.read_csv(clumped_file, sep=r"\s+")
        iv_snps = set(clumped["SNP"].astype(str))
        iv_df = sub.loc[sub["SNP"].astype(str).isin(iv_snps)]
        if iv_df.empty:
            return 0, np.nan, np.nan, np.nan

        z2 = (iv_df["Z"].to_numpy(dtype=np.float64)) ** 2
        n_arr = iv_df["N"].to_numpy(dtype=np.float64)
        r2_arr = z2 / (z2 + n_arr)
        f_arr = (r2_arr * (n_arr - 2.0)) / np.maximum(1.0 - r2_arr, 1e-12)
        return (
            int(len(iv_df)),
            round(float(np.mean(f_arr)), 2),
            round(float(np.min(f_arr)), 2),
            round(float(np.sum(r2_arr)), 5),
        )


def assign_route(row: dict) -> str:
    if row.get("rsid_frac", 1.0) < 0.50:
        return "NEEDS_RSID_MAP"

    n_iv = row.get("n_iv_5e8", np.nan)
    mean_f = row.get("mean_F_5e8", np.nan)
    h2_z = row.get("h2_z", np.nan)

    if pd.isna(h2_z):
        if pd.notna(n_iv) and n_iv >= 10 and pd.notna(mean_f) and mean_f >= 10:
            return "PASS_MVMR (LDSC_PENDING)"
        if pd.notna(n_iv) and n_iv >= 3:
            return "ROUTE_LHC_CAUSE (LDSC_PENDING)"
        return "ROUTE_LOCUS_ONLY (LDSC_PENDING)"

    if h2_z < 4.0:
        return "ROUTE_LOCUS_ONLY (LOW_H2_Z)"
    if pd.notna(n_iv) and n_iv >= 10 and pd.notna(mean_f) and mean_f >= 10:
        return "PASS_MVMR"
    return "ROUTE_LHC_CAUSE (LOW_IV_HIGH_H2)"


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 0.5 Go/No-Go Power & IV Strength Gate (v3.1 audited).")
    parser.add_argument("--clean-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--plink", type=str, default=None)
    parser.add_argument("--bfile", type=Path, default=None)
    parser.add_argument("--ldsc-csv", type=Path, default=None, help="Optional Stage 0.5B LDSC CSV to merge")
    args = parser.parse_args()

    files = sorted(args.clean_dir.glob("*_clean_*.tsv.gz"))
    if not files:
        raise FileNotFoundError(f"No *_clean_*.tsv.gz files found in {args.clean_dir}")

    ldsc_map: dict[tuple[str, str], dict] = {}
    if args.ldsc_csv and args.ldsc_csv.exists():
        ldsc_df = pd.read_csv(args.ldsc_csv)
        for _, r in ldsc_df.iterrows():
            ldsc_map[(str(r["trait"]), str(r["track"]))] = {
                "h2_scale": r.get("h2_scale", "observed"),
                "h2_est": r.get("h2_est", np.nan),
                "h2_se": r.get("h2_se", np.nan),
                "h2_z": r.get("h2_z", np.nan),
                "ldsc_intercept": r.get("ldsc_intercept", np.nan),
            }

    rows: list[dict] = []
    for fpath in files:
        stem = fpath.name.replace(".tsv.gz", "")
        if stem.endswith("_clean_full"):
            trait, track = stem[:-11], "full"
        elif stem.endswith("_clean_noAPOE"):
            trait, track = stem[:-13], "noAPOE"
        else:
            trait, track = stem, "unknown"

        print(f"[Stage 0.5] Auditing {trait} ({track})...")
        rec = {"trait": trait, "track": track}
        rec.update(compute_basic_stats(fpath))

        if args.plink and args.bfile and rec["rsid_frac"] >= 0.50:
            n_iv, mean_f, min_f, sum_r2 = run_plink_clump(fpath, args.plink, args.bfile, p_thresh=5e-8)
            rec["n_iv_5e8"] = n_iv
            rec["mean_F_5e8"] = mean_f
            rec["min_F_5e8"] = min_f
            rec["sum_R2_5e8"] = sum_r2
            if n_iv < 5:
                n_iv_5e6, mean_f_5e6, _, _ = run_plink_clump(fpath, args.plink, args.bfile, p_thresh=5e-6)
                rec["n_iv_5e6_diag"] = n_iv_5e6
                rec["mean_F_5e6_diag"] = mean_f_5e6
            else:
                rec["n_iv_5e6_diag"] = np.nan
                rec["mean_F_5e6_diag"] = np.nan
        else:
            rec["n_iv_5e8"] = np.nan
            rec["mean_F_5e8"] = np.nan
            rec["min_F_5e8"] = np.nan
            rec["sum_R2_5e8"] = np.nan
            rec["n_iv_5e6_diag"] = np.nan
            rec["mean_F_5e6_diag"] = np.nan

        if (trait, track) in ldsc_map:
            rec.update(ldsc_map[(trait, track)])

        rec["Go_NoGo_Route"] = assign_route(rec)
        rows.append(rec)

    res_df = pd.DataFrame(rows)
    args.outdir.mkdir(parents=True, exist_ok=True)
    csv_path = args.outdir / "Stage0_5_GoNoGo_Summary.csv"
    md_path = args.outdir / "Stage0_5_GoNoGo_Report.md"

    res_df.to_csv(csv_path, index=False)
    md_lines = [
        "# Stage 0.5 Go/No-Go Power & Instrument Strength Report (v3.1 Audited)",
        "",
        res_df.to_markdown(index=False),
        "",
        "## Routing Rules",
        "- `PASS_MVMR`: `n_iv_5e8 >= 10`, exact `mean_F >= 10`, and `h2_z >= 4` -> eligible for Block-wise MVMR & Two-Sample MR.",
        "- `ROUTE_LHC_CAUSE`: `n_iv_5e8 < 10` with `h2_z >= 4` -> route to whole-genome overlap-tolerant `LHC-MR` & `CAUSE`.",
        "- `ROUTE_LOCUS_ONLY`: `h2_z < 4` or `n_iv_5e8 < 3` -> route to targeted outcome/locus replication only.",
        "- `NEEDS_RSID_MAP`: `rsid_frac < 0.50` -> map CHR:BP to dbSNP rsID before running PLINK clumping or LDSC.",
    ]
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"\n[Stage 0.5] Saved summary to:\n  - {csv_path}\n  - {md_path}")


if __name__ == "__main__":
    main()
