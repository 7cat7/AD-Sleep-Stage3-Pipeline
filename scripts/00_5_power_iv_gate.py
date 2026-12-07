#!/usr/bin/env python3
"""
Stage 0.5 (v3.1): Go/No-Go Statistical Power & Instrument Strength Gate
Evaluates every harmonized GWAS in clean_gwas/ (full & noAPOE) before Stages 1-5:
  1. Genome-wide inflation (lambda_GC, mean chi2) and SNP counts at P<5e-8 & P<5e-6.
  2. Strict LD clumping via PLINK 1.9 (r2 < 0.001, 10 Mb) -> independent IV count,
     mean F-statistic, and min F-statistic (F = Z^2).
  3. Optional univariate LDSC heritability (h2_obs, h2_se, h2_z, intercept).
  4. Automated v3.1 routing decision:
       - PASS_MVMR        (n_iv_5e8 >= 10 & mean_F >= 10 & h2_z >= 4)
       - ROUTE_LHC_CAUSE  (n_iv_5e8 < 10  & h2_z >= 4 -> polygenic overlap-tolerant MR)
       - ROUTE_LOCUS_ONLY (h2_z < 4 or n_iv_5e8 < 3  -> targeted locus/outcome check)
"""

from __future__ import annotations

import argparse
import re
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
    return {
        "n_snps": int(len(df)),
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
) -> tuple[int, float, float]:
    """Return (n_iv, mean_F, min_F) from PLINK 1.9 clumping."""
    df = pd.read_csv(tsv_path, sep="\t", usecols=["SNP", "Z", "P"], low_memory=False)
    sub = df.loc[df["P"] < p_thresh].copy()
    if sub.empty:
        return 0, np.nan, np.nan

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
            return 0, np.nan, np.nan

        clumped = pd.read_csv(clumped_file, sep=r"\s+")
        iv_snps = set(clumped["SNP"].astype(str))
        iv_df = sub.loc[sub["SNP"].astype(str).isin(iv_snps)]
        if iv_df.empty:
            return 0, np.nan, np.nan
        f_vals = (iv_df["Z"].to_numpy(dtype=np.float64)) ** 2
        return int(len(iv_df)), round(float(np.mean(f_vals)), 2), round(float(np.min(f_vals)), 2)


def run_ldsc_h2(
    tsv_path: Path,
    ldsc_dir: Path,
    ref_ld_chr: Path,
    hm3_snplist: Path,
    python_bin: str = "python",
) -> dict:
    """Run munge_sumstats.py + ldsc.py --h2 and parse h2_obs, h2_se, h2_z, intercept."""
    res = {"h2_obs": np.nan, "h2_se": np.nan, "h2_z": np.nan, "ldsc_intercept": np.nan}
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        munged_prefix = tmp / "munged"
        h2_prefix = tmp / "h2_out"

        munge_cmd = [
            python_bin, str(ldsc_dir / "munge_sumstats.py"),
            "--sumstats", str(tsv_path),
            "--snp", "SNP", "--a1", "A1", "--a2", "A2",
            "--signed-sumstats", "Z,0", "--p", "P", "--N-col", "N",
            "--merge-alleles", str(hm3_snplist),
            "--out", str(munged_prefix),
        ]
        subprocess.run(munge_cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        munged_file = Path(f"{munged_prefix}.sumstats.gz")
        if not munged_file.exists():
            return res

        ldsc_cmd = [
            python_bin, str(ldsc_dir / "ldsc.py"),
            "--h2", str(munged_file),
            "--ref-ld-chr", str(ref_ld_chr),
            "--w-ld-chr", str(ref_ld_chr),
            "--out", str(h2_prefix),
        ]
        subprocess.run(ldsc_cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        log_file = Path(f"{h2_prefix}.log")
        if not log_file.exists():
            return res

        text = log_file.read_text(encoding="utf-8", errors="replace")
        m_h2 = re.search(r"Total Observed scale h2:\s*([-\d\.eE]+)\s*\(([\d\.eE]+)\)", text)
        m_int = re.search(r"Intercept:\s*([-\d\.eE]+)\s*\(([\d\.eE]+)\)", text)
        if m_h2:
            h2_val, h2_se = float(m_h2.group(1)), float(m_h2.group(2))
            res["h2_obs"] = round(h2_val, 4)
            res["h2_se"] = round(h2_se, 4)
            res["h2_z"] = round(h2_val / h2_se, 2) if h2_se > 0 else np.nan
        if m_int:
            res["ldsc_intercept"] = round(float(m_int.group(1)), 4)
    return res


def assign_route(row: dict) -> str:
    n_iv = row.get("n_iv_5e8", np.nan)
    mean_f = row.get("mean_F_5e8", np.nan)
    h2_z = row.get("h2_z", np.nan)

    # If LDSC was not run, route by IV strength alone
    if pd.isna(h2_z):
        if pd.notna(n_iv) and n_iv >= 10 and pd.notna(mean_f) and mean_f >= 10:
            return "PASS_MVMR (LDSC_PENDING)"
        if pd.notna(n_iv) and n_iv >= 3:
            return "ROUTE_LHC_CAUSE (LOW_IV)"
        return "ROUTE_LOCUS_ONLY"

    if h2_z < 4.0:
        return "ROUTE_LOCUS_ONLY (LOW_H2_Z)"
    if pd.notna(n_iv) and n_iv >= 10 and pd.notna(mean_f) and mean_f >= 10:
        return "PASS_MVMR"
    return "ROUTE_LHC_CAUSE (LOW_IV_HIGH_H2)"


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 0.5 Go/No-Go Power & IV Strength Gate (v3.1).")
    parser.add_argument("--clean-dir", type=Path, required=True, help="Directory with *_clean_*.tsv.gz")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory for Go/No-Go summary")
    parser.add_argument("--plink", type=str, default=None, help="Path to plink 1.9 binary")
    parser.add_argument("--bfile", type=Path, default=None, help="1000G EUR PLINK prefix for LD clumping")
    parser.add_argument("--ldsc-dir", type=Path, default=None, help="Cloned ldsc repo directory")
    parser.add_argument("--ref-ld-chr", type=Path, default=None, help="Prefix to eur_w_ld_chr/ (trailing slash)")
    parser.add_argument("--hm3-snplist", type=Path, default=None, help="Path to w_hm3.snplist")
    parser.add_argument("--ldsc-python", type=str, default="python", help="Python executable for ldsc")
    args = parser.parse_args()

    files = sorted(args.clean_dir.glob("*_clean_*.tsv.gz"))
    if not files:
        raise FileNotFoundError(f"No *_clean_*.tsv.gz files found in {args.clean_dir}")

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

        if args.plink and args.bfile:
            n_iv, mean_f, min_f = run_plink_clump(fpath, args.plink, args.bfile, p_thresh=5e-8)
            rec["n_iv_5e8"] = n_iv
            rec["mean_F_5e8"] = mean_f
            rec["min_F_5e8"] = min_f
            if n_iv < 5:
                n_iv_5e6, mean_f_5e6, _ = run_plink_clump(fpath, args.plink, args.bfile, p_thresh=5e-6)
                rec["n_iv_5e6_diag"] = n_iv_5e6
                rec["mean_F_5e6_diag"] = mean_f_5e6
            else:
                rec["n_iv_5e6_diag"] = np.nan
                rec["mean_F_5e6_diag"] = np.nan

        if args.ldsc_dir and args.ref_ld_chr and args.hm3_snplist:
            rec.update(run_ldsc_h2(fpath, args.ldsc_dir, args.ref_ld_chr, args.hm3_snplist, args.ldsc_python))

        rec["Go_NoGo_Route"] = assign_route(rec)
        rows.append(rec)

    res_df = pd.DataFrame(rows)
    args.outdir.mkdir(parents=True, exist_ok=True)
    csv_path = args.outdir / "Stage0_5_GoNoGo_Summary.csv"
    md_path = args.outdir / "Stage0_5_GoNoGo_Report.md"

    res_df.to_csv(csv_path, index=False)
    md_lines = [
        "# Stage 0.5 Go/No-Go Power & Instrument Strength Report (v3.1)",
        "",
        res_df.to_markdown(index=False),
        "",
        "## Routing Rules",
        "- `PASS_MVMR`: `n_iv_5e8 >= 10`, `mean_F >= 10`, and `h2_z >= 4` -> eligible for Block-wise MVMR & Two-Sample MR.",
        "- `ROUTE_LHC_CAUSE`: `n_iv_5e8 < 10` with `h2_z >= 4` -> route to whole-genome overlap-tolerant `LHC-MR` & `CAUSE` (do not force into high-dimensional MVMR).",
        "- `ROUTE_LOCUS_ONLY`: `h2_z < 4` or `n_iv_5e8 < 3` -> route to targeted outcome/locus replication only.",
    ]
    md_path.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"\n[Stage 0.5] Saved summary to:\n  - {csv_path}\n  - {md_path}")


if __name__ == "__main__":
    main()
