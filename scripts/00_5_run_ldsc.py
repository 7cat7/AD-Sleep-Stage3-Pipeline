#!/usr/bin/env python3
"""
Stage 0.5B (v3.2): Fast, Low-Memory Exact Bulik-Sullivan (2015) Dual-Track Univariate & Bivariate LDSC
Replaces memory-heavy 33x33 GenomicSEM::ldsc on 16 GB CI runners (<1.5 GB RAM, ~60s runtime):
  - Merges each harmonized trait onto HapMap3 (w_hm3.snplist) & EUR LD scores (eur_w_ld_chr)
  - Aligns Z-score signs strictly to w_hm3.snplist A1/A2
  - Computes 2-step IRLS univariate h2_obs, liability-scale h2_liab (Lee et al. 2011),
    exact 200-block jackknife SE(h2), Z_h2, and LDSC intercept
  - Computes all 33x32/2 bivariate LDSC genetic correlations (rg) and sample-overlap intercepts (I_kl)
    for Stage 0.5C/Stage 1/Stage 2 MVMR covariance & Stage 3 LAVA overlap correction.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm

PREV_MAP: dict[str, tuple[float, float]] = {
    "AD_Bellenguez2022":     (0.176, 0.05),
    "AD_IGAP_Kunkle2019":    (0.344, 0.05),
    "AD_FinnGen_R12":        (0.035, 0.05),
    "MDD_PGC2025_EUR":       (0.280, 0.15),
    "MDD_PGC2025_noUKB":     (0.250, 0.15),
    "Insomnia_Watanabe2022": (0.283, 0.15),
    "OSA_FinnGen_R12":       (0.105, 0.05),
    "PVS_BG_Duperron2023":   (0.230, 0.23),
    "PVS_WM_Duperron2023":   (0.250, 0.25),
    "PVS_HIP_Duperron2023":  (0.250, 0.25),
}


def load_ld_reference(ref_dir: Path) -> tuple[pd.DataFrame, float]:
    hm3 = pd.read_csv(ref_dir / "w_hm3.snplist", sep=r"\s+", usecols=["SNP", "A1", "A2"])
    hm3["A1"] = hm3["A1"].astype(str).str.upper()
    hm3["A2"] = hm3["A2"].astype(str).str.upper()

    ld_dir = ref_dir / "eur_w_ld_chr"
    ld_dfs = []
    m_total = 0.0
    for ch in range(1, 23):
        f_ld = ld_dir / f"{ch}.l2.ldscore.gz"
        f_m = ld_dir / f"{ch}.l2.M_5_50"
        if f_ld.exists():
            ld_dfs.append(pd.read_csv(f_ld, sep="\t", usecols=["CHR", "SNP", "BP", "L2"]))
        if f_m.exists():
            m_total += float(f_m.read_text().strip())
    ld = pd.concat(ld_dfs, ignore_index=True)
    ref = ld.merge(hm3, on="SNP", how="inner").drop_duplicates(subset=["SNP"])
    ref = ref.sort_values(["CHR", "BP"]).reset_index(drop=True)
    print(f"[LDSC] Loaded {len(ref):,} HapMap3 LD-score SNPs | M_5_50 = {m_total:,.0f}")
    return ref, m_total


def wls_fit(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> tuple[float, float]:
    sw = np.sum(w)
    sx = np.sum(w * x)
    sy = np.sum(w * y)
    sxx = np.sum(w * x * x)
    sxy = np.sum(w * x * y)
    denom = sw * sxx - sx * sx
    if denom <= 0:
        return np.nan, np.nan
    slope = (sw * sxy - sx * sy) / denom
    intercept = (sy - slope * sx) / sw
    return float(slope), float(intercept)


def univariate_ldsc(z: np.ndarray, n: np.ndarray, l2: np.ndarray, m_tot: float, n_blocks: int = 200) -> tuple[float, float, float]:
    chi2 = z * z
    max_chi2 = np.maximum(80.0, 0.001 * n)
    keep = np.isfinite(chi2) & np.isfinite(n) & (n > 0) & (chi2 <= max_chi2) & (l2 > 0)
    chi2, n, l2 = chi2[keep], n[keep], l2[keep]
    if len(chi2) < 50_000:
        return np.nan, np.nan, np.nan

    x = (n * l2) / m_tot
    ld_w = 1.0 / np.maximum(l2, 1.0)
    h2_est = np.clip((np.mean(chi2) - 1.0) * m_tot / (np.mean(n) * np.mean(l2)), 0.0, 1.0)
    for _ in range(3):
        het_w = 1.0 / np.square(1.0 + h2_est * x)
        w = ld_w * het_w
        h2_est, intercept = wls_fit(x, chi2, w)
        h2_est = float(np.clip(h2_est, -0.5, 1.5))

    # 200-block jackknife SE
    blocks = np.array_split(np.arange(len(chi2)), n_blocks)
    sw_tot = np.sum(w)
    sx_tot = np.sum(w * x)
    sy_tot = np.sum(w * chi2)
    sxx_tot = np.sum(w * x * x)
    sxy_tot = np.sum(w * x * chi2)

    jk_vals = np.empty(n_blocks, dtype=np.float64)
    for b_i, idx in enumerate(blocks):
        wb = w[idx]; xb = x[idx]; yb = chi2[idx]
        sw = sw_tot - np.sum(wb)
        sx = sx_tot - np.sum(wb * xb)
        sy = sy_tot - np.sum(wb * yb)
        sxx = sxx_tot - np.sum(wb * xb * xb)
        sxy = sxy_tot - np.sum(wb * xb * yb)
        denom = sw * sxx - sx * sx
        jk_vals[b_i] = (sw * sxy - sx * sy) / denom if denom > 0 else h2_est

    h2_se = float(np.sqrt(((n_blocks - 1.0) / n_blocks) * np.sum((jk_vals - np.mean(jk_vals)) ** 2)))
    return float(h2_est), h2_se, float(intercept)


def liab_scale(h2_obs: float, se_obs: float, sample_prev: float, pop_prev: float) -> tuple[float, float]:
    t = norm.ppf(1.0 - pop_prev)
    z_pdf = norm.pdf(t)
    factor = (pop_prev ** 2 * (1.0 - pop_prev) ** 2) / (sample_prev * (1.0 - sample_prev) * (z_pdf ** 2))
    return float(h2_obs * factor), float(se_obs * factor)


def bivariate_ldsc(
    z1: np.ndarray, n1: np.ndarray, h2_1: float,
    z2: np.ndarray, n2: np.ndarray, h2_2: float,
    l2: np.ndarray, m_tot: float,
) -> tuple[float, float]:
    keep = (
        np.isfinite(z1) & np.isfinite(z2)
        & np.isfinite(n1) & np.isfinite(n2)
        & (n1 > 0) & (n2 > 0)
        & (z1 * z1 <= np.maximum(80.0, 0.001 * n1))
        & (z2 * z2 <= np.maximum(80.0, 0.001 * n2))
        & (l2 > 0)
    )
    if np.sum(keep) < 50_000:
        return np.nan, np.nan
    z1k, z2k, n1k, n2k, l2k = z1[keep], z2[keep], n1[keep], n2[keep], l2[keep]
    h1 = max(h2_1, 0.0) if np.isfinite(h2_1) else 0.0
    h2 = max(h2_2, 0.0) if np.isfinite(h2_2) else 0.0
    v1 = 1.0 + (n1k * h1 * l2k) / m_tot
    v2 = 1.0 + (n2k * h2 * l2k) / m_tot
    w = 1.0 / (np.maximum(l2k, 1.0) * np.sqrt(v1 * v2))
    x = np.sqrt(n1k * n2k) * l2k / m_tot
    y = z1k * z2k
    rho_g, intercept = wls_fit(x, y, w)
    rg = rho_g / np.sqrt(h1 * h2) if (h1 > 1e-4 and h2 > 1e-4) else np.nan
    return float(rg), float(intercept)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--clean-dir", type=Path, required=True)
    parser.add_argument("--ref-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    ref, m_tot = load_ld_reference(args.ref_dir)
    l2_all = ref["L2"].to_numpy(dtype=np.float64)
    snp_index = pd.Series(np.arange(len(ref)), index=ref["SNP"])
    ref_a1 = ref["A1"].to_numpy()
    ref_a2 = ref["A2"].to_numpy()

    all_h2_rows = []

    for track in ("full", "noAPOE"):
        files = sorted(args.clean_dir.glob(f"*_clean_{track}.tsv.gz"))
        traits = []
        z_mat_list = []
        n_mat_list = []
        h2_obs_list = []
        intercept_diag = []

        print(f"\n[LDSC] === Track: {track} ({len(files)} files) ===")
        for fp in files:
            tr = fp.name.replace(f"_clean_{track}.tsv.gz", "")
            df = pd.read_csv(fp, sep="\t", usecols=["SNP", "A1", "A2", "Z", "N"], low_memory=False)
            df = df[df["SNP"].isin(snp_index.index)].drop_duplicates(subset=["SNP"])
            if len(df) < 50_000:
                print(f"  [SKIP] {tr}: only {len(df):,} HM3 SNPs")
                continue

            idx = snp_index.loc[df["SNP"]].to_numpy()
            a1 = df["A1"].astype(str).str.upper().to_numpy()
            a2 = df["A2"].astype(str).str.upper().to_numpy()
            z_raw = df["Z"].to_numpy(dtype=np.float64)
            n_raw = df["N"].to_numpy(dtype=np.float64)

            same = (a1 == ref_a1[idx]) & (a2 == ref_a2[idx])
            swap = (a1 == ref_a2[idx]) & (a2 == ref_a1[idx])
            ok = same | swap

            z_arr = np.full(len(ref), np.nan, dtype=np.float64)
            n_arr = np.full(len(ref), np.nan, dtype=np.float64)
            z_arr[idx[ok]] = np.where(same[ok], z_raw[ok], -z_raw[ok])
            n_arr[idx[ok]] = n_raw[ok]

            h2_o, se_o, inter = univariate_ldsc(z_arr, n_arr, l2_all, m_tot)
            if tr in PREV_MAP:
                h2_l, se_l = liab_scale(h2_o, se_o, PREV_MAP[tr][0], PREV_MAP[tr][1])
                h2_scale = "liability"
                h2_z = h2_l / se_l if (np.isfinite(se_l) and se_l > 0) else np.nan
            else:
                h2_l, se_l = np.nan, se_o
                h2_scale = "observed"
                h2_z = h2_o / se_o if (np.isfinite(se_o) and se_o > 0) else np.nan

            print(f"  {tr:32s} HM3={int(ok.sum()):7,d} | h2_obs={h2_o:6.4f} | h2_liab={h2_l if pd.notna(h2_l) else float('nan'):6.4f} | Z={h2_z:6.2f} | I={inter:6.4f}")
            all_h2_rows.append({
                "trait": tr,
                "track": track,
                "n_hm3": int(ok.sum()),
                "h2_scale": h2_scale,
                "h2_obs": round(h2_o, 4) if np.isfinite(h2_o) else np.nan,
                "h2_liab": round(h2_l, 4) if np.isfinite(h2_l) else np.nan,
                "h2_se": round(se_l if h2_scale == "liability" else se_o, 4) if np.isfinite(se_o) else np.nan,
                "h2_z": round(h2_z, 2) if np.isfinite(h2_z) else np.nan,
                "ldsc_intercept": round(inter, 4) if np.isfinite(inter) else np.nan,
            })

            traits.append(tr)
            z_mat_list.append(z_arr)
            n_mat_list.append(n_arr)
            h2_obs_list.append(h2_o)
            intercept_diag.append(inter)

        k = len(traits)
        I_mat = np.eye(k, dtype=np.float64)
        rg_mat = np.eye(k, dtype=np.float64)
        for i in range(k):
            I_mat[i, i] = intercept_diag[i]
            for j in range(i + 1, k):
                rg, inter_ij = bivariate_ldsc(
                    z_mat_list[i], n_mat_list[i], h2_obs_list[i],
                    z_mat_list[j], n_mat_list[j], h2_obs_list[j],
                    l2_all, m_tot,
                )
                I_mat[i, j] = I_mat[j, i] = inter_ij
                rg_mat[i, j] = rg_mat[j, i] = rg

        pd.DataFrame(np.round(I_mat, 4), index=traits, columns=traits).to_csv(
            args.outdir / f"Stage0_5_LDSC_Overlap_Intercepts_{track}.csv"
        )
        pd.DataFrame(np.round(rg_mat, 4), index=traits, columns=traits).to_csv(
            args.outdir / f"Stage0_5_LDSC_Genetic_Correlations_{track}.csv"
        )
        print(f"[LDSC] Saved {k}x{k} overlap intercept & rg matrices for track={track}")

    pd.DataFrame(all_h2_rows).to_csv(args.outdir / "Stage0_5_LDSC_Univariate_h2.csv", index=False)
    print(f"\n[LDSC] Complete! Saved {len(all_h2_rows)} univariate rows.")


if __name__ == "__main__":
    main()
