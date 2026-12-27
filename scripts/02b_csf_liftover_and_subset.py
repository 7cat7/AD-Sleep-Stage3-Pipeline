#!/usr/bin/env python3
"""
Lift over GRCh38-only CSF Core 1 GWAS files (CSF_Abeta42_Jansen2022, CSF_ptau_Jansen2022)
to GRCh37 via UCSC liftOver (hg38ToHg19.over.chain.gz), map exact allele-matched rsIDs
from 1000G EUR BIM (g1000_eur.bim), and regenerate clean_full + clean_noAPOE files.
"""
import argparse
import gzip
import os
import subprocess
import tempfile
import csv
from collections import defaultdict


def load_bim_map(bim_path):
    """Build (chr_str, bp_int) -> list of (rsid, a1, a2) from GRCh37 1000G EUR BIM."""
    pos_map = defaultdict(list)
    with open(bim_path, "r") as fh:
        for line in fh:
            parts = line.rstrip("\n").split()
            if len(parts) < 6:
                continue
            ch, rsid, _, bp, a1, a2 = parts[0], parts[1], parts[2], int(parts[3]), parts[4].upper(), parts[5].upper()
            if not rsid.startswith("rs"):
                continue
            pos_map[(ch, bp)].append((rsid, a1, a2))
    return pos_map


def match_rsid(pos_map, ch, bp, a1, a2):
    hits = pos_map.get((ch, bp))
    if not hits:
        return None
    a1u, a2u = a1.upper(), a2.upper()
    for rsid, b1, b2 in hits:
        if (a1u == b1 and a2u == b2) or (a1u == b2 and a2u == b1):
            return rsid
    return None


def liftover_trait(trait, clean_dir, pos_map, liftover_bin, chain_path):
    full_path = os.path.join(clean_dir, f"{trait}_clean_full.tsv.gz")
    noapoe_path = os.path.join(clean_dir, f"{trait}_clean_noAPOE.tsv.gz")
    if not os.path.exists(full_path):
        raise FileNotFoundError(f"Missing {full_path}")

    print(f"[Liftover] Loading {full_path} ...")
    rows = []
    with gzip.open(full_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        for req in ("SNP", "CHR", "BP", "A1", "A2", "P"):
            if req not in col:
                raise ValueError(f"{trait} missing required column {req}; got {header}")
        i_snp, i_chr, i_bp, i_a1, i_a2, i_p = col["SNP"], col["CHR"], col["BP"], col["A1"], col["A2"], col["P"]
        pre_rs = 0
        pre_grch37_match = 0
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                continue
            ch = parts[i_chr].strip().replace("chr", "").replace("CHR", ""); ch = str(int(float(ch))) if ch.replace(".", "", 1).isdigit() else ch
            try:
                bp = int(float(parts[i_bp]))
            except ValueError:
                continue
            if parts[i_snp].startswith("rs"):
                pre_rs += 1
            if match_rsid(pos_map, ch, bp, parts[i_a1], parts[i_a2]) is not None:
                pre_grch37_match += 1
            rows.append((ch, bp, parts))

    n_orig = len(rows)
    pre_rs_frac = pre_rs / max(1, n_orig)
    pre_match_frac = pre_grch37_match / max(1, n_orig)
    print(f"[Liftover] {trait}: n_orig={n_orig:,}, pre_rs_frac={pre_rs_frac:.4f}, pre_GRCh37_match={pre_match_frac:.4f}")

    if pre_rs_frac >= 0.80 and pre_match_frac >= 0.60:
        print(f"[Liftover] {trait} already has GRCh37 rsIDs; skipping liftover.")
        return {
            "trait": trait,
            "n_orig": n_orig,
            "pre_rs_frac": round(pre_rs_frac, 4),
            "pre_grch37_match": round(pre_match_frac, 4),
            "n_lifted": n_orig,
            "n_rsid_matched": pre_grch37_match,
            "post_match_frac": round(pre_match_frac, 4),
            "n_full_out": n_orig,
            "n_noapoe_out": -1,
            "n_5e8_full": -1,
            "n_5e8_noapoe": -1,
            "status": "ALREADY_GRCH37_RSID",
        }

    with tempfile.TemporaryDirectory(prefix="csf_lo_") as tmpdir:
        in_bed = os.path.join(tmpdir, "in_hg38.bed")
        out_bed = os.path.join(tmpdir, "out_hg19.bed")
        un_bed = os.path.join(tmpdir, "unmapped.bed")

        with open(in_bed, "w") as bf:
            for idx, (ch, bp, _) in enumerate(rows):
                if bp < 1:
                    continue
                bf.write(f"chr{ch}\t{bp - 1}\t{bp}\t{idx}\n")

        print(f"[Liftover] Running UCSC liftOver hg38 -> hg19 on {n_orig:,} variants...")
        subprocess.run([liftover_bin, in_bed, chain_path, out_bed, un_bed], check=True)

        lifted = {}
        with open(out_bed, "r") as of:
            for line in of:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                ch19 = p[0].replace("chr", "")
                bp19 = int(p[2])
                idx = int(p[3])
                lifted[idx] = (ch19, bp19)

    n_lifted = len(lifted)
    print(f"[Liftover] {trait}: lifted {n_lifted:,}/{n_orig:,} ({100.0 * n_lifted / max(1, n_orig):.2f}%) to GRCh37.")

    # Match lifted (CHR19, BP19, A1, A2) to 1000G EUR BIM rsID; deduplicate by rsID keeping min P
    best_by_rsid = {}
    n_matched = 0
    for idx, (ch19, bp19) in lifted.items():
        _, _, parts = rows[idx]
        rsid = match_rsid(pos_map, ch19, bp19, parts[i_a1], parts[i_a2])
        if rsid is None:
            continue
        n_matched += 1
        try:
            pval = float(parts[i_p])
        except ValueError:
            pval = 1.0
        new_parts = list(parts)
        new_parts[i_snp] = rsid
        new_parts[i_chr] = ch19
        new_parts[i_bp] = str(bp19)
        prev = best_by_rsid.get(rsid)
        if prev is None or pval < prev[0]:
            best_by_rsid[rsid] = (pval, ch19, bp19, new_parts)

    post_match_frac = n_matched / max(1, n_lifted)
    print(f"[Liftover] {trait}: allele-matched rsIDs={n_matched:,} ({100.0 * post_match_frac:.2f}% of lifted), unique rsIDs={len(best_by_rsid):,}")
    if post_match_frac < 0.50:
        raise RuntimeError(f"Post-liftover match rate too low ({post_match_frac:.4f} < 0.50) for {trait}!")

    # Sort deterministically by (chr_int, bp19)
    def sort_key(item):
        _, ch19, bp19, _ = item
        return (int(ch19) if ch19.isdigit() else 99, bp19)

    ordered = sorted(best_by_rsid.values(), key=sort_key)

    n_full_out = 0
    n_noapoe_out = 0
    n_5e8_full = 0
    n_5e8_noapoe = 0

    tmp_full = full_path + ".tmp.gz"
    tmp_noapoe = noapoe_path + ".tmp.gz"
    with gzip.open(tmp_full, "wt", compresslevel=6) as f_full, gzip.open(tmp_noapoe, "wt", compresslevel=6) as f_noapoe:
        hdr_line = "\t".join(header) + "\n"
        f_full.write(hdr_line)
        f_noapoe.write(hdr_line)
        for pval, ch19, bp19, new_parts in ordered:
            out_line = "\t".join(new_parts) + "\n"
            f_full.write(out_line)
            n_full_out += 1
            if pval < 5e-8:
                n_5e8_full += 1
            # Strict GRCh37 APOE exclusion: chr19:44,400,000-46,400,000
            if not (ch19 == "19" and 44_400_000 <= bp19 <= 46_400_000):
                f_noapoe.write(out_line)
                n_noapoe_out += 1
                if pval < 5e-8:
                    n_5e8_noapoe += 1

    os.replace(tmp_full, full_path)
    os.replace(tmp_noapoe, noapoe_path)
    print(f"[Liftover] {trait}: wrote full={n_full_out:,} (5e-8: {n_5e8_full}), noAPOE={n_noapoe_out:,} (5e-8: {n_5e8_noapoe}).")

    return {
        "trait": trait,
        "n_orig": n_orig,
        "pre_rs_frac": round(pre_rs_frac, 4),
        "pre_grch37_match": round(pre_match_frac, 4),
        "n_lifted": n_lifted,
        "n_rsid_matched": n_matched,
        "post_match_frac": round(post_match_frac, 4),
        "n_full_out": n_full_out,
        "n_noapoe_out": n_noapoe_out,
        "n_5e8_full": n_5e8_full,
        "n_5e8_noapoe": n_5e8_noapoe,
        "status": "LIFTED_AND_MAPPED_OK",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clean-dir", required=True)
    ap.add_argument("--bim", required=True)
    ap.add_argument("--liftover", required=True)
    ap.add_argument("--chain", required=True)
    ap.add_argument("--out-audit", required=True)
    ap.add_argument("--traits", nargs="+", default=["CSF_Abeta42_Jansen2022", "CSF_ptau_Jansen2022"])
    args = ap.parse_args()

    print(f"[Liftover] Loading 1000G EUR BIM from {args.bim} ...")
    pos_map = load_bim_map(args.bim)
    print(f"[Liftover] Indexed {len(pos_map):,} unique GRCh37 (CHR,BP) positions.")

    audit_rows = []
    for tr in args.traits:
        audit_rows.append(liftover_trait(tr, args.clean_dir, pos_map, args.liftover, args.chain))

    os.makedirs(os.path.dirname(args.out_audit), exist_ok=True)
    with open(args.out_audit, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()))
        w.writeheader()
        w.writerows(audit_rows)
    print(f"[Liftover] Audit written to {args.out_audit}")


if __name__ == "__main__":
    main()
