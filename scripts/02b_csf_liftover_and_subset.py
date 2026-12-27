#!/usr/bin/env python3
"""
Ultra-low-RAM (< 300 MB) UCSC liftOver (hg38 -> hg19) + 1000G EUR rsID mapping
for GRCh38-only CSF Core 1 GWAS files (CSF_Abeta42_Jansen2022, CSF_ptau_Jansen2022).
Uses streaming BED generation + array('I') lifted index (42 MB for 8.5M SNPs) +
per-chromosome BIM lookup so peak RAM stays < 300 MB on 16 GB CI runners.
"""
import argparse
import array
import csv
import gzip
import os
import subprocess
import tempfile
from collections import defaultdict


def parse_chr_int(ch_raw):
    c = ch_raw.strip().replace("chr", "").replace("CHR", "")
    if c.replace(".", "", 1).isdigit():
        iv = int(float(c))
        if 1 <= iv <= 22:
            return iv
    return 0


def index_bim_by_chr(bim_path, tmpdir):
    """Split 1000G EUR BIM into 22 tiny per-chromosome files (~15 MB each)."""
    fhs = {}
    counts = 0
    with open(bim_path, "r") as fh:
        for line in fh:
            parts = line.rstrip("\n").split()
            if len(parts) < 6 or not parts[1].startswith("rs"):
                continue
            ci = parse_chr_int(parts[0])
            if ci == 0:
                continue
            if ci not in fhs:
                fhs[ci] = open(os.path.join(tmpdir, f"bim_chr{ci}.tsv"), "w")
            fhs[ci].write(f"{parts[3]}\t{parts[1]}\t{parts[4].upper()}\t{parts[5].upper()}\n")
            counts += 1
    for f in fhs.values():
        f.close()
    return counts


def load_chr_bim(tmpdir, ci):
    """Load one chromosome's BIM (~400k SNPs, < 50 MB RAM)."""
    path = os.path.join(tmpdir, f"bim_chr{ci}.tsv")
    pos_map = defaultdict(list)
    if not os.path.exists(path):
        return pos_map
    with open(path, "r") as fh:
        for line in fh:
            bp_s, rsid, a1, a2 = line.rstrip("\n").split("\t")
            pos_map[int(bp_s)].append((rsid, a1, a2))
    return pos_map


def match_rsid(pos_map, bp, a1, a2):
    hits = pos_map.get(bp)
    if not hits:
        return None
    a1u, a2u = a1.upper(), a2.upper()
    for rsid, b1, b2 in hits:
        if (a1u == b1 and a2u == b2) or (a1u == b2 and a2u == b1):
            return rsid
    return None


def liftover_trait(trait, clean_dir, bim_tmpdir, liftover_bin, chain_path):
    full_path = os.path.join(clean_dir, f"{trait}_clean_full.tsv.gz")
    noapoe_path = os.path.join(clean_dir, f"{trait}_clean_noAPOE.tsv.gz")
    if not os.path.exists(full_path):
        raise FileNotFoundError(f"Missing {full_path}")

    print(f"[Liftover] Pass 1: streaming {full_path} to hg38 BED...", flush=True)
    with tempfile.TemporaryDirectory(prefix=f"lo_{trait}_") as workdir:
        in_bed = os.path.join(workdir, "in_hg38.bed")
        out_bed = os.path.join(workdir, "out_hg19.bed")
        un_bed = os.path.join(workdir, "unmapped.bed")

        n_orig = 0
        pre_rs = 0
        last_idx = -1
        with gzip.open(full_path, "rt") as fh, open(in_bed, "w") as bf:
            header = fh.readline().rstrip("\n").split("\t")
            col = {name: i for i, name in enumerate(header)}
            for req in ("SNP", "CHR", "BP", "A1", "A2", "P"):
                if req not in col:
                    raise ValueError(f"{trait} missing {req}; got {header}")
            i_snp, i_chr, i_bp, i_a1, i_a2, i_p = (
                col["SNP"], col["CHR"], col["BP"], col["A1"], col["A2"], col["P"]
            )
            for idx, line in enumerate(fh):
                last_idx = idx
                parts = line.rstrip("\n").split("\t")
                if len(parts) < len(header):
                    continue
                n_orig += 1
                if parts[i_snp].startswith("rs"):
                    pre_rs += 1
                ci = parse_chr_int(parts[i_chr])
                if ci == 0:
                    continue
                try:
                    bp = int(float(parts[i_bp]))
                except ValueError:
                    continue
                if bp >= 1:
                    bf.write(f"chr{ci}\t{bp - 1}\t{bp}\t{idx}\n")

        pre_rs_frac = pre_rs / max(1, n_orig)
        print(f"[Liftover] {trait}: n_orig={n_orig:,}, pre_rs_frac={pre_rs_frac:.4f}", flush=True)

        if pre_rs_frac >= 0.80:
            print(f"[Liftover] {trait} already has rsIDs; skipping liftover.", flush=True)
            return {
                "trait": trait, "n_orig": n_orig, "pre_rs_frac": round(pre_rs_frac, 4),
                "n_lifted": n_orig, "n_rsid_matched": pre_rs, "post_match_frac": round(pre_rs_frac, 4),
                "n_full_out": n_orig, "n_noapoe_out": -1, "n_5e8_full": -1, "n_5e8_noapoe": -1,
                "status": "ALREADY_RSID",
            }

        print(f"[Liftover] Running UCSC liftOver hg38 -> hg19...", flush=True)
        subprocess.run([liftover_bin, in_bed, chain_path, out_bed, un_bed], check=True)
        os.remove(in_bed)

        # Compact arrays: 1 byte for chr + 4 bytes for bp (~42 MB for 8.5M rows!)
        max_idx = last_idx + 1
        lifted_chr = bytearray(max_idx)
        lifted_bp = array.array("I", [0]) * max_idx
        n_lifted = 0
        with open(out_bed, "r") as of:
            for line in of:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                ci19 = parse_chr_int(p[0])
                if ci19 == 0:
                    continue
                idx = int(p[3])
                if idx < max_idx:
                    lifted_chr[idx] = ci19
                    lifted_bp[idx] = int(p[2])
                    n_lifted += 1
        os.remove(out_bed)
        print(f"[Liftover] {trait}: lifted {n_lifted:,}/{n_orig:,} ({100.0 * n_lifted / max(1, n_orig):.2f}%).", flush=True)

        # Pass 2: stream GWAS into 22 per-chr lifted temp files (tiny memory!)
        chr_fhs = {}
        with gzip.open(full_path, "rt") as fh:
            _ = fh.readline()
            for idx, line in enumerate(fh):
                if idx >= max_idx:
                    continue
                ci19 = lifted_chr[idx]
                if ci19 == 0:
                    continue
                bp19 = lifted_bp[idx]
                if ci19 not in chr_fhs:
                    chr_fhs[ci19] = open(os.path.join(workdir, f"gwas_chr{ci19}.tsv"), "w")
                chr_fhs[ci19].write(f"{bp19}\t{line}")
        for f in chr_fhs.values():
            f.close()
        del lifted_chr, lifted_bp

        # Pass 3: chromosome-by-chromosome BIM rsID join, dedup, sort, write full + noAPOE
        tmp_full = full_path + ".tmp.gz"
        tmp_noapoe = noapoe_path + ".tmp.gz"
        n_matched = 0
        n_full_out = 0
        n_noapoe_out = 0
        n_5e8_full = 0
        n_5e8_noapoe = 0

        with gzip.open(tmp_full, "wt", compresslevel=6) as f_full, gzip.open(tmp_noapoe, "wt", compresslevel=6) as f_noapoe:
            hdr_line = "\t".join(header) + "\n"
            f_full.write(hdr_line)
            f_noapoe.write(hdr_line)

            for ci in range(1, 23):
                gpath = os.path.join(workdir, f"gwas_chr{ci}.tsv")
                if not os.path.exists(gpath):
                    continue
                pos_map = load_chr_bim(bim_tmpdir, ci)
                best_by_rsid = {}
                with open(gpath, "r") as gf:
                    for line in gf:
                        tab1 = line.find("\t")
                        bp19 = int(line[:tab1])
                        parts = line[tab1 + 1:].rstrip("\n").split("\t")
                        if len(parts) < len(header):
                            continue
                        rsid = match_rsid(pos_map, bp19, parts[i_a1], parts[i_a2])
                        if rsid is None:
                            continue
                        n_matched += 1
                        try:
                            pval = float(parts[i_p])
                        except ValueError:
                            pval = 1.0
                        parts[i_snp] = rsid
                        parts[i_chr] = str(ci)
                        parts[i_bp] = str(bp19)
                        prev = best_by_rsid.get(rsid)
                        if prev is None or pval < prev[0]:
                            best_by_rsid[rsid] = (pval, bp19, "\t".join(parts) + "\n")
                os.remove(gpath)
                del pos_map

                for pval, bp19, out_line in sorted(best_by_rsid.values(), key=lambda x: x[1]):
                    f_full.write(out_line)
                    n_full_out += 1
                    if pval < 5e-8:
                        n_5e8_full += 1
                    if not (ci == 19 and 44_400_000 <= bp19 <= 46_400_000):
                        f_noapoe.write(out_line)
                        n_noapoe_out += 1
                        if pval < 5e-8:
                            n_5e8_noapoe += 1
                del best_by_rsid

        post_match_frac = n_matched / max(1, n_lifted)
        print(
            f"[Liftover] {trait}: matched={n_matched:,} ({100.0 * post_match_frac:.2f}% of lifted), "
            f"full={n_full_out:,} (5e-8={n_5e8_full}), noAPOE={n_noapoe_out:,} (5e-8={n_5e8_noapoe}).",
            flush=True,
        )
        if post_match_frac < 0.50:
            os.remove(tmp_full)
            os.remove(tmp_noapoe)
            raise RuntimeError(f"Post-liftover match rate too low ({post_match_frac:.4f} < 0.50) for {trait}!")

        os.replace(tmp_full, full_path)
        os.replace(tmp_noapoe, noapoe_path)

    return {
        "trait": trait,
        "n_orig": n_orig,
        "pre_rs_frac": round(pre_rs_frac, 4),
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

    with tempfile.TemporaryDirectory(prefix="bim_split_") as bim_tmpdir:
        print(f"[Liftover] Partitioning 1000G EUR BIM by chromosome from {args.bim}...", flush=True)
        n_bim = index_bim_by_chr(args.bim, bim_tmpdir)
        print(f"[Liftover] Indexed {n_bim:,} rsID BIM variants across chr1-22.", flush=True)

        audit_rows = []
        for tr in args.traits:
            audit_rows.append(liftover_trait(tr, args.clean_dir, bim_tmpdir, args.liftover, args.chain))

    os.makedirs(os.path.dirname(args.out_audit), exist_ok=True)
    with open(args.out_audit, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys()))
        w.writeheader()
        w.writerows(audit_rows)
    print(f"[Liftover] Audit written to {args.out_audit}", flush=True)


if __name__ == "__main__":
    main()
