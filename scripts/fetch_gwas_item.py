#!/usr/bin/env python3
"""
Resolve & download a single GWAS summary-statistics file (via EBI GWAS Catalog GCST auto-discovery
or direct URL) using aria2c 16x resumable download, then run Stage 0 QC.
"""

from __future__ import annotations

import argparse
import gzip
import math
import re
import shutil
import subprocess
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path


def ebi_gcst_dir_url(gcst: str) -> str:
    m = re.match(r"^GCST(\d+)$", gcst.strip().upper())
    if not m:
        raise ValueError(f"Invalid GCST accession: {gcst}")
    num_str = m.group(1)
    num = int(num_str)
    width = len(num_str)
    low = ((num - 1) // 1000) * 1000 + 1
    high = low + 999
    low_s = str(low).zfill(width)
    high_s = str(high).zfill(width)
    return f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{low_s}-GCST{high_s}/{gcst}/"


def list_http_links(url: str, retries: int = 5) -> list[str]:
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                html = resp.read().decode("utf-8", errors="replace")
            return re.findall(r'href="([^"]+)"', html)
        except urllib.error.HTTPError as err:
            if err.code == 404:
                raise
            last_err = err
            if attempt < retries:
                wait_s = 5 * attempt
                print(f"[WARN] list_http_links({url}) attempt {attempt}/{retries} failed: {err}; retrying in {wait_s}s")
                time.sleep(wait_s)
        except Exception as err:
            last_err = err
            if attempt < retries:
                wait_s = 5 * attempt
                print(f"[WARN] list_http_links({url}) attempt {attempt}/{retries} failed: {err}; retrying in {wait_s}s")
                time.sleep(wait_s)
    raise RuntimeError(f"Failed to list {url} after {retries} attempts: {last_err}") from last_err


def resolve_ebi_sumstats_url(gcst: str) -> str:
    base_url = ebi_gcst_dir_url(gcst)
    # 1. Prefer harmonised/*.h.tsv.gz
    try:
        harm_url = base_url + "harmonised/"
        harm_links = list_http_links(harm_url)
        for lk in harm_links:
            if lk.endswith(".h.tsv.gz") or lk.endswith(".tsv.gz"):
                return harm_url + lk
    except Exception:
        pass

    # 2. Fallback to root directory summary stats file (.tsv.gz, .txt.gz, .gz, .zip, .txt, .tsv)
    root_links = list_http_links(base_url)
    candidates = [
        lk for lk in root_links
        if (
            lk.endswith(".tsv.gz")
            or lk.endswith(".txt.gz")
            or lk.endswith(".gz")
            or lk.endswith(".zip")
            or lk.endswith(".txt")
            or lk.endswith(".tsv")
        )
        and not lk.endswith(".tbi")
        and not lk.endswith(".md5")
        and "readme" not in lk.lower()
    ]
    if not candidates:
        raise RuntimeError(f"No summary statistics file found at {base_url}")
    # Prefer buildGRCh37 if multiple exist
    for c in candidates:
        if "GRCh37" in c or "hg19" in c:
            return base_url + c
    return base_url + candidates[0]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--trait", required=True)
    parser.add_argument("--gcst", default="")
    parser.add_argument("--url", default="")
    parser.add_argument("--build", choices=["GRCh37", "GRCh38"], default="GRCh37")
    parser.add_argument("--default-n", type=int, default=0)
    parser.add_argument("--col-prefix", default="")
    parser.add_argument("--raw-dir", type=Path, default=Path("work/raw"))
    parser.add_argument("--clean-dir", type=Path, default=Path("work/clean"))
    args = parser.parse_args()

    download_url = args.url.strip()
    if not download_url and args.gcst.strip():
        download_url = resolve_ebi_sumstats_url(args.gcst.strip())
    if not download_url:
        raise ValueError("Must provide either --url or --gcst")

    # Auto-detect GRCh38 from resolved filename if present
    build = args.build
    if "GRCh38" in download_url or "buildGRCh38" in download_url:
        build = "GRCh38"
    elif "GRCh37" in download_url or "buildGRCh37" in download_url:
        build = "GRCh37"

    print(f"[FETCH] Trait={args.trait} | Build={build} | URL={download_url}")
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    url_l = download_url.lower()
    if url_l.endswith(".zip") or ".zip/" in url_l:
        ext = ".raw.zip"
    elif url_l.endswith(".gz") or ".gz/" in url_l or "figshare.com" in url_l:
        ext = ".raw.gz"
    else:
        ext = ".raw.txt"
    raw_name = f"{args.trait}{ext}"
    raw_path = args.raw_dir / raw_name

    # Academic servers like Oxford BIG40 / Glasgow Enlighten reject 16-connection aria2c bursts
    if any(h in url_l for h in ("open.win.ox.ac.uk", "open.oxcin.ox.ac.uk", "researchdata.gla.ac.uk")):
        dl_cmd = [
            "curl", "-fSL", "--retry", "15", "--retry-delay", "10", "--retry-all-errors",
            "-C", "-", "-o", str(raw_path), download_url,
        ]
    else:
        dl_cmd = [
            "aria2c", "-x", "16", "-s", "16", "-k", "1M", "-c",
            "--max-tries=25", "--retry-wait=10", "--connect-timeout=30", "--timeout=90",
            "--summary-interval=30", "--console-log-level=warn",
            "-d", str(args.raw_dir), "-o", raw_name, download_url,
        ]
    subprocess.run(dl_cmd, check=True)
    if not raw_path.exists() or raw_path.stat().st_size < 1_000_000:
        raise RuntimeError(f"Downloaded file too small or missing: {raw_path}")

    qc_input_path = raw_path
    unzip_dir = None
    gunzipped_zip = None

    # Handle double-compressed .zip.gz (e.g., EBI Jones 2019 accelerometer GWAS)
    with open(raw_path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        with gzip.open(raw_path, "rb") as gzf:
            inner_magic = gzf.read(4)
        if inner_magic == b"PK\x03\x04":
            gunzipped_zip = args.raw_dir / f"{args.trait}.inner.zip"
            print(f"[GUNZIP] Detected double-compressed .zip.gz -> extracting inner zip to {gunzipped_zip}")
            with gzip.open(raw_path, "rb") as src, open(gunzipped_zip, "wb") as dst:
                shutil.copyfileobj(src, dst, length=8 * 1024 * 1024)
            qc_input_path = gunzipped_zip

    if zipfile.is_zipfile(qc_input_path):
        unzip_dir = args.raw_dir / f"{args.trait}_unzipped"
        unzip_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(qc_input_path, "r") as zf:
            members = [
                m for m in zf.infolist()
                if not m.is_dir()
                and not m.filename.startswith("__MACOSX")
                and "readme" not in m.filename.lower()
            ]
            if not members:
                raise RuntimeError(f"No data files found inside zip archive: {qc_input_path}")
            target = max(members, key=lambda m: m.file_size)
            extracted = Path(zf.extract(target, path=unzip_dir))
            print(f"[UNZIP] Extracted {target.filename} ({target.file_size / 1e6:.1f} MB) -> {extracted}")
            qc_input_path = extracted

    qc_cmd = [
        "python", "scripts/00_qc_harmonize_sumstats.py",
        "--input", str(qc_input_path),
        "--outdir", str(args.clean_dir),
        "--trait", args.trait,
        "--build", build,
    ]
    if args.default_n > 0:
        qc_cmd += ["--default-n", str(args.default_n)]
    if args.col_prefix.strip():
        qc_cmd += ["--col-prefix", args.col_prefix.strip()]

    subprocess.run(qc_cmd, check=True)
    raw_path.unlink(missing_ok=True)
    if gunzipped_zip is not None:
        gunzipped_zip.unlink(missing_ok=True)
    if unzip_dir is not None and unzip_dir.exists():
        shutil.rmtree(unzip_dir, ignore_errors=True)
    print(f"[DONE] Harmonized {args.trait} -> {args.clean_dir}")


if __name__ == "__main__":
    main()
