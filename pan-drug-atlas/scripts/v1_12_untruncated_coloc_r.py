#!/usr/bin/env python3
"""
Phase 4C (v1_12-fixed): Untruncated ±500 kb Official R coloc::coloc.abf 5-Point Prior Grid
& Single-Instrument cis-MR across Flagship FinnGen R12 x GTEx v8 (eQTL Catalogue) Loci.

Fixes:
  - Resolves exact GTEx v8 (QTS000015) paths from eQTL Catalogue tabix_ftp_paths.tsv
  - Reads gzipped header via HTTP Range request (no tabix -H bug on un-#-prefixed headers)
  - Pre-caches .tbi files locally in data/tbi_cache/ and tries HTTP before HTTPS on ftp.ebi.ac.uk
"""

import json
import math
import subprocess
import tempfile
import time
import zlib
from io import StringIO
from pathlib import Path
import duckdb
import pandas as pd
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "results" / "v1_audit"
TBI_CACHE = DATA_DIR / "tbi_cache"
TBI_CACHE.mkdir(parents=True, exist_ok=True)
R_SCRIPT = ROOT / "scripts" / "v1_12b_run_coloc_r.R"

EQTL_META_URLS = [
    "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv",
    "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata.tsv",
]

# (label, gene_symbol, finngen_code, n_cases, n_controls, tissue_substrings, fallback_qtd, fallback_n)
LOCI = [
    ("GHR_AFib_Atrial", "GHR", "I9_AF", 63532, 232461, ["heart_atrial_appendage", "heart_atrial"], "QTD000251", 372),
    ("GHR_AFib_LV", "GHR", "I9_AF", 63532, 232461, ["heart_left_ventricle", "left_ventricle"], "QTD000256", 382),
    ("IGF1R_AFib_LV", "IGF1R", "I9_AF", 63532, 232461, ["heart_left_ventricle", "left_ventricle"], "QTD000256", 382),
    ("ACE_AD_Cortex", "ACE", "G6_ALZHEIMER", 13393, 486955, ["brain_frontal_cortex", "brain_cortex"], "QTD000181", 205),
    ("ACE_AD_Blood", "ACE", "G6_ALZHEIMER", 13393, 486955, ["whole_blood", "blood"], "QTD000356", 670),
    ("EGFR_AD_Cortex", "EGFR", "G6_ALZHEIMER", 13393, 486955, ["brain_frontal_cortex", "brain_cortex"], "QTD000181", 205),
    ("PCSK9_AAA_Liver", "PCSK9", "I9_ABAORTANEUR", 5140, 463110, ["liver"], "QTD000266", 208),
    ("TNFSF11_AIHT_Blood", "TNFSF11", "E4_HYTHY_AI_STRICT", 54752, 362639, ["whole_blood", "blood"], "QTD000356", 670),
    ("TNFSF11_AIHT_Thyroid", "TNFSF11", "E4_HYTHY_AI_STRICT", 54752, 362639, ["thyroid"], "QTD000341", 574),
]

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def is_palindrome(a1: str, a2: str) -> bool:
    return COMPLEMENT.get(a1) == a2


def to_http_variants(url: str) -> list[str]:
    """Return candidate URLs: prefer HTTP first for ftp.ebi.ac.uk (avoids port 443 drops)."""
    u = url.strip()
    if u.startswith("ftp://ftp.ebi.ac.uk/"):
        path = u[len("ftp://ftp.ebi.ac.uk/"):]
        return [f"http://ftp.ebi.ac.uk/{path}", f"https://ftp.ebi.ac.uk/{path}"]
    if u.startswith("https://ftp.ebi.ac.uk/"):
        path = u[len("https://ftp.ebi.ac.uk/"):]
        return [f"http://ftp.ebi.ac.uk/{path}", u]
    if u.startswith("http://ftp.ebi.ac.uk/"):
        path = u[len("http://ftp.ebi.ac.uk/"):]
        return [u, f"https://ftp.ebi.ac.uk/{path}"]
    return [u]


def resolve_gtex_datasets() -> pd.DataFrame:
    for meta_url in EQTL_META_URLS:
        try:
            r = requests.get(meta_url, timeout=25)
            if r.status_code != 200 or "\t" not in r.text[:300]:
                continue
            df = pd.read_csv(StringIO(r.text), sep="\t")
            study_col = next((c for c in ["study_label", "study"] if c in df.columns), None)
            quant_col = next((c for c in ["quant_method"] if c in df.columns), None)
            if not study_col:
                continue
            df = df[df[study_col].astype(str).str.contains("GTEx", case=False, na=False)]
            if quant_col:
                df = df[df[quant_col].astype(str) == "ge"]
            if not df.empty:
                print(f"Loaded {len(df)} GTEx gene-expression rows from {meta_url.split('/')[-1]}")
                return df
        except Exception as e:
            print(f"  [meta note] {meta_url.split('/')[-1]} skipped: {e}")
    return pd.DataFrame()


def pick_dataset(meta_df: pd.DataFrame, patterns: list[str], fb_qtd: str, fb_n: int) -> tuple[str, int, str]:
    if not meta_df.empty:
        t_col = next((c for c in ["tissue_label", "sample_group", "tissue_id"] if c in meta_df.columns), None)
        id_col = next((c for c in ["dataset_id", "qtl_group"] if c in meta_df.columns), None)
        n_col = next((c for c in ["sample_size", "n"] if c in meta_df.columns), None)
        ftp_col = next((c for c in ["ftp_path"] if c in meta_df.columns), None)
        if t_col:
            for pat in patterns:
                sub = meta_df[meta_df[t_col].astype(str).str.lower().str.contains(pat, na=False)]
                if not sub.empty:
                    row = sub.iloc[0]
                    qtd = str(row[id_col]) if id_col else fb_qtd
                    n_val = int(row[n_col]) if (n_col and pd.notna(row[n_col])) else fb_n
                    if ftp_col and pd.notna(row[ftp_col]):
                        url = str(row[ftp_col]).strip()
                    else:
                        url = f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{qtd}/{qtd}.all.tsv.gz"
                    return qtd, n_val, url
    url = f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{fb_qtd}/{fb_qtd}.all.tsv.gz"
    return fb_qtd, fb_n, url


def ensure_local_tbi(url: str) -> str:
    """Download .tbi once into TBI_CACHE and return the working URL that succeeded."""
    last_err = None
    for cand in to_http_variants(url):
        tbi_url = cand + ".tbi"
        local_tbi = TBI_CACHE / (Path(cand).name + ".tbi")
        if local_tbi.exists() and local_tbi.stat().st_size > 1000:
            return cand
        for attempt in range(2):
            try:
                r = requests.get(tbi_url, timeout=30)
                if r.status_code == 200 and len(r.content) > 1000:
                    tmp = local_tbi.with_suffix(".tbi.tmp")
                    tmp.write_bytes(r.content)
                    tmp.rename(local_tbi)
                    return cand
                last_err = f"HTTP {r.status_code} on {tbi_url}"
            except Exception as e:
                last_err = str(e)
            time.sleep(1.0)
    raise RuntimeError(f"Could not fetch .tbi index ({last_err})")


def fetch_gz_header(url: str) -> list[str]:
    """Read first uncompressed line of a remote bgzip/gzip TSV via Range GET (works with or without #)."""
    last_err = None
    for cand in to_http_variants(url):
        try:
            r = requests.get(cand, headers={"Range": "bytes=0-65535"}, timeout=25)
            if r.status_code in (200, 206):
                dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
                text = dec.decompress(r.content).decode("utf-8", errors="replace")
                first_line = text.splitlines()[0].lstrip("#").strip()
                if "\t" in first_line:
                    return first_line.split("\t")
        except Exception as e:
            last_err = str(e)
    raise RuntimeError(f"Could not read gzip header from {url} ({last_err})")


def tabix_query(url: str, region: str) -> tuple[list[str], list[list[str]]]:
    working_url = ensure_local_tbi(url)
    header = fetch_gz_header(working_url)
    last_err = None
    for cand in to_http_variants(working_url):
        for attempt in range(2):
            try:
                # cwd=TBI_CACHE tells htslib/tabix to reuse our cached local .tbi file immediately
                raw = subprocess.check_output(
                    ["tabix", cand, region],
                    cwd=str(TBI_CACHE),
                    text=True,
                    stderr=subprocess.PIPE,
                    timeout=45,
                )
                rows = [ln.split("\t") for ln in raw.splitlines() if ln.strip()]
                return header, rows
            except subprocess.CalledProcessError as e:
                last_err = (e.stderr or str(e)).strip()[:180]
            except subprocess.TimeoutExpired:
                last_err = f"timeout on {cand}"
            time.sleep(1.0)
    raise RuntimeError(f"tabix failed for {region}: {last_err}")


def main():
    t0 = time.time()
    con = duckdb.connect()
    genes_df = con.execute(
        f"SELECT gene_symbol, ensembl_gene_id, chrom, cis_start_500kb, cis_end_500kb "
        f"FROM read_parquet('{DATA_DIR / 'druggable_cis_genes.parquet'}')"
    ).df().set_index("gene_symbol")

    meta_df = resolve_gtex_datasets()
    summary_records = []

    for label, gene, fg_code, n_cases, n_ctrl, t_pats, fb_qtd, fb_n in LOCI:
        if gene not in genes_df.index:
            print(f"  [SKIP] {label}: {gene} missing")
            continue
        g = genes_df.loc[gene]
        ensg = str(g["ensembl_gene_id"]).split(".")[0]
        chrom = str(g["chrom"]).replace("chr", "")
        start_bp = int(g["cis_start_500kb"])
        end_bp = int(g["cis_end_500kb"])
        region = f"{chrom}:{start_bp}-{end_bp}"

        qtd, n_eqtl, eqtl_url = pick_dataset(meta_df, t_pats, fb_qtd, fb_n)
        fg_url = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{fg_code}.gz"
        print(f"\n=== {label} | {gene} ({ensg}) | {region} | {fg_code} x {qtd} (N={n_eqtl}) ===")

        try:
            fg_hdr, fg_rows = tabix_query(fg_url, region)
            eq_hdr, eq_rows = tabix_query(eqtl_url, region)
        except Exception as e:
            print(f"  [WARN] Fetch error: {e}")
            summary_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "qtd": qtd, "status": f"FETCH_ERROR: {e}"})
            continue

        fg_idx = {c: i for i, c in enumerate(fg_hdr)}
        eq_idx = {c: i for i, c in enumerate(eq_hdr)}

        fg_map = {}
        for r in fg_rows:
            try:
                pos = int(r[fg_idx["pos"]])
                ref = r[fg_idx["ref"]].upper()
                alt = r[fg_idx["alt"]].upper()
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                beta = float(r[fg_idx["beta"]])
                se = float(r[fg_idx["sebeta"]])
                pval = float(r[fg_idx["pval"]])
                af = float(r[fg_idx["af_alt"]])
                if not (se > 0 and math.isfinite(beta) and math.isfinite(se) and 0.005 < af < 0.995):
                    continue
                if is_palindrome(ref, alt) and 0.42 <= af <= 0.58:
                    continue
                key = (pos, ref, alt)
                if key not in fg_map or pval < fg_map[key][3]:
                    rs_col = fg_idx.get("rsids", 4)
                    fg_map[key] = (beta, se, af, pval, r[rs_col] if rs_col < len(r) else "")
            except (ValueError, IndexError, KeyError):
                continue

        gene_col = "gene_id" if "gene_id" in eq_idx else "molecular_trait_id"
        harmonized = {}
        for r in eq_rows:
            try:
                gid = r[eq_idx[gene_col]].split(".")[0]
                if gid != ensg:
                    continue
                pos = int(r[eq_idx["position"]])
                ref = r[eq_idx["ref"]].upper()
                alt = r[eq_idx["alt"]].upper()
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                b_eq = float(r[eq_idx["beta"]])
                s_eq = float(r[eq_idx["se"]])
                p_eq = float(r[eq_idx["pvalue"]])
                maf = float(r[eq_idx["maf"]])
                if not (s_eq > 0 and math.isfinite(b_eq) and math.isfinite(s_eq) and 0.005 < maf < 0.501):
                    continue
                if is_palindrome(ref, alt) and 0.42 <= maf <= 0.58:
                    continue

                if (pos, ref, alt) in fg_map:
                    b_gw, s_gw, af_gw, p_gw, rsid = fg_map[(pos, ref, alt)]
                    b_eq_aligned = b_eq
                elif (pos, alt, ref) in fg_map:
                    b_gw, s_gw, af_gw, p_gw, rsid = fg_map[(pos, alt, ref)]
                    b_eq_aligned = -b_eq
                else:
                    continue

                snp_id = f"{chrom}_{pos}_{ref}_{alt}"
                if snp_id not in harmonized or p_eq < harmonized[snp_id]["p_eqtl"]:
                    harmonized[snp_id] = {
                        "snp": snp_id,
                        "rsid": rsid,
                        "beta_gwas": b_gw,
                        "se_gwas": s_gw,
                        "p_gwas": p_gw,
                        "beta_eqtl": b_eq_aligned,
                        "se_eqtl": s_eq,
                        "p_eqtl": p_eq,
                        "maf": min(max(maf, 0.006), 0.499),
                    }
            except (ValueError, IndexError, KeyError):
                continue

        hdf = pd.DataFrame(list(harmonized.values()))
        print(f"  Harmonized biallelic ±500 kb SNPs: {len(hdf):,}")
        if len(hdf) < 50:
            summary_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "qtd": qtd, "n_snps": len(hdf), "status": "INSUFFICIENT_SNPS"})
            continue

        with tempfile.TemporaryDirectory() as td:
            in_tsv = Path(td) / "harm.tsv"
            out_tsv = Path(td) / "coloc_grid.tsv"
            hdf.to_csv(in_tsv, sep="\t", index=False)
            case_prop = n_cases / float(n_cases + n_ctrl)
            subprocess.check_call([
                "Rscript", str(R_SCRIPT), str(in_tsv), str(out_tsv),
                str(n_eqtl), f"{case_prop:.6f}", str(n_cases + n_ctrl),
            ])
            grid = pd.read_csv(out_tsv, sep="\t")

        iv = hdf.sort_values("p_eqtl").iloc[0]
        f_stat = (iv["beta_eqtl"] / iv["se_eqtl"]) ** 2
        wald_b = iv["beta_gwas"] / iv["beta_eqtl"]
        se2 = math.sqrt(
            (iv["se_gwas"] ** 2) / (iv["beta_eqtl"] ** 2)
            + ((iv["beta_gwas"] ** 2) * (iv["se_eqtl"] ** 2)) / (iv["beta_eqtl"] ** 4)
        )
        wald_or = math.exp(wald_b)
        ci2_lo, ci2_hi = math.exp(wald_b - 1.96 * se2), math.exp(wald_b + 1.96 * se2)

        for _, row in grid.iterrows():
            print(
                f"    p12={row['p12']:.0e} | nSNPs={int(row['nsnps']):4d} | "
                f"PP.H4={row['PP_H4']:.4f} | PP.H3={row['PP_H3']:.4f} | BF_H4/H3={row['BF_H4_H3']:.2f}"
            )
        print(
            f"    Lead IV {iv['rsid']} ({iv['snp']}) | F={f_stat:.1f} | p_eQTL={iv['p_eqtl']:.2e} | "
            f"p_GWAS={iv['p_gwas']:.2e} | Wald OR/SD={wald_or:.3f} (2nd-ord 95% CI [{ci2_lo:.3f}, {ci2_hi:.3f}])"
        )

        summary_records.append({
            "locus": label,
            "gene": gene,
            "ensembl_id": ensg,
            "fg_code": fg_code,
            "qtd": qtd,
            "n_eqtl": n_eqtl,
            "n_snps": int(len(hdf)),
            "status": "OK",
            "prior_grid": grid.to_dict(orient="records"),
            "lead_iv": {
                "snp": iv["snp"],
                "rsid": str(iv["rsid"]),
                "f_stat": round(float(f_stat), 2),
                "p_eqtl": float(iv["p_eqtl"]),
                "p_gwas": float(iv["p_gwas"]),
                "wald_or": round(float(wald_or), 4),
                "wald_ci2_lo": round(float(ci2_lo), 4),
                "wald_ci2_hi": round(float(ci2_hi), 4),
            },
        })

    out_path = AUDIT_DIR / "v1_12_untruncated_coloc_grid.json"
    out_path.write_text(json.dumps({"loci": summary_records, "elapsed_sec": round(time.time() - t0, 1)}, indent=2))
    print(f"\nSaved untruncated coloc prior-sensitivity audit to {out_path} ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
