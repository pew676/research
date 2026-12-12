#!/usr/bin/env python3
"""
Phase 4C-ext (v1_12c): Run untruncated ±500 kb official R coloc::coloc.abf 5-point prior grids
on the EXACT GTEx v8 tissues identified in v1_07 (Tibial Nerve, Cerebellum, Suprapubic Skin
for ACE; LCL for TNFSF11; Transverse Colon for GHR; Cerebellum/Caudate for EGFR), then merge
with v1_12_untruncated_coloc_grid.json.
"""

import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import duckdb
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import v1_12_untruncated_coloc_r as v12

ROOT = Path("/workspaces/research/pan-drug-atlas")
DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "results" / "v1_audit"

# (label, gene_symbol, finngen_code, n_cases, n_controls, exact_tissue_substrings)
MATCHED_LOCI = [
    ("ACE_AD_NerveTibial", "ACE", "G6_ALZHEIMER", 13393, 486955, ["nerve_tibial", "tibial_nerve", "tibial"]),
    ("ACE_AD_Cerebellum", "ACE", "G6_ALZHEIMER", 13393, 486955, ["brain_cerebellum", "cerebellum"]),
    ("ACE_AD_SkinSuprapubic", "ACE", "G6_ALZHEIMER", 13393, 486955, ["skin_not_sun_exposed", "suprapubic"]),
    ("TNFSF11_AIHT_LCL", "TNFSF11", "E4_HYTHY_AI_STRICT", 54752, 362639, ["lcl", "ebv", "lymphocyte"]),
    ("GHR_AFib_ColonTransverse", "GHR", "I9_AF", 63532, 232461, ["colon_transverse", "transverse"]),
    ("EGFR_AD_Cerebellum", "EGFR", "G6_ALZHEIMER", 13393, 486955, ["brain_cerebellum", "cerebellum"]),
]


def find_exact_gtex_dataset(meta_df: pd.DataFrame, patterns: list[str]) -> tuple[str, str, int, str] | None:
    if meta_df.empty:
        return None
    search_cols = [c for c in ["tissue_label", "sample_group", "qtl_group", "tissue_id"] if c in meta_df.columns]
    id_col = next((c for c in ["dataset_id", "qtl_group"] if c in meta_df.columns), None)
    n_col = next((c for c in ["sample_size", "n"] if c in meta_df.columns), None)
    ftp_col = "ftp_path" if "ftp_path" in meta_df.columns else None

    for pat in patterns:
        mask = pd.Series(False, index=meta_df.index)
        for sc in search_cols:
            mask |= meta_df[sc].astype(str).str.lower().str.contains(pat, na=False)
        sub = meta_df[mask]
        if not sub.empty:
            row = sub.iloc[0]
            qtd = str(row[id_col]) if id_col else "UNKNOWN"
            tname = str(row[search_cols[0]])
            n_val = int(row[n_col]) if (n_col and pd.notna(row[n_col])) else 300
            url = (
                str(row[ftp_col]).strip()
                if (ftp_col and pd.notna(row[ftp_col]))
                else f"http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{qtd}/{qtd}.all.tsv.gz"
            )
            return qtd, tname, n_val, url
    return None


def main():
    t0 = time.time()
    con = duckdb.connect()
    genes_df = con.execute(
        f"SELECT gene_symbol, ensembl_gene_id, chrom, cis_start_500kb, cis_end_500kb "
        f"FROM read_parquet('{DATA_DIR / 'druggable_cis_genes.parquet'}')"
    ).df().set_index("gene_symbol")

    meta_df = v12.resolve_gtex_datasets()
    new_records = []

    for label, gene, fg_code, n_cases, n_ctrl, t_pats in MATCHED_LOCI:
        g = genes_df.loc[gene]
        ensg = str(g["ensembl_gene_id"]).split(".")[0]
        chrom = str(g["chrom"]).replace("chr", "")
        region = f"{chrom}:{int(g['cis_start_500kb'])}-{int(g['cis_end_500kb'])}"

        hit = find_exact_gtex_dataset(meta_df, t_pats)
        if not hit:
            print(f"\n=== {label}: No GTEx v8 metadata match for {t_pats} — skipping ===")
            continue
        qtd, tname, n_eqtl, eqtl_url = hit
        fg_url = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{fg_code}.gz"
        print(f"\n=== {label} | {gene} ({ensg}) | {region} | {fg_code} x {qtd} [{tname}, N={n_eqtl}] ===")

        try:
            fg_hdr, fg_rows = v12.tabix_query(fg_url, region)
            eq_hdr, eq_rows = v12.tabix_query(eqtl_url, region)
        except Exception as e:
            print(f"  [WARN] Fetch error: {e}")
            new_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "qtd": qtd, "tissue": tname, "status": f"FETCH_ERROR: {e}"})
            continue

        fg_idx = {c: i for i, c in enumerate(fg_hdr)}
        eq_idx = {c: i for i, c in enumerate(eq_hdr)}

        fg_map = {}
        for r in fg_rows:
            try:
                pos = int(r[fg_idx["pos"]])
                ref, alt = r[fg_idx["ref"]].upper(), r[fg_idx["alt"]].upper()
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                beta, se = float(r[fg_idx["beta"]]), float(r[fg_idx["sebeta"]])
                pval, af = float(r[fg_idx["pval"]]), float(r[fg_idx["af_alt"]])
                if not (se > 0 and math.isfinite(beta) and math.isfinite(se) and 0.005 < af < 0.995):
                    continue
                if v12.is_palindrome(ref, alt) and 0.42 <= af <= 0.58:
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
                if r[eq_idx[gene_col]].split(".")[0] != ensg:
                    continue
                pos = int(r[eq_idx["position"]])
                ref, alt = r[eq_idx["ref"]].upper(), r[eq_idx["alt"]].upper()
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                b_eq, s_eq = float(r[eq_idx["beta"]]), float(r[eq_idx["se"]])
                p_eq, maf = float(r[eq_idx["pvalue"]]), float(r[eq_idx["maf"]])
                if not (s_eq > 0 and math.isfinite(b_eq) and math.isfinite(s_eq) and 0.005 < maf < 0.501):
                    continue
                if v12.is_palindrome(ref, alt) and 0.42 <= maf <= 0.58:
                    continue
                if (pos, ref, alt) in fg_map:
                    b_gw, s_gw, _, p_gw, rsid = fg_map[(pos, ref, alt)]
                    b_eq_aligned = b_eq
                elif (pos, alt, ref) in fg_map:
                    b_gw, s_gw, _, p_gw, rsid = fg_map[(pos, alt, ref)]
                    b_eq_aligned = -b_eq
                else:
                    continue
                snp_id = f"{chrom}_{pos}_{ref}_{alt}"
                if snp_id not in harmonized or p_eq < harmonized[snp_id]["p_eqtl"]:
                    harmonized[snp_id] = {
                        "snp": snp_id, "rsid": rsid, "beta_gwas": b_gw, "se_gwas": s_gw,
                        "p_gwas": p_gw, "beta_eqtl": b_eq_aligned, "se_eqtl": s_eq,
                        "p_eqtl": p_eq, "maf": min(max(maf, 0.006), 0.499),
                    }
            except (ValueError, IndexError, KeyError):
                continue

        hdf = pd.DataFrame(list(harmonized.values()))
        print(f"  Harmonized biallelic ±500 kb SNPs: {len(hdf):,}")
        if len(hdf) < 50:
            new_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "qtd": qtd, "tissue": tname, "n_snps": len(hdf), "status": "INSUFFICIENT_SNPS"})
            continue

        with tempfile.TemporaryDirectory() as td:
            in_tsv, out_tsv = Path(td) / "harm.tsv", Path(td) / "coloc_grid.tsv"
            hdf.to_csv(in_tsv, sep="\t", index=False)
            case_prop = n_cases / float(n_cases + n_ctrl)
            subprocess.check_call([
                "Rscript", str(v12.R_SCRIPT), str(in_tsv), str(out_tsv),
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
        wald_or, ci2_lo, ci2_hi = math.exp(wald_b), math.exp(wald_b - 1.96 * se2), math.exp(wald_b + 1.96 * se2)

        for _, row in grid.iterrows():
            print(
                f"    p12={row['p12']:.0e} | nSNPs={int(row['nsnps']):4d} | "
                f"PP.H4={row['PP_H4']:.4f} | PP.H3={row['PP_H3']:.4f} | BF_H4/H3={row['BF_H4_H3']:.2f}"
            )
        print(
            f"    Lead IV {iv['rsid']} ({iv['snp']}) | F={f_stat:.1f} | p_eQTL={iv['p_eqtl']:.2e} | "
            f"p_GWAS={iv['p_gwas']:.2e} | Wald OR/SD={wald_or:.3f} (2nd-ord 95% CI [{ci2_lo:.3f}, {ci2_hi:.3f}])"
        )

        new_records.append({
            "locus": label, "gene": gene, "ensembl_id": ensg, "fg_code": fg_code,
            "qtd": qtd, "tissue": tname, "n_eqtl": n_eqtl, "n_snps": int(len(hdf)),
            "status": "OK", "prior_grid": grid.to_dict(orient="records"),
            "lead_iv": {
                "snp": iv["snp"], "rsid": str(iv["rsid"]), "f_stat": round(float(f_stat), 2),
                "p_eqtl": float(iv["p_eqtl"]), "p_gwas": float(iv["p_gwas"]),
                "wald_or": round(float(wald_or), 4), "wald_ci2_lo": round(float(ci2_lo), 4),
                "wald_ci2_hi": round(float(ci2_hi), 4),
            },
        })

    base_path = AUDIT_DIR / "v1_12_untruncated_coloc_grid.json"
    base_data = json.loads(base_path.read_text()) if base_path.exists() else {"loci": []}
    merged = {"loci": base_data.get("loci", []) + new_records, "elapsed_sec_ext": round(time.time() - t0, 1)}
    out_path = AUDIT_DIR / "v1_12_untruncated_coloc_grid_combined.json"
    out_path.write_text(json.dumps(merged, indent=2))
    print(f"\nSaved combined untruncated coloc prior-sensitivity audit ({len(merged['loci'])} loci) to {out_path} ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
