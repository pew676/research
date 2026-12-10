import os
import gzip
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats
import anndata as ad

TARGETS = ["S1PR4", "NR3C2", "PDE8B", "ITK", "TBXAS1", "PDE4A", "TYK2", "JAK1"]

print("==========================================================")
print("PART 1: WITHIN-CELL-TYPE DIFFERENTIAL EXPRESSION (NO PROPORTION BIAS)")
print("==========================================================")
adata = ad.read_h5ad("data/processed/thyroid_paratumor_qc.h5ad")

def run_within_ct_de(cell_type, ht_pats, ctrl_pats, genes):
    rows = []
    m_ht = (adata.obs["cell_type"] == cell_type) & (adata.obs["patient"].isin(ht_pats))
    m_ct = (adata.obs["cell_type"] == cell_type) & (adata.obs["patient"].isin(ctrl_pats))
    n_ht, n_ct = int(m_ht.sum()), int(m_ct.sum())
    for g in genes:
        if g not in adata.var_names:
            continue
        x_ht = np.asarray(adata[m_ht, g].X.todense()).ravel()
        x_ct = np.asarray(adata[m_ct, g].X.todense()).ravel()
        mean_ht, mean_ct = float(x_ht.mean()), float(x_ct.mean())
        pct_ht, pct_ct = float((x_ht > 0).mean() * 100), float((x_ct > 0).mean() * 100)
        fc = (mean_ht + 1e-4) / (mean_ct + 1e-4)
        _, pval = stats.mannwhitneyu(x_ht, x_ct, alternative="two-sided")
        rows.append({
            "cell_type": cell_type, "gene": g,
            "n_HT": n_ht, "n_Ctrl": n_ct,
            "pct_HT": round(pct_ht, 1), "pct_Ctrl": round(pct_ct, 1),
            "mean_HT": round(mean_ht, 3), "mean_Ctrl": round(mean_ct, 3),
            "ratio_HT_vs_Ctrl": round(fc, 2),
            "p_val": f"{pval:.2e}"
        })
    return pd.DataFrame(rows)

de_tables = [
    run_within_ct_de("Thyrocyte", ["Patient_8", "Patient_9"], ["Patient_5"], ["NR3C2", "PDE8B", "PDE4A", "JAK1", "TYK2"]),
    run_within_ct_de("T_NK_cell", ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], ["Patient_5"], ["S1PR4", "ITK", "JAK1", "TYK2", "PDE4A"]),
    run_within_ct_de("B_Plasma",  ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], ["Patient_8"], ["S1PR4", "JAK1", "TYK2"]),
    run_within_ct_de("Myeloid",   ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], ["Patient_5"], ["S1PR4", "TBXAS1", "PDE4A", "TYK2", "JAK1"]),
]
df_de = pd.concat(de_tables, ignore_index=True)
df_de.to_csv("results/tables/within_celltype_DE.csv", index=False)
print(df_de.to_string(index=False))
del adata

print("\n==========================================================")
print("PART 2: RESOLVING GENE COORDINATES & GTEx v8 cis-eQTLs")
print("==========================================================")
gene_meta = {}
eqtl_rows = []

for sym in TARGETS:
    r = requests.get(
        "https://gtexportal.org/api/v2/reference/gene",
        params={"geneId": sym, "genomeBuild": "GRCh38/hg38"},
        timeout=30
    ).json()
    hits = [x for x in r.get("data", []) if x.get("geneSymbol") == sym]
    if not hits:
        print(f"  WARNING: Could not resolve {sym} in GTEx")
        continue
    info = hits[0]
    gid = info["gencodeId"]
    chrom = str(info["chromosome"]).replace("chr", "")
    start, end = int(info["start"]), int(info["end"])
    gene_meta[sym] = {"gencodeId": gid, "chr": chrom, "start": start, "end": end}
    print(f"  {sym:7s} -> {gid} | chr{chrom}:{start:,}-{end:,}")

    for tissue in ["Thyroid", "Whole_Blood"]:
        er = requests.get(
            "https://gtexportal.org/api/v2/association/singleTissueEqtl",
            params={"gencodeId": gid, "tissueSiteDetailId": tissue, "datasetId": "gtex_v8", "itemsPerPage": 250},
            timeout=30
        ).json()
        data = er.get("data", [])
        for row in data:
            vid = row.get("variantId", "")
            parts = vid.split("_")
            if len(parts) < 4:
                continue
            eqtl_rows.append({
                "gene": sym,
                "tissue": tissue,
                "chr": parts[0].replace("chr", ""),
                "pos": int(parts[1]),
                "ref": parts[2].upper(),
                "alt": parts[3].upper(),
                "rsid": row.get("snpId") or "",
                "eqtl_beta": float(row["nes"]),
                "eqtl_p": float(row["pValue"]),
            })

df_eqtl = pd.DataFrame(eqtl_rows)
df_eqtl.to_csv("results/tables/gtex_cis_eqtls.csv", index=False)
print(f"\nFetched {len(df_eqtl):,} significant GTEx v8 cis-eQTLs across Thyroid & Whole_Blood:")
if not df_eqtl.empty:
    print(df_eqtl.groupby(["gene", "tissue"]).size().unstack(fill_value=0).to_string())

print("\n==========================================================")
print("PART 3: DOWNLOADING 2026 NATURE GENETICS HT GWAS (436.9 MB)")
print("==========================================================")
gwas_path = "data/raw/GCST90627771.h.tsv.gz"
gwas_url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90627001-GCST90628000/GCST90627771/harmonised/GCST90627771.h.tsv.gz"

if not os.path.exists(gwas_path) or os.path.getsize(gwas_path) < 400_000_000:
    print("  Downloading harmonised GWAS summary statistics (takes ~20-40s)...")
    with requests.get(gwas_url, stream=True, timeout=300) as resp:
        resp.raise_for_status()
        with open(gwas_path, "wb") as f:
            for chunk in resp.iter_content(chunk_size=4 * 1024 * 1024):
                f.write(chunk)
    print(f"  Done! Size: {os.path.getsize(gwas_path)/(1024*1024):.1f} MB")
else:
    print(f"  Cached: {gwas_path} ({os.path.getsize(gwas_path)/(1024*1024):.1f} MB)")

# Inspect GWAS columns dynamically
with gzip.open(gwas_path, "rt") as f:
    header = f.readline().strip().split("\t")
print("  GWAS Header columns:", header)

def pick_col(candidates):
    for c in candidates:
        if c in header:
            return c
    return None

c_chr  = pick_col(["chromosome", "hm_chrom", "chr"])
c_pos  = pick_col(["base_pair_location", "hm_pos", "pos"])
c_ea   = pick_col(["effect_allele", "hm_effect_allele"])
c_oa   = pick_col(["other_allele", "hm_other_allele"])
c_beta = pick_col(["beta", "hm_beta"])
c_se   = pick_col(["standard_error", "se"])
c_p    = pick_col(["p_value", "p"])
c_rsid = pick_col(["rsid", "hm_rsid", "variant_id"])
c_eaf  = pick_col(["effect_allele_frequency", "hm_effect_allele_frequency"])

use_cols = [c for c in [c_chr, c_pos, c_ea, c_oa, c_beta, c_se, c_p, c_rsid, c_eaf] if c]
print(f"  Mapped columns -> chr:{c_chr}, pos:{c_pos}, ea:{c_ea}, oa:{c_oa}, beta:{c_beta}, se:{c_se}, p:{c_p}")

# Stream GWAS in chunks and slice ONLY ±500kb around our 8 target genes
PAD = 500_000
windows = [(sym, m["chr"], max(1, m["start"] - PAD), m["end"] + PAD) for sym, m in gene_meta.items()]
target_chroms = set(w[1] for w in windows)

cis_chunks = []
print("  Streaming GWAS to extract ±500kb cis-windows for all 8 targets...")
for chunk in pd.read_csv(gwas_path, sep="\t", usecols=use_cols, chunksize=500_000, low_memory=False):
    chunk[c_chr] = chunk[c_chr].astype(str).str.replace("chr", "", regex=False)
    sub = chunk[chunk[c_chr].isin(target_chroms)]
    if sub.empty:
        continue
    pos_num = pd.to_numeric(sub[c_pos], errors="coerce")
    for sym, ch, lo, hi in windows:
        m = (sub[c_chr] == ch) & (pos_num >= lo) & (pos_num <= hi)
        if m.any():
            hit = sub.loc[m].copy()
            hit["target_gene"] = sym
            cis_chunks.append(hit)

df_cis = pd.concat(cis_chunks, ignore_index=True)
df_cis = df_cis.rename(columns={
    c_chr: "chr", c_pos: "pos", c_ea: "ea", c_oa: "oa",
    c_beta: "gwas_beta", c_se: "gwas_se", c_p: "gwas_p"
})
if c_rsid:
    df_cis = df_cis.rename(columns={c_rsid: "rsid"})
if c_eaf:
    df_cis = df_cis.rename(columns={c_eaf: "eaf"})

df_cis["pos"] = pd.to_numeric(df_cis["pos"], errors="coerce")
df_cis["gwas_beta"] = pd.to_numeric(df_cis["gwas_beta"], errors="coerce")
df_cis["gwas_se"] = pd.to_numeric(df_cis["gwas_se"], errors="coerce")
df_cis["gwas_p"] = pd.to_numeric(df_cis["gwas_p"], errors="coerce")
df_cis["ea"] = df_cis["ea"].astype(str).str.upper()
df_cis["oa"] = df_cis["oa"].astype(str).str.upper()
df_cis.to_csv("data/processed/ht_gwas_cis_windows.tsv.gz", sep="\t", index=False, compression="gzip")
print(f"  Saved {len(df_cis):,} cis-window GWAS variants -> data/processed/ht_gwas_cis_windows.tsv.gz")

print("\n==========================================================")
print("PART 4: CAUSAL DIRECTION VERDICT (cis-eQTL WALD RATIO ON 2026 HT GWAS)")
print("==========================================================")
# First check peak GWAS signal inside each gene's ±500kb window
print("\nA. Peak 2026 Hashimoto's GWAS Signal Within ±500kb of Each Target:")
peak_rows = []
for sym in TARGETS:
    s = df_cis[df_cis["target_gene"] == sym].dropna(subset=["gwas_p"])
    if s.empty:
        continue
    best = s.loc[s["gwas_p"].idxmin()]
    peak_rows.append({
        "gene": sym,
        "n_snps_in_window": len(s),
        "lead_rsid": best.get("rsid", ""),
        "chr_pos": f"{best['chr']}:{int(best['pos'])}",
        "alleles": f"{best['ea']}/{best['oa']}",
        "gwas_beta": round(float(best["gwas_beta"]), 4),
        "gwas_p": f"{float(best['gwas_p']):.2e}",
    })
print(pd.DataFrame(peak_rows).to_string(index=False))

# Harmonize GTEx cis-eQTLs with GWAS by (chr, pos, alleles)
# Note: in GTEx singleTissueEqtl, 'nes' is effect of ALT allele relative to REF allele.
mr_rows = []
if not df_eqtl.empty:
    merged = df_eqtl.merge(
        df_cis,
        left_on=["gene", "chr", "pos"],
        right_on=["target_gene", "chr", "pos"],
        how="inner",
        suffixes=("_eqtl", "_gwas")
    )

    aligned = []
    for _, r in merged.iterrows():
        # Match ALT/REF to EA/OA
        if r["alt"] == r["ea"] and r["ref"] == r["oa"]:
            g_beta = r["gwas_beta"]
        elif r["alt"] == r["oa"] and r["ref"] == r["ea"]:
            g_beta = -r["gwas_beta"]
        else:
            continue
        aligned.append({
            "gene": r["gene"],
            "tissue": r["tissue"],
            "rsid": r["rsid_eqtl"] or r.get("rsid_gwas", ""),
            "chr_pos": f"{r['chr']}:{int(r['pos'])}",
            "alt_ref": f"{r['alt']}/{r['ref']}",
            "eqtl_beta": r["eqtl_beta"],
            "eqtl_p": r["eqtl_p"],
            "gwas_beta_aligned": g_beta,
            "gwas_se": r["gwas_se"],
            "gwas_p": r["gwas_p"],
        })

    df_al = pd.DataFrame(aligned)
    df_al.to_csv("results/tables/harmonized_eqtl_gwas.csv", index=False)

    for (sym, tis), grp in df_al.groupby(["gene", "tissue"]):
        # Pick top (strongest) cis-eQTL instrument for lead Wald ratio
        top = grp.loc[grp["eqtl_p"].idxmin()]
        wald_b = top["gwas_beta_aligned"] / top["eqtl_beta"]
        wald_se = abs(top["gwas_se"] / top["eqtl_beta"])
        z = wald_b / wald_se
        p_mr = 2 * stats.norm.sf(abs(z))
        or_val = np.exp(wald_b)
        ci_lo = np.exp(wald_b - 1.96 * wald_se)
        ci_hi = np.exp(wald_b + 1.96 * wald_se)

        if p_mr < 0.05:
            verdict = "INHIBITOR/ANTAGONIST PROTECTS" if wald_b > 0 else "AGONIST PROTECTS (INHIBITOR HARMS!)"
        else:
            verdict = "NULL / NO DIRECT eQTL SIGNAL"

        mr_rows.append({
            "gene": sym,
            "tissue": tis,
            "top_eqtl": top["rsid"] or top["chr_pos"],
            "eqtl_p": f"{top['eqtl_p']:.1e}",
            "gwas_p": f"{top['gwas_p']:.1e}",
            "OR_per_SD_expr": round(float(or_val), 3),
            "CI_95": f"[{ci_lo:.2f}-{ci_hi:.2f}]",
            "MR_p": f"{p_mr:.2e}",
            "THERAPEUTIC_VERDICT": verdict,
        })

df_mr = pd.DataFrame(mr_rows).sort_values(["gene", "tissue"])
df_mr.to_csv("results/tables/cis_eqtl_mr_verdict.csv", index=False)
print("\nB. CAUSAL DIRECTION VERDICT (Higher Expression -> HT Risk):")
if not df_mr.empty:
    print(df_mr.to_string(index=False))
else:
    print("No matched cis-eQTLs found in GTEx top-250 table.")
