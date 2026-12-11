import os
import io
import re
import gzip
import subprocess
import requests
import numpy as np
import pandas as pd
import anndata as ad
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

os.makedirs("data/snapshots", exist_ok=True)
os.makedirs("results/v2_audit", exist_ok=True)

def to_dense_array(x):
    if hasattr(x, "toarray"):
        return np.asarray(x.toarray())
    return np.asarray(x)

print("=== PART 1: GTEx v8 BULK THYROID MEDIAN TPM ===")
tpm_rows = []
for sym in ["NR3C2", "HSD11B2", "HSD11B1", "S1PR4", "S1PR1", "PAX8", "TG", "TPO", "PDE8B"]:
    r = requests.get("https://gtexportal.org/api/v2/reference/gene", params={"geneId": sym, "genomeBuild": "GRCh38/hg38"}, timeout=30).json()
    hits = [x for x in r.get("data", []) if x.get("geneSymbol") == sym]
    if not hits:
        continue
    gid = hits[0]["gencodeId"]
    mr = requests.get(
        "https://gtexportal.org/api/v2/expression/medianGeneExpression",
        params={"gencodeId": gid, "datasetId": "gtex_v8"},
        timeout=30,
    ).json()
    data = mr.get("data", [])
    thy = [d["median"] for d in data if d.get("tissueSiteDetailId") == "Thyroid"]
    kid = [d["median"] for d in data if d.get("tissueSiteDetailId") == "Kidney_Cortex"]
    bld = [d["median"] for d in data if d.get("tissueSiteDetailId") == "Whole_Blood"]
    tpm_rows.append({
        "gene": sym, "gencodeId": gid,
        "Thyroid_TPM": round(float(thy[0]), 2) if thy else np.nan,
        "Kidney_Cortex_TPM": round(float(kid[0]), 2) if kid else np.nan,
        "Whole_Blood_TPM": round(float(bld[0]), 2) if bld else np.nan,
    })
df_tpm = pd.DataFrame(tpm_rows)
df_tpm.to_csv("results/v2_audit/gtex_v8_median_tpm.csv", index=False)
print(df_tpm.to_string(index=False))

print("\n=== PART 2: PREPARING GSE138198 & GSE29315 FOR FULL-ARRAY R limma ===")

def download_geo_matrix(gse_id):
    prefix = gse_id[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse_id}/matrix/{gse_id}_series_matrix.txt.gz"
    r = requests.get(url, timeout=90)
    r.raise_for_status()
    meta_lines, data_lines, in_table, gpl_id = [], [], False, None
    with gzip.open(io.BytesIO(r.content), "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.strip()
            if s.startswith("!Series_platform_id"):
                gpl_id = s.split("\t")[1].strip('"')
            elif s.startswith("!Sample_"):
                meta_lines.append(s)
            elif s.startswith("!series_matrix_table_begin"):
                in_table = True
            elif s.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                data_lines.append(s)
    meta, c_idx = {}, 0
    for ml in meta_lines:
        parts = [p.strip('"') for p in ml.split("\t")]
        k, v = parts[0], parts[1:]
        if k in ["!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1"]:
            meta[k.replace("!Sample_", "")] = v
        elif k == "!Sample_characteristics_ch1":
            meta[f"char_{c_idx}"] = v
            c_idx += 1
    df_meta = pd.DataFrame(meta)
    df_expr = pd.read_csv(io.StringIO("\n".join(data_lines)), sep="\t", index_col=0)
    df_expr.index = df_expr.index.astype(str).str.strip('"')
    df_expr.columns = [str(c).strip('"') for c in df_expr.columns]
    if np.nanpercentile(df_expr.values, 99) > 50:
        df_expr = np.log2(np.clip(df_expr, 1.0, None))
    return gpl_id, df_meta, df_expr

def fetch_gpl_map(gpl_id):
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl_id}&targ=self&form=text&view=full"
    probe_map, in_tbl, header, sym_i, asgn_i = {}, False, None, None, None
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        for line in r.iter_lines(decode_unicode=True):
            if not line:
                continue
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if not in_tbl:
                continue
            parts = line.split("\t")
            if header is None:
                header = [h.lower().strip() for h in parts]
                for i, h in enumerate(header):
                    if h in ["gene symbol", "symbol", "gene_symbol"]:
                        sym_i = i
                    if h == "gene_assignment":
                        asgn_i = i
                continue
            pid = parts[0].strip()
            sym = None
            if sym_i is not None and sym_i < len(parts):
                toks = [t.strip() for t in re.split(r"///", parts[sym_i]) if t.strip() and t.strip() != "---"]
                if len(toks) == 1:
                    sym = toks[0]
            if not sym and asgn_i is not None and asgn_i < len(parts):
                syms = []
                for entry in parts[asgn_i].split("///"):
                    fields = [f.strip() for f in entry.split("//")]
                    if len(fields) >= 2 and fields[1] and fields[1] != "---":
                        syms.append(fields[1])
                uniq_syms = list(dict.fromkeys(syms))
                if len(uniq_syms) == 1:
                    sym = uniq_syms[0]
            if sym:
                probe_map[pid] = sym
    return probe_map

for gse in ["GSE138198", "GSE29315"]:
    gpl, meta, expr = download_geo_matrix(gse)
    print(f"\n[{gse}] Platform={gpl} | Samples={len(meta)} | Probes={expr.shape[0]}")
    meta["all_text"] = meta.astype(str).agg(" | ".join, axis=1).str.upper()
    if gse == "GSE138198":
        meta["group"] = "Other"
        meta.loc[meta["title"].str.upper().str.contains("HT") & ~meta["title"].str.upper().str.contains("PTC"), "group"] = "HT"
        meta.loc[meta["title"].str.upper().str.contains("TN|NORMAL"), "group"] = "Ctrl"
    else:
        meta["group"] = "Other"
        meta.loc[meta["all_text"].str.contains("HASHIMOTO|LYMPHOCYTIC THYROIDITIS"), "group"] = "HT"
        meta.loc[meta["all_text"].str.contains("HYPERPLASIA"), "group"] = "Ctrl"
    show_cols = [c for c in meta.columns if c != "all_text"]
    print(meta[show_cols].to_string(index=False))

    pmap = fetch_gpl_map(gpl)
    sub_e = expr.loc[expr.index.isin(pmap.keys())].copy()
    sub_e["gene"] = sub_e.index.map(pmap)
    gene_e = sub_e.groupby("gene").mean()

    for ref_g in ["PAX8", "TG", "TPO"]:
        if "NR3C2" in gene_e.index and ref_g in gene_e.index:
            gene_e.loc[f"NR3C2_minus_{ref_g}"] = gene_e.loc["NR3C2"] - gene_e.loc[ref_g]

    keep_meta = meta[meta["group"].isin(["HT", "Ctrl"])][["geo_accession", "group"]].copy()
    keep_meta.to_csv(f"results/v2_audit/{gse}_pheno.csv", index=False)
    gene_e[keep_meta["geo_accession"].tolist()].to_csv(f"results/v2_audit/{gse}_gene_expr.csv")

print("\nRunning official R limma empirical Bayes + BH FDR...")
subprocess.run(["Rscript", "scripts/v2_03b_limma_bulk.R"], check=True)

print("\n=== PART 3: GSE184362 LIBRARY-SIZE & DONOR-ADJUSTED CO-EXPRESSION AUDIT ===")
adata = ad.read_h5ad("data/processed/thyroid_paratumor_qc.h5ad")

desc_rows = []
for pat, grp in adata.obs.groupby("patient", observed=True):
    for ct in ["Thyrocyte", "T_NK_cell", "B_Plasma", "Myeloid", "Endo_Stroma"]:
        m = (adata.obs["patient"] == pat) & (adata.obs["cell_type"] == ct)
        n_c = int(m.sum())
        if n_c == 0:
            continue
        sub = to_dense_array(adata[m, ["NR3C2", "HSD11B2", "S1PR4", "S1PR1"]].X)
        desc_rows.append({
            "patient": pat, "cell_type": ct, "n_cells": n_c,
            "median_UMI": round(float(np.median(adata.obs.loc[m, "total_counts"])), 0),
            "NR3C2_pct": round(float((sub[:, 0] > 0).mean() * 100), 1),
            "HSD11B2_pct": round(float((sub[:, 1] > 0).mean() * 100), 1),
            "S1PR4_pct": round(float((sub[:, 2] > 0).mean() * 100), 1),
            "S1PR1_pct": round(float((sub[:, 3] > 0).mean() * 100), 1),
        })
df_desc = pd.DataFrame(desc_rows)
df_desc.to_csv("results/v2_audit/gse184362_per_donor_descriptive.csv", index=False)
print(df_desc[df_desc["cell_type"].isin(["Thyrocyte", "T_NK_cell", "Myeloid"])].to_string(index=False))

def adjusted_coexpr(ct, target, markers, min_cells=100):
    sub = adata[adata.obs["cell_type"] == ct]
    vc = sub.obs["patient"].value_counts()
    valid_pats = vc[vc >= min_cells].index.tolist()
    sub = sub[sub.obs["patient"].isin(valid_pats)]
    t_expr = to_dense_array(sub[:, target].X).ravel()
    t_pos = (t_expr > 0).astype(float)

    umi_pos = float(np.median(sub.obs["total_counts"].values[t_pos == 1]))
    umi_neg = float(np.median(sub.obs["total_counts"].values[t_pos == 0]))
    print(f"\n--- Adjusted Co-Expression: {target}+ (n={int(t_pos.sum())}, medUMI={umi_pos:.0f}) vs {target}- (n={int((t_pos==0).sum())}, medUMI={umi_neg:.0f}) in {ct} ({len(valid_pats)} donors) ---")

    cov_df = pd.DataFrame({
        "target_pos": t_pos,
        "log_umi": np.log1p(sub.obs["total_counts"].values),
        "log_genes": np.log1p(sub.obs["n_genes_by_counts"].values),
        "pct_mt": sub.obs["pct_counts_mt"].values,
    }, index=sub.obs_names)
    pat_dummies = pd.get_dummies(sub.obs["patient"], drop_first=True, dtype=float)
    X = sm.add_constant(pd.concat([cov_df, pat_dummies], axis=1))

    rows = []
    for g in markers:
        if g not in sub.var_names or g == target:
            continue
        y = to_dense_array(sub[:, g].X).ravel()
        unadj_diff = float(y[t_pos == 1].mean() - y[t_pos == 0].mean())
        fit = sm.OLS(y, X).fit(cov_type="HC3")
        rows.append({
            "cell_type": ct, "target": target, "marker": g,
            "unadj_diff_log1p": round(unadj_diff, 4),
            "adj_beta": round(float(fit.params["target_pos"]), 4),
            "adj_se": round(float(fit.bse["target_pos"]), 4),
            "adj_p": float(fit.pvalues["target_pos"]),
        })
    res = pd.DataFrame(rows)
    res["adj_fdr"] = multipletests(res["adj_p"], method="fdr_bh")[1]
    res["adj_p"] = res["adj_p"].map(lambda x: f"{x:.2e}")
    res["adj_fdr"] = res["adj_fdr"].map(lambda x: f"{x:.2e}")
    print(res.sort_values("adj_beta", ascending=False).to_string(index=False))
    return res

adj_all = pd.concat([
    adjusted_coexpr("Thyrocyte", "NR3C2", ["HLA-DRA", "HLA-DPA1", "CD74", "FAS", "BAX", "ATP1A1", "TG", "TPO", "PAX8", "TSHR", "HSD11B2", "SGK1", "FKBP5"]),
    adjusted_coexpr("T_NK_cell", "S1PR4", ["S1PR1", "KLF2", "TCF7", "GZMB", "PRF1", "IL7R", "SELL", "CCR7", "PDCD1", "CTLA4", "CXCL13"]),
    adjusted_coexpr("Myeloid",   "S1PR4", ["FCN1", "IL1B", "CXCL10", "CD86", "CD68", "C1QA", "APOE", "S100A8", "S100A9"], min_cells=50),
], ignore_index=True)
adj_all.to_csv("results/v2_audit/gse184362_umi_donor_adjusted_coexpr.csv", index=False)
