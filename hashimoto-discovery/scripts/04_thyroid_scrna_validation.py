import os
import re
import gc
import gzip
import requests
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread
import scanpy as sc
import anndata as ad

sc.settings.verbosity = 1

def read_10x_safe(sdir):
    bc_path = os.path.join(sdir, "barcodes.tsv.gz")
    ft_path = os.path.join(sdir, "features.tsv.gz")
    mx_path = os.path.join(sdir, "matrix.mtx.gz")

    barcodes = pd.read_csv(bc_path, sep="\t", header=None, dtype=str)[0].tolist()
    feats = pd.read_csv(ft_path, sep="\t", header=None, dtype=str)

    if feats.shape[1] >= 2:
        gene_ids = feats[0].tolist()
        gene_symbols = feats[1].tolist()
    else:
        gene_ids = feats[0].tolist()
        gene_symbols = feats[0].tolist()

    with gzip.open(mx_path, "rb") as f:
        mat = mmread(f).T.tocsr().astype(np.float32)

    a = ad.AnnData(X=mat)
    a.obs_names = barcodes
    a.var_names = gene_symbols
    a.var["gene_ids"] = gene_ids
    a.var_names_make_unique()
    return a

print("==========================================")
print("1. DOWNLOADING & LOADING 6 THYROID PARATUMOR SAMPLES")
print("==========================================")
PARATUMORS = {
    "GSM5585103": "Patient_1",
    "GSM5585105": "Patient_2",
    "GSM5585108": "Patient_3",
    "GSM5585113": "Patient_5",
    "GSM5585118": "Patient_8",
    "GSM5585120": "Patient_9",
}

base_dir = "data/raw/gse184362"
os.makedirs(base_dir, exist_ok=True)

adatas = []
for gsm, pat in PARATUMORS.items():
    sdir = os.path.join(base_dir, gsm)
    os.makedirs(sdir, exist_ok=True)
    needed = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]

    if not all(os.path.exists(os.path.join(sdir, f)) for f in needed):
        suppl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5585nnn/{gsm}/suppl/"
        html = requests.get(suppl_url, timeout=30).text
        remote_files = sorted(set(re.findall(r'href="([^"?/][^"]*)"', html)))
        for std_name in needed:
            match = [rf for rf in remote_files if rf.endswith(std_name)]
            if not match:
                raise RuntimeError(f"Could not find {std_name} in {suppl_url}: {remote_files}")
            dl_url = suppl_url + match[0]
            out_path = os.path.join(sdir, std_name)
            print(f"  Downloading {pat} ({gsm}): {match[0]} ...")
            with requests.get(dl_url, stream=True, timeout=120) as resp:
                resp.raise_for_status()
                with open(out_path, "wb") as f:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
                        f.write(chunk)
    else:
        print(f"  Cached: {pat} ({gsm})")

    a = read_10x_safe(sdir)
    a.obs["gsm"] = gsm
    a.obs["patient"] = pat
    a.obs_names = [f"{pat}_{bc}" for bc in a.obs_names]

    # Per-sample lightweight QC before concatenation (saves RAM)
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    a = a[(a.obs["n_genes_by_counts"] >= 200) & (a.obs["n_genes_by_counts"] <= 6000) & (a.obs["pct_counts_mt"] < 20)].copy()
    print(f"    -> {pat}: {a.n_obs:,} QC-passed cells x {a.n_vars:,} genes")
    adatas.append(a)
    gc.collect()

adata = ad.concat(adatas, join="inner", index_unique=None)
del adatas
gc.collect()

print(f"\nCombined Thyroid Atlas: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

# Normalize & log1p (stays sparse!)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

print("\n==========================================")
print("2. CELL-TYPE ANNOTATION & HT INFILTRATION PROFILE")
print("==========================================")
MARKERS = {
    "Thyrocyte":   ["TG", "TPO", "TSHR", "PAX8", "EPCAM", "KRT18"],
    "T_NK_cell":   ["CD3D", "CD3E", "CD8A", "CD4", "IL7R", "NKG7"],
    "B_Plasma":    ["MS4A1", "CD79A", "CD79B", "MZB1", "IGHG1", "IGKC"],
    "Myeloid":     ["LYZ", "CD68", "C1QA", "S100A8", "S100A9", "FCER1G"],
    "Endo_Stroma": ["PECAM1", "VWF", "PLVAP", "COL1A1", "COL1A2", "DCN"],
}

score_cols = []
for ct, genes in MARKERS.items():
    present = [g for g in genes if g in adata.var_names]
    sub = adata[:, present].X
    mean_expr = np.asarray(sub.mean(axis=1)).ravel()
    adata.obs[f"score_{ct}"] = mean_expr
    score_cols.append(f"score_{ct}")

score_mat = adata.obs[score_cols].values
best_idx = score_mat.argmax(axis=1)
ct_names = list(MARKERS.keys())
adata.obs["cell_type"] = [ct_names[i] if score_mat[r, i] > 0.2 else "Other" for r, i in enumerate(best_idx)]

ht_markers = [g for g in ["CXCL13", "CXCL9", "CXCL10", "IFNG", "CD79A", "MS4A1", "HLA-DRA", "STAT1"] if g in adata.var_names]

pat_summary = []
for pat, grp in adata.obs.groupby("patient", observed=True):
    n = len(grp)
    vc = grp["cell_type"].value_counts(normalize=True) * 100
    immune_pct = vc.get("T_NK_cell", 0) + vc.get("B_Plasma", 0) + vc.get("Myeloid", 0)
    b_pct = vc.get("B_Plasma", 0)
    sub_ht = adata[grp.index, ht_markers].X
    ht_sig = float(np.asarray(sub_ht.mean()).ravel()[0])
    pat_summary.append({
        "patient": pat,
        "cells": n,
        "Thyrocyte_%": round(vc.get("Thyrocyte", 0), 1),
        "T_NK_%": round(vc.get("T_NK_cell", 0), 1),
        "B_Plasma_%": round(b_pct, 1),
        "Myeloid_%": round(vc.get("Myeloid", 0), 1),
        "Stroma_%": round(vc.get("Endo_Stroma", 0), 1),
        "Total_Immune_%": round(immune_pct, 1),
        "HT_Inflam_Score": round(ht_sig, 3),
    })

df_pat = pd.DataFrame(pat_summary).sort_values("B_Plasma_%", ascending=False)
df_pat.to_csv("results/tables/thyroid_patient_infiltration.csv", index=False)
print(df_pat.to_string(index=False))

os.makedirs("data/processed", exist_ok=True)
adata.write_h5ad("data/processed/thyroid_paratumor_qc.h5ad", compression="gzip")
print("\nSaved processed single-cell atlas -> data/processed/thyroid_paratumor_qc.h5ad")

print("\n==========================================")
print("3. TARGET EXPRESSION ACROSS THYROID CELL TYPES")
print("==========================================")
CANDIDATES = [
    "PDE8B", "NR3C2", "CA12", "PDE10A", "S1PR4", "PDE4A",
    "TBXAS1", "PPARG", "CRHR1", "TYK2", "JAK1", "ITK",
    "SH2B3", "CTLA4", "PTPN22", "RNASET2"
]
present_cand = [g for g in CANDIDATES if g in adata.var_names]
missing_cand = [g for g in CANDIDATES if g not in adata.var_names]
if missing_cand:
    print("Not detected in matrix:", missing_cand)

rows = []
for ct in ["Thyrocyte", "T_NK_cell", "B_Plasma", "Myeloid", "Endo_Stroma"]:
    sub = adata[adata.obs["cell_type"] == ct, present_cand].X
    if sub.shape[0] == 0:
        continue
    if sp.issparse(sub):
        pct_pos = np.asarray((sub > 0).mean(axis=0)).ravel() * 100
        mean_exp = np.asarray(sub.mean(axis=0)).ravel()
    else:
        pct_pos = (sub > 0).mean(axis=0) * 100
        mean_exp = sub.mean(axis=0)
    for g, p, m in zip(present_cand, pct_pos, mean_exp):
        rows.append({"gene": g, "cell_type": ct, "pct_expr": round(float(p), 1), "mean_log1p": round(float(m), 3)})

df_ct = pd.DataFrame(rows)
piv_pct = df_ct.pivot(index="gene", columns="cell_type", values="pct_expr").reindex(present_cand)
piv_mean = df_ct.pivot(index="gene", columns="cell_type", values="mean_log1p").reindex(present_cand)
piv_pct.to_csv("results/tables/target_pct_by_celltype.csv")
piv_mean.to_csv("results/tables/target_mean_by_celltype.csv")

print("\n% of Cells Expressing Each Target Gene by Cell Type:")
print(piv_pct[["Thyrocyte", "T_NK_cell", "B_Plasma", "Myeloid", "Endo_Stroma"]].to_string())

print("\nMean Expression (log1p) Across Patients (Ordered High -> Low B-Cell Infiltration):")
pat_order = df_pat["patient"].tolist()
p_rows = []
for pat in pat_order:
    sub = adata[adata.obs["patient"] == pat, present_cand].X
    mean_exp = np.asarray(sub.mean(axis=0)).ravel()
    for g, m in zip(present_cand, mean_exp):
        p_rows.append({"gene": g, "patient": pat, "mean_log1p": round(float(m), 3)})
piv_pat = pd.DataFrame(p_rows).pivot(index="gene", columns="patient", values="mean_log1p").reindex(present_cand)[pat_order]
piv_pat.to_csv("results/tables/target_mean_by_patient.csv")
print(piv_pat.to_string())
