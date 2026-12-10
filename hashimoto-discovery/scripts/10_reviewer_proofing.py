import io
import re
import gzip
import time
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats

HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}
TARGET_GENES = ["NR3C2", "S1PR4", "S1PR1", "KLF2", "FCN1", "IL1B", "GZMB", "HLA-DRA", "HSD11B2", "PAX8", "TG", "TPO", "PDE8B"]

def fetch_gpl_probe_map(gpl_id, want_genes):
    """Stream GEO SOFT platform table to map probe IDs -> target gene symbols cleanly."""
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl_id}&targ=self&form=text&view=full"
    print(f"  Streaming probe annotation for {gpl_id}...")
    want_set = set(want_genes)
    probe_to_gene = {}
    in_table = False
    header = None
    sym_idx = None
    assign_idx = None

    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        for raw_line in r.iter_lines(decode_unicode=True):
            if not raw_line:
                continue
            if raw_line.startswith("!platform_table_begin"):
                in_table = True
                continue
            if raw_line.startswith("!platform_table_end"):
                break
            if not in_table:
                continue
            parts = raw_line.split("\t")
            if header is None:
                header = parts
                lower_h = [h.lower().strip() for h in header]
                for i, h in enumerate(lower_h):
                    if h in ["gene symbol", "symbol", "gene_symbol"]:
                        sym_idx = i
                    if h == "gene_assignment":
                        assign_idx = i
                continue
            pid = parts[0].strip()
            found_gene = None
            if sym_idx is not None and sym_idx < len(parts):
                for tok in re.split(r"[\s/;:,]+", parts[sym_idx]):
                    if tok in want_set:
                        found_gene = tok
                        break
            if not found_gene and assign_idx is not None and assign_idx < len(parts):
                # Format: NM_000901 // NR3C2 // description /// ...
                for m in re.findall(r"//\s*([A-Za-z0-9\-]+)\s*//", parts[assign_idx]):
                    if m in want_set:
                        found_gene = m
                        break
            if found_gene:
                probe_to_gene[pid] = found_gene
    return probe_to_gene

def parse_geo_series_matrix(gse_id):
    prefix = gse_id[:-3] + "nnn"
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse_id}/matrix/{gse_id}_series_matrix.txt.gz"
    print(f"  Downloading {gse_id} series matrix...")
    r = requests.get(url, timeout=90)
    r.raise_for_status()

    meta_lines = []
    data_lines = []
    in_table = False
    gpl_id = None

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

    meta = {}
    c_idx = 0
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
    # Auto log2 if raw microarray scale (> 50)
    if np.nanpercentile(df_expr.values, 99) > 50:
        df_expr = np.log2(np.clip(df_expr, 1.0, None))
    return gpl_id, df_meta, df_expr

def analyze_bulk_cohort(gse_id, ht_mask_fn, ctrl_mask_fn, label_ctrl):
    print(f"\n--- Independent Bulk Cohort: {gse_id} ---")
    gpl_id, df_meta, df_expr = parse_geo_series_matrix(gse_id)
    probe_map = fetch_gpl_probe_map(gpl_id, TARGET_GENES)
    print(f"  Platform: {gpl_id} | Matched probes for target panel: {len(probe_map)}")

    # Classify samples
    df_meta["group"] = "Other"
    df_meta.loc[ht_mask_fn(df_meta), "group"] = "HT"
    df_meta.loc[ctrl_mask_fn(df_meta), "group"] = "Ctrl"

    ht_gsms = df_meta.loc[df_meta["group"] == "HT", "geo_accession"].tolist()
    ct_gsms = df_meta.loc[df_meta["group"] == "Ctrl", "geo_accession"].tolist()
    print(f"  Samples classified -> Pure HT: n={len(ht_gsms)} | {label_ctrl}: n={len(ct_gsms)}")
    for grp_lbl, sub in [("HT", df_meta[df_meta["group"] == "HT"]), (label_ctrl, df_meta[df_meta["group"] == "Ctrl"])]:
        sample_preview = sub["title"].tolist()[:4]
        print(f"    {grp_lbl} examples: {sample_preview}")

    # Collapse probes to gene-level mean expression (log2)
    sub_expr = df_expr.loc[df_expr.index.isin(probe_map.keys())].copy()
    sub_expr["gene"] = sub_expr.index.map(probe_map)
    gene_expr = sub_expr.groupby("gene").mean()

    # Add thyrocyte-normalized NR3C2 ratios (log2(NR3C2) - log2(PAX8) and log2(NR3C2) - log2(TG))
    if "NR3C2" in gene_expr.index and "PAX8" in gene_expr.index:
        gene_expr.loc["NR3C2_norm_PAX8"] = gene_expr.loc["NR3C2"] - gene_expr.loc["PAX8"]
    if "NR3C2" in gene_expr.index and "TG" in gene_expr.index:
        gene_expr.loc["NR3C2_norm_TG"] = gene_expr.loc["NR3C2"] - gene_expr.loc["TG"]
    if "NR3C2" in gene_expr.index and "TPO" in gene_expr.index:
        gene_expr.loc["NR3C2_norm_TPO"] = gene_expr.loc["NR3C2"] - gene_expr.loc["TPO"]

    rows = []
    order = ["S1PR4", "S1PR1", "KLF2", "FCN1", "IL1B", "GZMB", "HLA-DRA",
             "NR3C2", "NR3C2_norm_PAX8", "NR3C2_norm_TG", "NR3C2_norm_TPO", "HSD11B2", "PAX8", "TG", "PDE8B"]
    for g in order:
        if g not in gene_expr.index:
            continue
        x_ht = gene_expr.loc[g, ht_gsms].dropna().values.astype(float)
        x_ct = gene_expr.loc[g, ct_gsms].dropna().values.astype(float)
        diff = float(x_ht.mean() - x_ct.mean())
        _, p_t = stats.ttest_ind(x_ht, x_ct, equal_var=False)
        _, p_u = stats.mannwhitneyu(x_ht, x_ct, alternative="two-sided")
        rows.append({
            "cohort": gse_id, "gene": g,
            "HT_mean_log2": round(float(x_ht.mean()), 2),
            "Ctrl_mean_log2": round(float(x_ct.mean()), 2),
            "log2FC": round(diff, 2),
            "fold_change": round(float(2 ** diff), 2),
            "welch_p": f"{p_t:.2e}",
            "mwu_p": f"{p_u:.2e}",
        })
    df_res = pd.DataFrame(rows)
    print(df_res.to_string(index=False))
    return df_res

print("==========================================================")
print("PART 1: INDEPENDENT BULK HUMAN THYROID REPLICATION")
print("==========================================================")
bulk_tables = []

# Cohort 1: GSE138198 (13 pure HT vs 3 Normal Thyroid)
try:
    df_138 = analyze_bulk_cohort(
        "GSE138198",
        ht_mask_fn=lambda m: m["title"].str.upper().str.contains("HT") & ~m["title"].str.upper().str.contains("PTC"),
        ctrl_mask_fn=lambda m: m["title"].str.upper().str.contains("TN|NORMAL"),
        label_ctrl="Normal_Thyroid"
    )
    bulk_tables.append(df_138)
except Exception as e:
    print("  GSE138198 error:", e)

# Cohort 2: GSE29315 (6 pure HT vs 8 Thyroid Hyperplasia)
try:
    df_293 = analyze_bulk_cohort(
        "GSE29315",
        ht_mask_fn=lambda m: m["title"].str.upper().str.contains("HASHIMOTO|HT") | m["source_name_ch1"].str.upper().str.contains("HASHIMOTO"),
        ctrl_mask_fn=lambda m: m["title"].str.upper().str.contains("HYPERPLASIA|TH_") | m["source_name_ch1"].str.upper().str.contains("HYPERPLASIA"),
        label_ctrl="Thyroid_Hyperplasia"
    )
    bulk_tables.append(df_293)
except Exception as e:
    print("  GSE29315 error:", e)

if bulk_tables:
    pd.concat(bulk_tables, ignore_index=True).to_csv("results/tables/bulk_thyroid_replication.csv", index=False)

print("\n==========================================================")
print("PART 2: MULTI-SNP LD-CLUMPED SENSITIVITY MR (NR3C2 & PDE8B)")
print("==========================================================")
df_al = pd.read_csv("results/tables/harmonized_eqtl_finngen_ht.csv")

def clump_ensembl_eur(df_gene, r2_thresh=0.10):
    """Greedy LD clumping via 1000G Phase 3 EUR on Ensembl REST API."""
    sub = df_gene.copy()
    # Keep valid rsIDs and compute eQTL SE & F-stat
    sub = sub[sub["rsid"].astype(str).str.startswith("rs")].copy()
    sub["z_eqtl"] = stats.norm.isf(np.clip(sub["eqtl_p"].values, 1e-300, 1.0) / 2.0)
    sub["eqtl_se"] = np.abs(sub["eqtl_beta"].values) / np.maximum(sub["z_eqtl"].values, 1e-6)
    sub["F_stat"] = (sub["eqtl_beta"].values / sub["eqtl_se"].values) ** 2
    sub["pos_bp"] = sub["chr_pos"].str.split(":").str[1].astype(int)
    sub = sub.sort_values("eqtl_p", ascending=True).reset_index(drop=True)

    kept = []
    remaining = sub.copy()

    while not remaining.empty and len(kept) < 15:
        lead = remaining.iloc[0]
        lead_rs = lead["rsid"]
        lead_pos = lead["pos_bp"]
        kept.append(lead)

        # Fetch all EUR LD proxies with r2 >= r2_thresh for lead_rs
        ld_proxies = {lead_rs}
        api_ok = False
        try:
            url = f"https://rest.ensembl.org/ld/human/id/{lead_rs}"
            r = requests.get(
                url,
                params={"population_name": "1000GENOMES:phase_3:EUR", "r2": r2_thresh, "window_size": 500},
                headers=HEADERS_JSON,
                timeout=30
            )
            if r.status_code == 200:
                data = r.json()
                if isinstance(data, list) and len(data) > 0:
                    api_ok = True
                    for item in data:
                        if float(item.get("r2", 0)) >= r2_thresh:
                            ld_proxies.add(item.get("variation2"))
                            ld_proxies.add(item.get("variation1"))
        except Exception:
            pass
        time.sleep(0.25)

        if api_ok:
            remaining = remaining[~remaining["rsid"].isin(ld_proxies)]
        else:
            # Conservative fallback if variant is an indel absent from 1KG LD endpoint:
            # drop everything within ±100kb of lead_pos to prevent correlated double-counting
            remaining = remaining[np.abs(remaining["pos_bp"] - lead_pos) > 100_000]

    return pd.DataFrame(kept)

def weighted_median_mr(bx, by, sy, n_boot=2000, seed=42):
    ratios = by / bx
    # First-order weights: w_i = (bx_i / sy_i)^2
    w = (bx / sy) ** 2
    w = w / w.sum()
    order = np.argsort(ratios)
    r_s, w_s = ratios[order], w[order]
    cum_w = np.cumsum(w_s) - 0.5 * w_s
    est = float(np.interp(0.5, cum_w, r_s))

    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        by_b = rng.normal(by, sy)
        rb = by_b / bx
        ob = np.argsort(rb)
        cw = np.cumsum(w[ob]) - 0.5 * w[ob]
        boots.append(np.interp(0.5, cw, rb[ob]))
    se = float(np.std(boots, ddof=1))
    p = float(2 * stats.norm.sf(abs(est / se)))
    return est, se, p

def run_sensitivity_mr(gene, tissue, r2_thresh=0.10):
    sub = df_al[(df_al["gene"] == gene) & (df_al["tissue"] == tissue)].copy()
    clumped = clump_ensembl_eur(sub, r2_thresh=r2_thresh)
    bx = clumped["eqtl_beta"].values
    by = clumped["gwas_beta_aligned"].values
    sy = clumped["gwas_se"].values
    k = len(clumped)

    # Align all instruments to expression-increasing allele (bx > 0) for MR-Egger
    sign = np.where(bx < 0, -1.0, 1.0)
    bx_p, by_p = bx * sign, by * sign

    print(f"\n--- {gene} ({tissue}) | Clumped at EUR r2 < {r2_thresh} | k = {k} instruments | Mean F = {clumped['F_stat'].mean():.1f} ---")
    print(clumped[["rsid", "chr_pos", "eqtl_beta", "eqtl_p", "gwas_beta_aligned", "gwas_p", "F_stat"]].to_string(index=False))

    # 1. IVW (fixed & multiplicative random effects)
    w = 1.0 / (sy ** 2)
    b_ivw = float(np.sum(w * bx_p * by_p) / np.sum(w * (bx_p ** 2)))
    se_fe = float(np.sqrt(1.0 / np.sum(w * (bx_p ** 2))))
    Q = float(np.sum(w * ((by_p - b_ivw * bx_p) ** 2)))
    Q_p = float(stats.chi2.sf(Q, df=max(k - 1, 1))) if k > 1 else np.nan
    phi = max(1.0, Q / max(k - 1, 1)) if k > 1 else 1.0
    se_re = se_fe * np.sqrt(phi)
    p_ivw = float(2 * stats.norm.sf(abs(b_ivw / se_re)))

    summary = [{
        "gene": gene, "r2_thresh": r2_thresh, "method": "IVW (MRE)" if k > 1 else "Wald Ratio",
        "k_snps": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
        "OR": round(float(np.exp(b_ivw)), 3),
        "CI_95": f"[{np.exp(b_ivw - 1.96*se_re):.3f}-{np.exp(b_ivw + 1.96*se_re):.3f}]",
        "p_val": f"{p_ivw:.2e}",
        "extra": f"Q={Q:.2f} (p={Q_p:.2e})" if k > 1 else "Single instrument"
    }]

    # 2. Weighted Median & MR-Egger if k >= 3
    if k >= 3:
        b_wm, se_wm, p_wm = weighted_median_mr(bx_p, by_p, sy)
        summary.append({
            "gene": gene, "r2_thresh": r2_thresh, "method": "Weighted Median",
            "k_snps": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
            "OR": round(float(np.exp(b_wm)), 3),
            "CI_95": f"[{np.exp(b_wm - 1.96*se_wm):.3f}-{np.exp(b_wm + 1.96*se_wm):.3f}]",
            "p_val": f"{p_wm:.2e}",
            "extra": "Robust up to 50% invalid IVs"
        })

        # MR-Egger (WLS with intercept)
        X = np.column_stack([np.ones(k), bx_p])
        W = np.diag(w)
        XtWX_inv = np.linalg.inv(X.T @ W @ X)
        coef = XtWX_inv @ (X.T @ W @ by_p)
        resid = by_p - X @ coef
        sigma2 = max(1.0, float((resid.T @ W @ resid) / (k - 2)))
        cov = XtWX_inv * sigma2
        se_int, se_eg = np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])
        p_int = float(2 * stats.t.sf(abs(coef[0] / se_int), df=k - 2))
        p_eg = float(2 * stats.t.sf(abs(coef[1] / se_eg), df=k - 2))
        summary.append({
            "gene": gene, "r2_thresh": r2_thresh, "method": "MR-Egger",
            "k_snps": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
            "OR": round(float(np.exp(coef[1])), 3),
            "CI_95": f"[{np.exp(coef[1] - 1.96*se_eg):.3f}-{np.exp(coef[1] + 1.96*se_eg):.3f}]",
            "p_val": f"{p_eg:.2e}",
            "extra": f"Egger intercept={coef[0]:+.4f} (p={p_int:.2e})"
        })

        # Leave-One-Out range
        loo_ors = []
        for idx in range(k):
            m = np.arange(k) != idx
            b_l = np.sum(w[m] * bx_p[m] * by_p[m]) / np.sum(w[m] * (bx_p[m] ** 2))
            loo_ors.append(np.exp(b_l))
        print(f"  Leave-One-Out OR range: [{min(loo_ors):.3f} – {max(loo_ors):.3f}]")

    df_s = pd.DataFrame(summary)
    print(df_s.to_string(index=False))
    return df_s

mr_all = []
for g in ["NR3C2", "PDE8B"]:
    for r2 in [0.10, 0.01]:
        mr_all.append(run_sensitivity_mr(g, "Thyroid", r2_thresh=r2))

pd.concat(mr_all, ignore_index=True).to_csv("results/tables/multi_snp_sensitivity_mr.csv", index=False)
print("\nSaved -> results/tables/bulk_thyroid_replication.csv & multi_snp_sensitivity_mr.csv")
