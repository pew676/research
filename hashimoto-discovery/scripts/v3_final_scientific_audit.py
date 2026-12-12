import os
import glob
import time
import json
import math
import socket
import requests
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v3_audit", exist_ok=True)
SESS = requests.Session()

def exact_sign_p(k_pos, n):
    """Exact two-sided binomial sign test p-value across n donors."""
    if n == 0:
        return np.nan
    k = max(k_pos, n - k_pos)
    return float(stats.binomtest(k, n, 0.5, alternative="two-sided").pvalue)

# ==============================================================================
# AUDIT 1 & 5: DONOR-STRATIFIED scRNA-seq (GSE184362) + HSD11B2 LINEAGE AUDIT
# ==============================================================================
print("=" * 80, flush=True)
print("AUDIT 1 & 5: DONOR-STRATIFIED scRNA-seq REPRODUCIBILITY & HSD11B2 LINEAGE CHECK", flush=True)
print("=" * 80, flush=True)

h5ad_cands = glob.glob("**/*GSE184362*.h5ad", recursive=True) + glob.glob("**/*thyroid*.h5ad", recursive=True) + glob.glob("data/**/*.h5ad", recursive=True)
h5ad_cands = sorted(set(h5ad_cands))
print(f"Found local h5ad candidates: {h5ad_cands}", flush=True)

if h5ad_cands:
    import anndata as ad
    adata = ad.read_h5ad(h5ad_cands[0])
    print(f"Loaded {h5ad_cands[0]}: shape={adata.shape}, obs_cols={list(adata.obs.columns)}", flush=True)
    # Auto-detect donor and lineage columns
    donor_col = next((c for c in adata.obs.columns if any(k in c.lower() for k in ("donor", "patient", "sample", "orig.ident"))), None)
    lin_col = next((c for c in adata.obs.columns if any(k in c.lower() for k in ("lineage", "cell_type", "celltype", "cluster_label", "major"))), None)
    print(f"Detected donor_col={donor_col}, lin_col={lin_col}", flush=True)

    if donor_col and lin_col:
        # Slice ONLY the required ~25 genes (avoids 10+ GB dense OOM crash)
        var_names = pd.Index(adata.var_names.astype(str))
        NEEDED = [
            "HSD11B2", "NR3C2", "S1PR4", "HLA-DRA", "FAS", "BAX", "PAX8", "TG",
            "KLF2", "GZMB", "PRF1", "S1PR1", "IL7R", "SELL", "CCR7", "TCF7",
            "PDCD1", "CTLA4", "CXCL13", "S100A9", "S100A8", "FCN1", "CD68",
            "CXCL10", "CD86", "IL1B", "APOE", "C1QA"
        ]
        present = [g for g in NEEDED if g in var_names]
        sub_X = adata[:, present].X
        sub_X = sub_X.toarray().astype(np.float32) if hasattr(sub_X, "toarray") else np.asarray(sub_X, dtype=np.float32)
        print(f"Sliced {len(present)}/{len(NEEDED)} genes (max={sub_X.max():.2f}, RAM={sub_X.nbytes/1e6:.1f} MB)", flush=True)
        gene_map = {g: sub_X[:, i] for i, g in enumerate(present)}

        def get_expr(gene):
            return gene_map.get(gene, None)

        # Check HSD11B2 & NR3C2 across ALL lineages
        print("\n[AUDIT 5 — HSD11B2 & NR3C2 Across All GSE184362 Lineages]", flush=True)
        h_expr = get_expr("HSD11B2")
        n_expr = get_expr("NR3C2")
        s_expr = get_expr("S1PR4")
        lin_series = adata.obs[lin_col].astype(str)
        for lin_val, idx in lin_series.groupby(lin_series).groups.items():
            pos_i = adata.obs.index.get_indexer(idx)
            h_pct = 100.0 * np.mean(h_expr[pos_i] > 0) if h_expr is not None else np.nan
            h_mean = float(np.mean(h_expr[pos_i])) if h_expr is not None else np.nan
            n_pct = 100.0 * np.mean(n_expr[pos_i] > 0) if n_expr is not None else np.nan
            co_pct = 100.0 * np.mean((h_expr[pos_i] > 0) & (n_expr[pos_i] > 0)) if (h_expr is not None and n_expr is not None) else np.nan
            print(f"  {lin_val:22s} (n={len(pos_i):6,d}) | HSD11B2+={h_pct:5.2f}% (mean={h_mean:.4f}) | NR3C2+={n_pct:5.2f}% | Both+={co_pct:5.2f}%", flush=True)

        # Donor-level covariate-adjusted slopes
        umi_col = next((c for c in adata.obs.columns if c.lower() in ("total_counts", "n_counts", "umi", "log1p_umi")), None)
        ng_col = next((c for c in adata.obs.columns if c.lower() in ("n_genes_by_counts", "n_genes", "log1p_genes")), None)
        mt_col = "pct_counts_mt" if "pct_counts_mt" in adata.obs.columns else next((c for c in adata.obs.columns if "pct" in c.lower() and "mt" in c.lower()), None)
        cov_df = pd.DataFrame(index=adata.obs.index)
        cov_df["log_umi"] = np.log1p(adata.obs[umi_col].astype(float)) if umi_col and "log" not in umi_col.lower() else (adata.obs[umi_col].astype(float) if umi_col else 0.0)
        cov_df["log_ng"] = np.log1p(adata.obs[ng_col].astype(float)) if ng_col and "log" not in ng_col.lower() else (adata.obs[ng_col].astype(float) if ng_col else 0.0)
        cov_df["mt"] = adata.obs[mt_col].astype(float) if mt_col else 0.0
        cov_df["donor"] = adata.obs[donor_col].astype(str)
        cov_df["lineage"] = lin_series

        PANELS = [
            ("T.?NK",   "S1PR4", ["KLF2", "GZMB", "PRF1", "S1PR1", "IL7R", "SELL", "CCR7", "TCF7", "PDCD1", "CTLA4", "CXCL13"]),
            ("Myeloid", "S1PR4", ["S100A9", "S100A8", "FCN1", "CD68", "CXCL10", "CD86", "IL1B", "APOE", "C1QA"]),
            ("Thyro",   "NR3C2", ["HLA-DRA", "FAS", "BAX", "HSD11B2", "PAX8", "TG"]),
        ]
        sc_rows = []
        for lin_key, marker, genes in PANELS:
            mask_lin = cov_df["lineage"].str.contains(lin_key, case=False, regex=True, na=False).values
            m_expr = get_expr(marker)
            if mask_lin.sum() == 0 or m_expr is None:
                print(f"  [Skip panel {lin_key}: matched {mask_lin.sum()} cells]", flush=True)
                continue
            print(f"\n[AUDIT 1 — Within-Donor Adjusted Slopes: {marker}+ vs {marker}- in {lin_key} (n={mask_lin.sum():,d})]", flush=True)
            # Show donor counts first (explains why myeloid has 5 donors vs 6!)
            sub_df = cov_df[mask_lin].copy()
            sub_df["m_pos"] = (m_expr[mask_lin] > 0).astype(int)
            for d_id, gdf in sub_df.groupby("donor"):
                print(f"    Donor {d_id:12s}: total={len(gdf):5d} | {marker}+={int(gdf['m_pos'].sum()):4d} | {marker}-={int((gdf['m_pos']==0).sum()):5d}", flush=True)

            valid_donors = [d_id for d_id, gdf in sub_df.groupby("donor") if gdf["m_pos"].sum() >= 5 and (gdf["m_pos"] == 0).sum() >= 5]
            for g in genes:
                ge = get_expr(g)
                if ge is None:
                    continue
                sub_df["y"] = ge[mask_lin]
                slopes = []
                for d_id in valid_donors:
                    gdf = sub_df[sub_df["donor"] == d_id]
                    X_mat = sm.add_constant(gdf[["m_pos", "log_umi", "log_ng", "mt"]].astype(float), has_constant="add")
                    try:
                        fit = sm.OLS(gdf["y"].astype(float), X_mat).fit()
                        slopes.append(float(fit.params["m_pos"]))
                    except Exception:
                        pass
                arr = np.array(slopes, dtype=float)
                n_d = len(arr)
                n_pos = int(np.sum(arr > 0))
                n_neg = int(np.sum(arr < 0))
                med = float(np.median(arr)) if n_d else np.nan
                mean = float(np.mean(arr)) if n_d else np.nan
                p_sign = exact_sign_p(n_pos, n_d)
                p_t = float(stats.ttest_1samp(arr, 0.0).pvalue) if n_d >= 2 else np.nan
                p_wilc = float(stats.wilcoxon(arr).pvalue) if (n_d >= 5 and np.any(arr != 0)) else np.nan
                conc = f"{max(n_pos, n_neg)}/{n_d} {'(+)' if n_pos >= n_neg else '(-)'}"
                print(f"    {g:8s} | concord={conc:10s} | median={med:+.4f} [min={arr.min():+.4f}, max={arr.max():+.4f}] | sign_p={p_sign:.4f} | wilc_p={p_wilc:.4f} | t_p={p_t:.4f}", flush=True)
                sc_rows.append({"lineage": lin_key, "marker": marker, "gene": g, "n_donors": n_d, "n_pos": n_pos, "n_neg": n_neg,
                                "median_slope": round(med, 4), "mean_slope": round(mean, 4), "min_slope": round(float(arr.min()), 4),
                                "max_slope": round(float(arr.max()), 4), "exact_sign_p": round(p_sign, 5), "wilcoxon_p": round(p_wilc, 5), "one_sample_t_p": round(p_t, 5)})
        pd.DataFrame(sc_rows).to_csv("results/v3_audit/audit1_donor_level_scrna.csv", index=False)
else:
    print("  No local .h5ad found; check where GSE184362 matrix/h5ad is stored (e.g., find . -maxdepth 3).", flush=True)

# ==============================================================================
# AUDIT 4: FORMAL 49-TISSUE GTEx v8 HETEROGENEITY TEST (COCHRAN'S Q & PAIRWISE Z)
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("AUDIT 4: GTEx v8 49-TISSUE EFFECT-SIZE HETEROGENEITY FOR NR3C2 (rs28435578)", flush=True)
print("=" * 80, flush=True)

gid = SESS.get("https://gtexportal.org/api/v2/reference/gene",
               params={"geneId": "NR3C2", "genomeBuild": "GRCh38/hg38"}, timeout=25).json()["data"][0]["gencodeId"]
tissues = [x["tissueSiteDetailId"] for x in SESS.get("https://gtexportal.org/api/v2/dataset/tissueSiteDetail",
                                                     params={"datasetId": "gtex_v8"}, timeout=30).json()["data"]]
vid = "chr4_148725386_T_C_b38"
gt_rows = []
for t in tissues:
    r = SESS.get("https://gtexportal.org/api/v2/association/dyneqtl",
                 params={"gencodeId": gid, "variantId": vid, "tissueSiteDetailId": t, "datasetId": "gtex_v8"}, timeout=20)
    if r.status_code == 200:
        d = r.json()
        nes, tstat, pv = float(d["nes"]), float(d["tStatistic"]), float(d["pValue"])
        se = abs(nes / tstat) if abs(tstat) > 1e-12 else np.nan
        n_samp = len(d.get("genotypes", []))
        gt_rows.append({"tissue": t, "N": n_samp, "nes": nes, "se": se, "ci_lo": nes - 1.96*se, "ci_hi": nes + 1.96*se, "t": tstat, "p": pv})

df_gt = pd.DataFrame(gt_rows).sort_values("p")
th = df_gt[df_gt["tissue"] == "Thyroid"].iloc[0]
df_gt["z_vs_thyroid"] = (th["nes"] - df_gt["nes"]) / np.sqrt(th["se"]**2 + df_gt["se"]**2)
df_gt["p_het_vs_thyroid"] = 2 * stats.norm.sf(np.abs(df_gt["z_vs_thyroid"]))
df_gt.to_csv("results/v3_audit/audit4_gtex_49tissue_heterogeneity.csv", index=False)

# Global Cochran's Q across all tested tissues
w = 1.0 / (df_gt["se"] ** 2)
fe_mean = np.sum(w * df_gt["nes"]) / np.sum(w)
Q_all = float(np.sum(w * (df_gt["nes"] - fe_mean) ** 2))
p_Q_all = float(stats.chi2.sf(Q_all, len(df_gt) - 1))
# Cochran's Q excluding Thyroid (checks if the remaining 48 tissues are homogeneous around ~0)
df_no_th = df_gt[df_gt["tissue"] != "Thyroid"]
w_nt = 1.0 / (df_no_th["se"] ** 2)
fe_nt = np.sum(w_nt * df_no_th["nes"]) / np.sum(w_nt)
Q_nt = float(np.sum(w_nt * (df_no_th["nes"] - fe_nt) ** 2))
p_Q_nt = float(stats.chi2.sf(Q_nt, len(df_no_th) - 1))

print(f"  Global 49-tissue Cochran's Q = {Q_all:.2f} (df={len(df_gt)-1}, p={p_Q_all:.2e})", flush=True)
print(f"  Non-thyroid 48-tissue Cochran's Q = {Q_nt:.2f} (df={len(df_no_th)-1}, p={p_Q_nt:.3f}; pooled non-thyroid NES={fe_nt:+.4f})", flush=True)
KEY_TIS = ["Thyroid", "Kidney_Cortex", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Artery_Aorta", "Whole_Blood", "Pituitary", "Adrenal_Gland"]
print(df_gt[df_gt["tissue"].isin(KEY_TIS)][["tissue", "N", "nes", "se", "ci_lo", "ci_hi", "p", "p_het_vs_thyroid"]].to_string(index=False), flush=True)

# ==============================================================================
# AUDIT 6: FAERS RECORD-LEVEL ROLE-1 SENSITIVITY, DEDUP, EXCLUSIVITY & FULL 2x2 TABLES
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("AUDIT 6: FAERS COMPLETE 2x2 TABLES, ALL 4 NEGATIVE CONTROLS, ROLE-1 & DEDUP AUDIT", flush=True)
print("=" * 80, flush=True)

TOXICANTS = '("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB" OR "IPILIMUMAB" OR "ATEZOLIZUMAB" OR "DURVALUMAB" OR "AVELUMAB" OR "INTERFERON ALFA-2B" OR "SUNITINIB")'
LOOPS = '("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE")'
THIAZ = '("HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "INDAPAMIDE" OR "METOLAZONE")'
MRAS = '("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")'

def faers_cnt(q):
    for _ in range(3):
        try:
            r = SESS.get("https://api.fda.gov/drug/event.json", params={"search": q, "limit": 1}, timeout=30)
            time.sleep(0.22)
            if r.status_code == 200:
                return int(r.json()["meta"]["results"]["total"])
            if r.status_code == 404:
                return 0
        except Exception:
            time.sleep(1.0)
    return -1

def ror_2x2(a, N1, c, N0):
    b, d = N1 - a, N0 - c
    if min(a, b, c, d) <= 0:
        a_, b_, c_, d_ = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a_, b_, c_, d_ = a, b, c, d
    ror = (a_ * d_) / (b_ * c_)
    se = math.sqrt(1/a_ + 1/b_ + 1/c_ + 1/d_)
    lo, hi = math.exp(math.log(ror) - 1.96*se), math.exp(math.log(ror) + 1.96*se)
    _, p = stats.fisher_exact([[a, b], [c, d]])
    return round(ror, 2), round(lo, 2), round(hi, 2), p

def fetch_records(q, max_n=250):
    recs = []
    skip = 0
    while skip < max_n:
        r = SESS.get("https://api.fda.gov/drug/event.json", params={"search": q, "limit": 100, "skip": skip}, timeout=35)
        time.sleep(0.22)
        if r.status_code != 200:
            break
        batch = r.json().get("results", [])
        if not batch:
            break
        recs.extend(batch)
        if len(batch) < 100:
            break
        skip += 100
    return recs

# 6A. Full 2x2 tables across ALL 4 negative controls + Hypothyroidism (ALL & HCP)
HF_IND = 'patient.drug.drugindication:"CARDIAC FAILURE"'
HTN_IND = 'patient.drug.drugindication:"HYPERTENSION" NOT patient.drug.drugindication:"CARDIAC FAILURE"'
ARMS = [
    ("HF_Spiro_Only",  f'{HF_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") NOT patient.drug.openfda.generic_name:{LOOPS} NOT patient.drug.openfda.generic_name:{TOXICANTS}',
     "HF_Loop_Ctrl",   f'{HF_IND} AND patient.drug.openfda.generic_name:{LOOPS} NOT patient.drug.openfda.generic_name:{MRAS} NOT patient.drug.openfda.generic_name:{TOXICANTS}'),
    ("HF_Epler_Only",  f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") NOT patient.drug.openfda.generic_name:{LOOPS} NOT patient.drug.openfda.generic_name:{TOXICANTS}',
     "HF_Loop_Ctrl",   f'{HF_IND} AND patient.drug.openfda.generic_name:{LOOPS} NOT patient.drug.openfda.generic_name:{MRAS} NOT patient.drug.openfda.generic_name:{TOXICANTS}'),
    ("HF_Epler_Loop",  f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND patient.drug.openfda.generic_name:{LOOPS} NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") NOT patient.drug.openfda.generic_name:{TOXICANTS}',
     "HF_Loop_Ctrl",   f'{HF_IND} AND patient.drug.openfda.generic_name:{LOOPS} NOT patient.drug.openfda.generic_name:{MRAS} NOT patient.drug.openfda.generic_name:{TOXICANTS}'),
    ("HTN_Spiro_Only", f'{HTN_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") NOT patient.drug.openfda.generic_name:{THIAZ} NOT patient.drug.openfda.generic_name:{TOXICANTS}',
     "HTN_Thiaz_Ctrl", f'{HTN_IND} AND patient.drug.openfda.generic_name:{THIAZ} NOT patient.drug.openfda.generic_name:{MRAS} NOT patient.drug.openfda.generic_name:{TOXICANTS}'),
]

OUTCOMES = [
    ("Hypothyroidism",  'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'),
    ("NC_Hyperthyroid", 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"'),
    ("NC_Osteoarth",    'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"'),
    ("NC_Cataract",     'patient.reaction.reactionmeddrapt.exact:"CATARACT"'),
    ("NC_BackPain",     'patient.reaction.reactionmeddrapt.exact:"BACK PAIN"'),
]

faers_2x2 = []
n_cache = {}
for arm_name, q_arm, ctrl_name, q_ctrl in ARMS:
    for strat_lbl, strat_q in [("ALL", ""), ("HCP", ' AND primarysource.qualification:("1" OR "2" OR "3")')]:
        qa_full = q_arm + strat_q
        qc_full = q_ctrl + strat_q
        if qa_full not in n_cache:
            n_cache[qa_full] = faers_cnt(qa_full)
        if qc_full not in n_cache:
            n_cache[qc_full] = faers_cnt(qc_full)
        N1, N0 = n_cache[qa_full], n_cache[qc_full]
        for out_lbl, out_q in OUTCOMES:
            a = faers_cnt(f"{qa_full} AND {out_q}")
            c = faers_cnt(f"{qc_full} AND {out_q}")
            ror, lo, hi, p = ror_2x2(a, N1, c, N0)
            faers_2x2.append({
                "arm": arm_name, "ctrl": ctrl_name, "stratum": strat_lbl, "outcome": out_lbl,
                "a": a, "b": N1-a, "N1": N1, "c": c, "d": N0-c, "N0": N0,
                "ror": ror, "ci_lo": lo, "ci_hi": hi, "fisher_p": f"{p:.2e}"
            })
            print(f"  {arm_name:14s} [{strat_lbl}] {out_lbl:15s} | 2x2: ({a:3d}/{N1:6,d}) vs ({c:3d}/{N0:6,d}) | ROR={ror:4.2f} [{lo:4.2f}-{hi:4.2f}] p={p:.2e}", flush=True)

pd.DataFrame(faers_2x2).to_csv("results/v3_audit/audit6_faers_complete_2x2.csv", index=False)

# 6B. Record-level Drug-Role (Role 1 vs Role 2 vs Role 3), Deduplication & Exclusivity Audit on Hypothyroidism Cases
print("\n[AUDIT 6B — Record-Level Role Attribution, Dedup & Exclusivity Audit on Hypothyroidism Cases]", flush=True)
TOX_STR = ("amiodarone", "lithium", "pembrolizumab", "nivolumab", "ipilimumab", "atezolizumab", "durvalumab", "avelumab", "interferon", "sunitinib")
LOOP_STR = ("furosemide", "torsemide", "bumetanide", "lasix")

def inspect_cases(label, q_cases, target_drugs):
    recs = fetch_records(q_cases, max_n=250)
    role_counts = {"1_Suspect": 0, "2_Concomitant": 0, "3_Interacting": 0, "Other": 0}
    sids, strict_keys, relaxed_keys = set(), set(), set()
    tox_leaks, loop_leaks = 0, 0
    role1_strict_keys, role13_strict_keys = set(), set()
    for r in recs:
        sid = str(r.get("safetyreportid", ""))
        sids.add(sid)
        pat = r.get("patient") or {}
        sex = str(pat.get("patientsex", "U"))
        age = str(pat.get("patientonsetage", "U"))
        edate = str(r.get("receiptdate") or r.get("receivedate") or "U")
        ctry = str(r.get("occurcountry", "U"))
        skey = (sex, age, edate[:8], ctry)
        rkey = (sex, age, edate[:6], ctry)  # relaxed month-level cross-manufacturer duplicate check
        strict_keys.add(skey)
        relaxed_keys.add(rkey)
        drugs = pat.get("drug") or []
        all_names = " ".join([(d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", [])) for d in drugs]).lower()
        if any(t in all_names for t in TOX_STR):
            tox_leaks += 1
        if any(l in all_names for l in LOOP_STR):
            loop_leaks += 1
        # Determine highest-priority role of target drug(s) in this record
        roles = set()
        for d in drugs:
            dtxt = ((d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", []))).lower()
            if any(td in dtxt for td in target_drugs):
                roles.add(str(d.get("drugcharacterization", "")))
        if "1" in roles:
            role_counts["1_Suspect"] += 1
            role1_strict_keys.add(skey)
            role13_strict_keys.add(skey)
        elif "3" in roles:
            role_counts["3_Interacting"] += 1
            role13_strict_keys.add(skey)
        elif "2" in roles:
            role_counts["2_Concomitant"] += 1
        else:
            role_counts["Other"] += 1
    print(f"  {label:18s}: fetched={len(recs):3d} | uniq_sid={len(sids):3d} | uniq_strict_demo={len(strict_keys):3d} | uniq_relaxed_xMfr={len(relaxed_keys):3d} | "
          f"Roles={role_counts} | Role1_dedup={len(role1_strict_keys):3d} | Role1+3_dedup={len(role13_strict_keys):3d} | tox_leak={tox_leaks}, loop_mention={loop_leaks}", flush=True)
    return {"label": label, "n": len(recs), "uniq_strict": len(strict_keys), "uniq_relaxed": len(relaxed_keys),
            "role1": role_counts["1_Suspect"], "role1_dedup": len(role1_strict_keys), "role13_dedup": len(role13_strict_keys)}

hypo_q = 'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'
rec_summary = {}
rec_summary["HF_Spiro_Only"] = inspect_cases("HF_Spiro_Only", f"{ARMS[0][1]} AND {hypo_q}", ("spironolactone", "aldactone"))
rec_summary["HF_Epler_Only"] = inspect_cases("HF_Epler_Only", f"{ARMS[1][1]} AND {hypo_q}", ("eplerenone", "inspra"))
rec_summary["HF_Epler_Loop"] = inspect_cases("HF_Epler_Loop", f"{ARMS[2][1]} AND {hypo_q}", ("eplerenone", "inspra"))
rec_summary["HF_Loop_Ctrl"]  = inspect_cases("HF_Loop_Ctrl",  f"{ARMS[0][3]} AND {hypo_q}", ("furosemide", "torsemide", "bumetanide", "lasix"))
rec_summary["HTN_Spiro_Only"] = inspect_cases("HTN_Spiro_Only", f"{ARMS[3][1]} AND {hypo_q}", ("spironolactone", "aldactone"))
rec_summary["HTN_Thiaz_Ctrl"] = inspect_cases("HTN_Thiaz_Ctrl", f"{ARMS[3][3]} AND {hypo_q}", ("hydrochlorothiazide", "chlorthalidone", "indapamide", "metolazone"))

# Compute Role-1-only and Deduplicated sensitivity RORs (using arm total denominators as conservative bound + Role-1 denominators)
print("\n[AUDIT 6C — Role-1-Only & Deduplicated Sensitivity RORs (HF Arms vs Loop Comparator)]", flush=True)
N_loop_all = n_cache[ARMS[0][3]]
N_loop_r1 = faers_cnt(f'{ARMS[0][3]} AND patient.drug.drugcharacterization:"1"')
for arm_idx, arm_key in [(0, "HF_Spiro_Only"), (1, "HF_Epler_Only"), (2, "HF_Epler_Loop")]:
    N_arm_all = n_cache[ARMS[arm_idx][1]]
    N_arm_r1 = faers_cnt(f'{ARMS[arm_idx][1]} AND patient.drug.drugcharacterization:"1"')
    # 1. Strict deduplicated all-roles ROR
    ror_dd, lo_dd, hi_dd, p_dd = ror_2x2(rec_summary[arm_key]["uniq_strict"], N_arm_all, rec_summary["HF_Loop_Ctrl"]["uniq_strict"], N_loop_all)
    # 2. Suspect Role-1-only deduplicated ROR (vs Role-1 loop denominator)
    ror_r1, lo_r1, hi_r1, p_r1 = ror_2x2(rec_summary[arm_key]["role1_dedup"], N_arm_r1, rec_summary["HF_Loop_Ctrl"]["role1_dedup"], N_loop_r1)
    print(f"  {arm_key:14s} | Dedup All-Roles: ({rec_summary[arm_key]['uniq_strict']}/{N_arm_all:,d} vs {rec_summary['HF_Loop_Ctrl']['uniq_strict']}/{N_loop_all:,d}) ROR={ror_dd:.2f} [{lo_dd:.2f}-{hi_dd:.2f}] p={p_dd:.2e}", flush=True)
    print(f"  {arm_key:14s} | Dedup Role-1   : ({rec_summary[arm_key]['role1_dedup']}/{N_arm_r1:,d} vs {rec_summary['HF_Loop_Ctrl']['role1_dedup']}/{N_loop_r1:,d}) ROR={ror_r1:.2f} [{lo_r1:.2f}-{hi_r1:.2f}] p={p_r1:.2e}", flush=True)

# ==============================================================================
# AUDIT 8: 1000G FINNISH (FIN) vs EUR LD CHECK AROUND S1PR4 rs61731111
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("AUDIT 8: 1000G FINNISH (FIN) vs EUR LD PROXY CHECK FOR S1PR4 rs61731111", flush=True)
print("=" * 80, flush=True)
for pop in ["1000GENOMES:phase_3:FIN", "1000GENOMES:phase_3:EUR"]:
    r = SESS.get(f"https://rest.ensembl.org/ld/human/rs61731111/{pop}",
                 params={"r2": 0.2, "window_size": 500}, headers={"Accept": "application/json"}, timeout=35)
    if r.status_code == 200:
        hits = sorted(r.json(), key=lambda x: -float(x["r2"]))
        top5 = [(h["variation2"], round(float(h["r2"]), 3)) for h in hits[:5]]
        print(f"  {pop:26s}: n(r2>=0.2)={len(hits):3d} | max_r2={hits[0]['r2'] if hits else 0} | top5={top5}", flush=True)

print("\n=== V3 FINAL SCIENTIFIC AUDIT COMPLETE ===", flush=True)
