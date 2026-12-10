import time
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats
import anndata as ad

FDA_URL = "https://api.fda.gov/drug/event.json"
OT_URL  = "https://api.platform.opentargets.org/api/v4/graphql"

def fda_count(search_query):
    for _ in range(3):
        try:
            r = requests.get(FDA_URL, params={"search": search_query, "limit": 1}, timeout=30)
            if r.status_code == 404:
                return 0
            if r.status_code == 200:
                return int(r.json()["meta"]["results"]["total"])
            if r.status_code == 429:
                time.sleep(2.5)
        except Exception:
            time.sleep(1.0)
    return 0

def calc_ror(a, b, c, d):
    if min(a, b, c, d) == 0:
        a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a2, b2, c2, d2 = float(a), float(b), float(c), float(d)
    ror = (a2 * d2) / (b2 * c2)
    se = np.sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2)
    lo, hi = np.exp(np.log(ror) - 1.96 * se), np.exp(np.log(ror) + 1.96 * se)
    _, pval = stats.fisher_exact([[a, b], [c, d]])
    return ror, lo, hi, pval

print("==========================================================")
print("CHECK 1: NEGATIVE-CONTROL & HCP-ONLY AUDIT FOR NR3C2 BLOCKERS")
print("(Clean Hypertension/Heart Failure; Excl. Amiodarone/Lithium/ICIs)")
print("==========================================================")
EXCLUDE_TOX = 'NOT patient.drug.openfda.generic_name.exact:("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB")'
CV_IND = 'patient.drug.drugindication.exact:("HYPERTENSION" OR "CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE")'

OUTCOMES = {
    "Hypothyroidism":     'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"',
    "TSH_Increased":      'patient.reaction.reactionmeddrapt.exact:"BLOOD THYROID STIMULATING HORMONE INCREASED"',
    "Hyperthyroidism_NC": 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"',
    "Osteoarthritis_NC":  'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"',
    "Cataract_NC":        'patient.reaction.reactionmeddrapt.exact:"CATARACT"',
    "BackPain_NC":        'patient.reaction.reactionmeddrapt.exact:"BACK PAIN"',
}

CV_DRUGS = ["SPIRONOLACTONE", "EPLERENONE", "HYDROCHLOROTHIAZIDE", "FUROSEMIDE"]
audit_rows = []
for drug in CV_DRUGS:
    base = f'patient.drug.openfda.generic_name.exact:"{drug}" AND {CV_IND} AND {EXCLUDE_TOX}'
    n_tot = fda_count(base)
    time.sleep(0.22)
    # Healthcare-professional-only check
    base_hcp = f'{base} AND primarysource.qualification:(1 OR 2 OR 3)'
    n_hcp = fda_count(base_hcp)
    time.sleep(0.22)
    a_hcp_hypo = fda_count(f'{base_hcp} AND {OUTCOMES["Hypothyroidism"]}')
    time.sleep(0.22)

    rec = {"drug": drug, "cv_total": n_tot, "hcp_total": n_hcp, "hcp_hypo_n": a_hcp_hypo}
    for oname, oq in OUTCOMES.items():
        cnt = fda_count(f'{base} AND {oq}')
        time.sleep(0.22)
        rec[f"{oname}_n"] = cnt
    audit_rows.append(rec)

df_aud = pd.DataFrame(audit_rows)
df_aud.to_csv("results/tables/nr3c2_negative_control_audit.csv", index=False)

ctrl = df_aud[df_aud["drug"].isin(["HYDROCHLOROTHIAZIDE", "FUROSEMIDE"])]
print("\nHead-to-Head vs Pooled HCTZ + Furosemide (Target Outcomes vs Negative Controls):")
summary_nc = []
for drug in ["SPIRONOLACTONE", "EPLERENONE"]:
    row = df_aud[df_aud["drug"] == drug].iloc[0]
    # All outcomes
    for oname in OUTCOMES.keys():
        a = int(row[f"{oname}_n"])
        b = int(row["cv_total"] - a)
        c = int(ctrl[f"{oname}_n"].sum())
        d = int(ctrl["cv_total"].sum() - c)
        ror, lo, hi, pv = calc_ror(a, b, c, d)
        summary_nc.append({
            "drug": drug, "outcome": oname,
            "cases_drug": a, "rate_drug_10k": round(a / max(row["cv_total"], 1) * 10000, 1),
            "rate_ctrl_10k": round(c / max(ctrl["cv_total"].sum(), 1) * 10000, 1),
            "ROR": round(ror, 2), "CI_95": f"[{lo:.2f}-{hi:.2f}]", "p_val": f"{pv:.2e}"
        })
    # HCP-only hypothyroidism
    a = int(row["hcp_hypo_n"])
    b = int(row["hcp_total"] - a)
    c = int(ctrl["hcp_hypo_n"].sum())
    d = int(ctrl["hcp_total"].sum() - c)
    ror, lo, hi, pv = calc_ror(a, b, c, d)
    summary_nc.append({
        "drug": drug, "outcome": "Hypothyroidism_HCP_ONLY",
        "cases_drug": a, "rate_drug_10k": round(a / max(row["hcp_total"], 1) * 10000, 1),
        "rate_ctrl_10k": round(c / max(ctrl["hcp_total"].sum(), 1) * 10000, 1),
        "ROR": round(ror, 2), "CI_95": f"[{lo:.2f}-{hi:.2f}]", "p_val": f"{pv:.2e}"
    })

df_nc = pd.DataFrame(summary_nc)
df_nc.to_csv("results/tables/nr3c2_nc_summary.csv", index=False)
pd.set_option("display.width", 200)
print(df_nc.to_string(index=False))

print("\n==========================================================")
print("CHECK 2: OPEN TARGETS FULL PHEWAS + UKB REPLICATION & META-ANALYSIS")
print("==========================================================")
q_var = """
query VarDetail($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    credibleSets(page: {index: 0, size: 40}) {
      rows {
        study {
          id
          traitFromSource
          studyType
          nCases
          nSamples
        }
        beta
        standardError
        pValueMantissa
        pValueExponent
        finemappingMethod
        colocalisation(page: {index: 0, size: 10}) {
          rows {
            h4
            h3
            otherStudyLocus {
              study {
                id
                studyType
                traitFromSource
                biosample { biosampleName }
                target { approvedSymbol }
              }
            }
          }
        }
      }
    }
  }
}
"""

def safe_f(val, fmt="+.4f"):
    return format(float(val), fmt) if val is not None else "NA"

def meta_ivw(b1, se1, b2, se2):
    w1, w2 = 1.0 / (se1 ** 2), 1.0 / (se2 ** 2)
    b = (w1 * b1 + w2 * b2) / (w1 + w2)
    se = np.sqrt(1.0 / (w1 + w2))
    z = b / se
    p = 2 * stats.norm.sf(abs(z))
    return b, se, np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), p

# FinnGen R12 observed values from Script 05b
FG_OBS = {
    "S1PR4_R243C": ("19_3179519_C_T", -0.0888, 0.0155),
    "NR3C2_lead":  ("4_148732727_A_G", -0.1372, 0.0108),
}

for lbl, (vid, fg_b, fg_se) in FG_OBS.items():
    print(f"\n--- {lbl} ({vid}) ---")
    res = requests.post(OT_URL, json={"query": q_var, "variables": {"vid": vid}}, timeout=45).json()
    if "errors" in res:
        print("  GraphQL note:", res["errors"][0]["message"])
        # Fallback simpler query without nested colocalisation if schema differs
        q_simple = """
        query VarSimple($vid: String!) {
          variant(variantId: $vid) {
            id
            credibleSets(page: {index: 0, size: 40}) {
              rows {
                study { id traitFromSource studyType nCases nSamples }
                beta standardError pValueMantissa pValueExponent
              }
            }
          }
        }
        """
        res = requests.post(OT_URL, json={"query": q_simple, "variables": {"vid": vid}}, timeout=45).json()

    rows = (res.get("data", {}).get("variant") or {}).get("credibleSets", {}).get("rows", [])
    ukb_hypo = None
    for r in rows:
        st = r.get("study") or {}
        if st.get("studyType") != "gwas":
            continue
        trait = str(st.get("traitFromSource", ""))
        sid = str(st.get("id", ""))
        p_m, p_e = r.get("pValueMantissa"), r.get("pValueExponent")
        pstr = f"{p_m:.1f}e{p_e}" if (p_m is not None and p_e is not None) else "NA"
        b, se = r.get("beta"), r.get("standardError")
        if any(k in trait.lower() for k in ["thyroid", "hypothy", "myxedema", "graves"]):
            print(f"  [THYROID] {sid:28s} | beta={safe_f(b)} se={safe_f(se, '.4f')} | p={pstr:9s} | nCases={st.get('nCases')} | {trait}")
            if ("GCST" in sid or "UKB" in sid or "NEALE" in sid or "SAIGE" in sid) and "FINNGEN" not in sid.upper():
                if b is not None and se is not None and "hypothy" in trait.lower() and ukb_hypo is None:
                    ukb_hypo = (sid, float(b), float(se), trait)
        # Also print any official colocalizations with H4 > 0.70
        colocs = (r.get("colocalisation") or {}).get("rows", [])
        for c in colocs:
            if (c.get("h4") or 0) >= 0.70:
                ost = (c.get("otherStudyLocus") or {}).get("study") or {}
                if ost.get("studyType") in ["eqtl", "pqtl", "sqtl"]:
                    bio = (ost.get("biosample") or {}).get("biosampleName", "")
                    tg = (ost.get("target") or {}).get("approvedSymbol", "")
                    print(f"    -> OFFICIAL COLOC H4={c['h4']:.3f} (H3={c.get('h3',0):.3f}) | {ost.get('studyType').upper()} {tg} in {bio} ({ost.get('id')})")

    if ukb_hypo:
        sid, b2, se2, tr = ukb_hypo
        mb, mse, mor, mlo, mhi, mp = meta_ivw(fg_b, fg_se, b2, se2)
        print(f"  >>> FIXED-EFFECTS META-ANALYSIS (FinnGen R12 + {sid}):")
        print(f"      OR = {mor:.3f} [{mlo:.3f}-{mhi:.3f}], beta = {mb:+.4f} (SE={mse:.4f}), p = {mp:.2e}")

print("\n==========================================================")
print("CHECK 3: SINGLE-CELL MECHANISTIC DISCOVERY (50,666-CELL THYROID ATLAS)")
print("==========================================================")
adata = ad.read_h5ad("data/processed/thyroid_paratumor_qc.h5ad")

def compare_pos_vs_neg(ct_label, pats, target_gene, panel_genes):
    mask = (adata.obs["cell_type"] == ct_label) & (adata.obs["patient"].isin(pats))
    sub = adata[mask]
    t_vals = np.asarray(sub[:, target_gene].X.todense()).ravel()
    pos_idx = t_vals > 0
    neg_idx = ~pos_idx
    print(f"\n--- {target_gene}+ (n={pos_idx.sum():,}) vs {target_gene}- (n={neg_idx.sum():,}) inside HT {ct_label}s ---")
    rows = []
    for g in panel_genes:
        if g not in sub.var_names or g == target_gene:
            continue
        vals = np.asarray(sub[:, g].X.todense()).ravel()
        xp, xn = vals[pos_idx], vals[neg_idx]
        _, pv = stats.mannwhitneyu(xp, xn)
        fc = (xp.mean() + 1e-4) / (xn.mean() + 1e-4)
        rows.append({
            "marker": g,
            f"pct_{target_gene}+": round(float((xp > 0).mean() * 100), 1),
            f"pct_{target_gene}-": round(float((xn > 0).mean() * 100), 1),
            "mean_pos": round(float(xp.mean()), 3),
            "mean_neg": round(float(xn.mean()), 3),
            "fold_change": round(float(fc), 2),
            "p_val": f"{pv:.2e}",
        })
    df_out = pd.DataFrame(rows).sort_values("fold_change", ascending=False)
    print(df_out.to_string(index=False))
    return df_out

# A. What defines NR3C2+ vs NR3C2- Hashimoto's thyrocytes?
thy_panel = [
    # Thyroid hormone synthesis / identity
    "TG", "TPO", "TSHR", "PAX8", "NKX2-1", "SLC5A5", "DUOX2", "IYD", "PDE8B",
    # Mineralocorticoid / cortisol metabolism & ion homeostasis
    "HSD11B2", "HSD11B1", "SGK1", "SCNN1A", "ATP1A1", "FKBP5",
    # Survival / stress vs antigen presentation / apoptosis
    "BCL2", "MCL1", "HLA-DRA", "HLA-DPA1", "CD74", "STAT1", "CXCL10", "FAS", "BAX", "CASP3"
]
df_nr_mech = compare_pos_vs_neg("Thyrocyte", ["Patient_8", "Patient_9"], "NR3C2", thy_panel)
df_nr_mech.to_csv("results/tables/mech_nr3c2_thyrocytes.csv", index=False)

# B. What defines S1PR4+ vs S1PR4- Hashimoto's T/NK cells?
t_panel = [
    "CD4", "CD8A", "CD8B", "CCR7", "SELL", "TCF7", "IL7R",
    "GZMB", "GZMK", "PRF1", "IFNG", "CXCL13", "PDCD1", "CTLA4", "FOXP3", "ITK", "S1PR1", "KLF2"
]
df_s1p_t = compare_pos_vs_neg("T_NK_cell", ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], "S1PR4", t_panel)
df_s1p_t.to_csv("results/tables/mech_s1pr4_tcells.csv", index=False)

# C. What defines S1PR4+ vs S1PR4- Hashimoto's Myeloid cells?
my_panel = [
    "CD14", "FCGR3A", "S100A8", "S100A9", "FCN1", "IL1B", "TNF", "CXCL9", "CXCL10",
    "C1QA", "APOE", "CD68", "HLA-DRA", "CD86", "FCER1A", "CLEC9A", "LAMP3", "CCR7"
]
df_s1p_m = compare_pos_vs_neg("Myeloid", ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], "S1PR4", my_panel)
df_s1p_m.to_csv("results/tables/mech_s1pr4_myeloid.csv", index=False)
