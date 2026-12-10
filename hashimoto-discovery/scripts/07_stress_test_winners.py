import time
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats
import anndata as ad

FDA_URL = "https://api.fda.gov/drug/event.json"
HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}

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
print("STRESS TEST A: IS APREMILAST REAL PROTECTION OR GI DILUTION?")
print("(Strictly Psoriasis-Indication Matched + Negative Control Outcomes)")
print("==========================================================")
PSO_DRUGS = ["APREMILAST", "METHOTREXATE", "ADALIMUMAB", "SECUKINUMAB", "USTEKINUMAB", "DEUCRAVACITINIB"]
OUTCOMES = {
    "Hypothyroidism":   'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"',
    "Hyperthyroidism":  'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"',
    "Hypertension_NC":  'patient.reaction.reactionmeddrapt.exact:"HYPERTENSION"',
    "Diabetes_NC":      'patient.reaction.reactionmeddrapt.exact:("TYPE 2 DIABETES MELLITUS" OR "DIABETES MELLITUS")',
    "Osteoarth_NC":     'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"',
}

pso_rows = []
for drug in PSO_DRUGS:
    base = f'patient.drug.openfda.generic_name.exact:"{drug}" AND patient.drug.drugindication.exact:"PSORIASIS"'
    n_tot = fda_count(base)
    time.sleep(0.22)
    # Also check Healthcare-Professional-Only reports (removes consumer diarrhea noise!)
    base_hcp = f'{base} AND primarysource.qualification:(1 OR 2 OR 3)'
    n_hcp = fda_count(base_hcp)
    time.sleep(0.22)
    a_hcp_hypo = fda_count(f'{base_hcp} AND {OUTCOMES["Hypothyroidism"]}')
    time.sleep(0.22)

    rec = {"drug": drug, "pso_total": n_tot, "hcp_total": n_hcp, "hcp_hypo_per10k": round(a_hcp_hypo / max(n_hcp, 1) * 10000, 1)}
    for oname, oq in OUTCOMES.items():
        cnt = fda_count(f'{base} AND {oq}')
        time.sleep(0.22)
        rec[f"{oname}_n"] = cnt
        rec[f"{oname}_per10k"] = round(cnt / max(n_tot, 1) * 10000, 1)
    pso_rows.append(rec)

df_pso = pd.DataFrame(pso_rows)
df_pso.to_csv("results/tables/stress_test_apremilast_psoriasis.csv", index=False)
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
rate_cols = ["drug", "pso_total", "Hypothyroidism_per10k", "hcp_hypo_per10k", "Hyperthyroidism_per10k", "Hypertension_NC_per10k", "Diabetes_NC_per10k", "Osteoarth_NC_per10k"]
print(df_pso[rate_cols].to_string(index=False))

# Head-to-head Psoriasis HCP-Only ROR: Apremilast vs Pooled Biologics/MTX
ap = df_pso[df_pso["drug"] == "APREMILAST"].iloc[0]
comp = df_pso[df_pso["drug"].isin(["METHOTREXATE", "ADALIMUMAB", "SECUKINUMAB", "USTEKINUMAB"])]
print("\nApremilast vs Pooled Psoriasis Comparators (ALL Psoriasis Reports):")
for oname in OUTCOMES.keys():
    a = int(ap[f"{oname}_n"])
    b = int(ap["pso_total"] - a)
    c = int(comp[f"{oname}_n"].sum())
    d = int(comp["pso_total"].sum() - c)
    ror, lo, hi, pval = calc_ror(a, b, c, d)
    print(f"  {oname:16s} -> ROR = {ror:.2f} [{lo:.2f}-{hi:.2f}], p = {pval:.2e}")

print("\n==========================================================")
print("STRESS TEST B: IS NR3C2 / SPIRO+EPLERENONE REAL OR PCOS/AMIODARONE?")
print("(Strictly Hypertension / Heart Failure; Excluding Amiodarone & Lithium)")
print("==========================================================")
EXCLUDE_TOX = 'NOT patient.drug.openfda.generic_name.exact:("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB")'
CV_IND = 'patient.drug.drugindication.exact:("HYPERTENSION" OR "CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE")'

cv_rows = []
for drug in ["SPIRONOLACTONE", "EPLERENONE", "FINERENONE", "HYDROCHLOROTHIAZIDE", "FUROSEMIDE"]:
    for sex_code, sex_lbl in [("ALL", "ALL"), ("2", "FEMALE"), ("1", "MALE")]:
        sex_q = "" if sex_code == "ALL" else f" AND patient.patientsex:{sex_code}"
        base = f'patient.drug.openfda.generic_name.exact:"{drug}" AND {CV_IND} AND {EXCLUDE_TOX}{sex_q}'
        n_tot = fda_count(base)
        time.sleep(0.22)
        n_hypo = fda_count(f'{base} AND patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"')
        time.sleep(0.22)
        cv_rows.append({
            "drug": drug, "sex": sex_lbl, "cv_reports": n_tot, "hypo_n": n_hypo,
            "hypo_per_10k": round(n_hypo / max(n_tot, 1) * 10000, 1)
        })

df_cv = pd.DataFrame(cv_rows)
df_cv.to_csv("results/tables/stress_test_nr3c2_cv_clean.csv", index=False)
print(df_cv.to_string(index=False))

print("\nClean CV-Only Head-to-Head (vs Pooled HCTZ + Furosemide, Excl. Amiodarone/Lithium):")
for sex_lbl in ["ALL", "FEMALE", "MALE"]:
    ctrl = df_cv[(df_cv["drug"].isin(["HYDROCHLOROTHIAZIDE", "FUROSEMIDE"])) & (df_cv["sex"] == sex_lbl)]
    c = int(ctrl["hypo_n"].sum())
    d = int(ctrl["cv_reports"].sum() - c)
    for drug in ["SPIRONOLACTONE", "EPLERENONE"]:
        row = df_cv[(df_cv["drug"] == drug) & (df_cv["sex"] == sex_lbl)].iloc[0]
        a = int(row["hypo_n"])
        b = int(row["cv_reports"] - a)
        ror, lo, hi, pval = calc_ror(a, b, c, d)
        print(f"  {sex_lbl:6s} | {drug:14s} vs HCTZ+Furo -> ROR = {ror:.2f} [{lo:.2f}-{hi:.2f}], p = {pval:.2e}")

print("\n==========================================================")
print("STRESS TEST C: CHECK ALL NEIGHBOR GENES AT chr4:148.2-149.2Mb (NR3C2 LOCUS)")
print("==========================================================")
try:
    genes_reg = requests.get(
        "https://rest.ensembl.org/overlap/region/human/4:148000000-149200000",
        params={"feature": "gene"},
        headers=HEADERS_JSON,
        timeout=30
    ).json()
    coding = [g for g in genes_reg if g.get("biotype") == "protein_coding"]
    print(f"  Protein-coding genes near NR3C2 lead SNP (chr4:148,732,727):")
    for g in sorted(coding, key=lambda x: x["start"]):
        dist = min(abs(148732727 - g["start"]), abs(148732727 - g["end"]))
        if g["start"] <= 148732727 <= g["end"]:
            dist = 0
        print(f"    {g.get('external_name','?'):12s} | chr4:{g['start']:,}-{g['end']:,} | dist_to_lead={dist:,} bp")
except Exception as e:
    print("  Ensembl region check error:", e)

# Check GTEx Thyroid eQTLs for rs34334084 / rs10009291 across ALL genes (pleiotropy check!)
try:
    for rsid in ["rs10009291", "rs34334084"]:
        er = requests.get(
            "https://gtexportal.org/api/v2/association/singleTissueEqtl",
            params={"snpId": rsid, "tissueSiteDetailId": "Thyroid", "datasetId": "gtex_v8"},
            timeout=30
        ).json()
        print(f"\n  ALL GTEx v8 Thyroid eQTL genes hit by {rsid}:")
        for row in er.get("data", []):
            print(f"    Gene: {row.get('geneSymbol'):12s} | NES: {row.get('nes'):+.3f} | p = {row.get('pValue'):.2e}")
except Exception as e:
    print("  GTEx pleiotropy check error:", e)

print("\n==========================================================")
print("STRESS TEST D: ALL 4 PDE4 ISOFORMS (PDE4A/B/C/D) IN 50,666-CELL THYROID ATLAS")
print("==========================================================")
adata = ad.read_h5ad("data/processed/thyroid_paratumor_qc.h5ad")
pdes = [g for g in ["PDE4A", "PDE4B", "PDE4C", "PDE4D", "PDE8B"] if g in adata.var_names]
rows = []
for ct in ["Thyrocyte", "T_NK_cell", "B_Plasma", "Myeloid"]:
    sub = adata[adata.obs["cell_type"] == ct, pdes].X
    pct = np.asarray((sub > 0).mean(axis=0)).ravel() * 100
    for g, p in zip(pdes, pct):
        rows.append({"gene": g, "cell_type": ct, "pct": round(float(p), 1)})
print("% of Cells Expressing Each PDE Isoform:")
print(pd.DataFrame(rows).pivot(index="gene", columns="cell_type", values="pct").reindex(pdes)[["Thyrocyte", "T_NK_cell", "B_Plasma", "Myeloid"]].to_string())

# Within-cell-type HT vs Ctrl for PDE4B & PDE4D in T/NK, B, Myeloid, Thyrocyte
print("\nWithin-Cell-Type HT vs Control for PDE4B & PDE4D:")
for ct, ht_p, ct_p in [
    ("Thyrocyte", ["Patient_8", "Patient_9"], ["Patient_5"]),
    ("T_NK_cell", ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], ["Patient_5"]),
    ("Myeloid",   ["Patient_1", "Patient_2", "Patient_3", "Patient_9"], ["Patient_5"]),
]:
    m_ht = (adata.obs["cell_type"] == ct) & (adata.obs["patient"].isin(ht_p))
    m_ct = (adata.obs["cell_type"] == ct) & (adata.obs["patient"].isin(ct_p))
    for g in ["PDE4B", "PDE4D"]:
        if g not in adata.var_names:
            continue
        x_ht = np.asarray(adata[m_ht, g].X.todense()).ravel()
        x_ct = np.asarray(adata[m_ct, g].X.todense()).ravel()
        _, pv = stats.mannwhitneyu(x_ht, x_ct)
        print(f"  {ct:10s} | {g} | HT: {x_ht.mean():.3f} ({(x_ht>0).mean()*100:.1f}%) vs Ctrl: {x_ct.mean():.3f} ({(x_ct>0).mean()*100:.1f}%) | ratio={(x_ht.mean()+1e-4)/(x_ct.mean()+1e-4):.2f}x | p={pv:.2e}")

print("\n==========================================================")
print("STRESS TEST E: OPEN TARGETS PHEWAS FOR S1PR4 R243C & NR3C2 rs10009291")
print("==========================================================")
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
q_var = """
query VarPheWAS($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    credibleSets(page: {index: 0, size: 15}) {
      rows {
        study {
          id
          traitFromSource
          studyType
        }
        beta
        pValueMantissa
        pValueExponent
      }
    }
  }
}
"""
for lbl, vid in [("S1PR4_R243C", "19_3179519_C_T"), ("NR3C2_lead", "4_148732727_A_G")]:
    try:
        res = requests.post(OT_URL, json={"query": q_var, "variables": {"vid": vid}}, timeout=40).json()
        v = res.get("data", {}).get("variant")
        print(f"\n  PheWAS Credible Sets for {lbl} ({vid}):")
        if v and v.get("credibleSets", {}).get("rows"):
            for r in v["credibleSets"]["rows"][:12]:
                st = r.get("study") or {}
                if st.get("studyType") == "gwas":
                    pstr = f"{r.get('pValueMantissa', 0):.1f}e{r.get('pValueExponent', 0)}"
                    print(f"    beta={r.get('beta', 0):+.4f} | p={pstr:9s} | {st.get('traitFromSource')}")
        else:
            print("    No credible sets returned for exact allele order (check ref/alt).")
    except Exception as e:
        print(f"    PheWAS error for {lbl}:", e)
