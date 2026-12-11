import os
import json
import time
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats

os.makedirs("data/snapshots/faers", exist_ok=True)
os.makedirs("results/v2_audit", exist_ok=True)

FDA_URL = "https://api.fda.gov/drug/event.json"

def fda_get(params):
    for attempt in range(4):
        try:
            r = requests.get(FDA_URL, params=params, timeout=45)
            if r.status_code == 404:
                return None
            if r.status_code == 200:
                return r.json()
            if r.status_code == 429:
                time.sleep(2.5 * (attempt + 1))
                continue
        except Exception:
            time.sleep(1.5)
    return None

def fda_count(q):
    res = fda_get({"search": q, "limit": 1})
    time.sleep(0.22)
    return int(res["meta"]["results"]["total"]) if res else 0

def calc_ror(a, b, c, d):
    if min(a, b, c, d) == 0:
        a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a2, b2, c2, d2 = float(a), float(b), float(c), float(d)
    ror = (a2 * d2) / (b2 * c2)
    se = np.sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2)
    lo, hi = np.exp(np.log(ror) - 1.96 * se), np.exp(np.log(ror) + 1.96 * se)
    _, pval = stats.fisher_exact([[int(a), int(b)], [int(c), int(d)]])
    return round(float(ror), 3), round(float(lo), 3), round(float(hi), 3), float(pval)

EXCL_TOX = 'NOT patient.drug.openfda.generic_name.exact:("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB" OR "IPILIMUMAB" OR "ATEZOLIZUMAB" OR "INTERFERON ALFA-2B" OR "SUNITINIB")'

OUTCOMES = {
    "Hypothyroidism":     'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"',
    "TSH_Increased":      'patient.reaction.reactionmeddrapt.exact:"BLOOD THYROID STIMULATING HORMONE INCREASED"',
    "Autoimmune_Thy":     'patient.reaction.reactionmeddrapt.exact:("AUTOIMMUNE THYROIDITIS" OR "THYROIDITIS")',
    "Hyperthyroidism_NC": 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"',
    "Osteoarthritis_NC":  'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"',
    "Cataract_NC":        'patient.reaction.reactionmeddrapt.exact:"CATARACT"',
    "BackPain_NC":        'patient.reaction.reactionmeddrapt.exact:"BACK PAIN"',
}

print("=== PART 1: MUTUALLY EXCLUSIVE, INDICATION-STRATIFIED FAERS AUDIT ===")

STRATA = [
    {
        "cohort": "HF_ONLY",
        "ind_q": 'patient.drug.drugindication.exact:("CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE" OR "CARDIAC FAILURE CHRONIC")',
        "arms": {
            "SPIRONOLACTONE_ONLY": 'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name.exact:("EPLERENONE" OR "FINERENONE" OR "FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE" OR "HYDROCHLOROTHIAZIDE")',
            "EPLERENONE_ONLY":     'patient.drug.openfda.generic_name.exact:"EPLERENONE" AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "FINERENONE" OR "FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE" OR "HYDROCHLOROTHIAZIDE")',
            "LOOP_DIURETIC_CTRL":  'patient.drug.openfda.generic_name.exact:("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE") AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")',
            "SPIRO_PLUS_LOOP":     'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND patient.drug.openfda.generic_name.exact:("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE") AND NOT patient.drug.openfda.generic_name.exact:("EPLERENONE" OR "FINERENONE")',
            "EPLER_PLUS_LOOP":     'patient.drug.openfda.generic_name.exact:"EPLERENONE" AND patient.drug.openfda.generic_name.exact:("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE") AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "FINERENONE")',
        },
        "ctrl_arm": "LOOP_DIURETIC_CTRL",
    },
    {
        "cohort": "HTN_ONLY",
        "ind_q": 'patient.drug.drugindication.exact:"HYPERTENSION" AND NOT patient.drug.drugindication.exact:("CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE")',
        "arms": {
            "SPIRONOLACTONE_ONLY": 'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name.exact:("EPLERENONE" OR "FINERENONE" OR "HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "FUROSEMIDE")',
            "EPLERENONE_ONLY":     'patient.drug.openfda.generic_name.exact:"EPLERENONE" AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "FINERENONE" OR "HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "FUROSEMIDE")',
            "THIAZIDE_CTRL":       'patient.drug.openfda.generic_name.exact:("HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE") AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")',
        },
        "ctrl_arm": "THIAZIDE_CTRL",
    },
    {
        "cohort": "CKD_T2D_FINERENONE",
        "ind_q": 'patient.drug.drugindication.exact:("CHRONIC KIDNEY DISEASE" OR "DIABETIC NEPHROPATHY" OR "TYPE 2 DIABETES MELLITUS" OR "DIABETES MELLITUS")',
        "arms": {
            "FINERENONE_ONLY": 'patient.drug.openfda.generic_name.exact:"FINERENONE" AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE" OR "EMPAGLIFLOZIN" OR "DAPAGLIFLOZIN")',
            "SGLT2I_CTRL":     'patient.drug.openfda.generic_name.exact:("EMPAGLIFLOZIN" OR "DAPAGLIFLOZIN") AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")',
        },
        "ctrl_arm": "SGLT2I_CTRL",
    },
]

raw_rows = []
for st in STRATA:
    cohort = st["cohort"]
    print(f"\n--- Cohort: {cohort} ---")
    for arm_name, arm_q in st["arms"].items():
        for sub_lbl, extra_q in [
            ("ALL", ""),
            ("HCP_ONLY", " AND primarysource.qualification:(1 OR 2 OR 3)"),
            ("FEMALE", " AND patient.patientsex:2"),
            ("MALE", " AND patient.patientsex:1"),
        ]:
            base = f"({arm_q}) AND ({st['ind_q']}) AND {EXCL_TOX}{extra_q}"
            n_tot = fda_count(base)
            rec = {"cohort": cohort, "arm": arm_name, "stratum": sub_lbl, "total_reports": n_tot}
            out_keys = list(OUTCOMES.keys()) if sub_lbl in ("ALL", "HCP_ONLY") else ["Hypothyroidism", "TSH_Increased"]
            for ok in out_keys:
                rec[f"{ok}_n"] = fda_count(f"({base}) AND {OUTCOMES[ok]}")
            raw_rows.append(rec)
            print(f"  {arm_name:20s} | {sub_lbl:8s} | N={n_tot:6,d} | Hypo={rec.get('Hypothyroidism_n',0):4d} ({rec.get('Hypothyroidism_n',0)/max(n_tot,1)*10000:5.1f}/10k)")

df_raw = pd.DataFrame(raw_rows)
df_raw.to_csv("results/v2_audit/faers_v2_mutually_exclusive_raw.csv", index=False)

ror_rows = []
for st in STRATA:
    cohort = st["cohort"]
    ctrl_arm = st["ctrl_arm"]
    for sub_lbl in ["ALL", "HCP_ONLY", "FEMALE", "MALE"]:
        ctrl_r = df_raw[(df_raw["cohort"] == cohort) & (df_raw["arm"] == ctrl_arm) & (df_raw["stratum"] == sub_lbl)].iloc[0]
        out_keys = list(OUTCOMES.keys()) if sub_lbl in ("ALL", "HCP_ONLY") else ["Hypothyroidism", "TSH_Increased"]
        for arm_name in st["arms"].keys():
            if arm_name == ctrl_arm:
                continue
            row = df_raw[(df_raw["cohort"] == cohort) & (df_raw["arm"] == arm_name) & (df_raw["stratum"] == sub_lbl)].iloc[0]
            for ok in out_keys:
                a = int(row.get(f"{ok}_n", 0) or 0)
                b = int(row["total_reports"] - a)
                c = int(ctrl_r.get(f"{ok}_n", 0) or 0)
                d = int(ctrl_r["total_reports"] - c)
                ror, lo, hi, pv = calc_ror(a, b, c, d)
                ror_rows.append({
                    "cohort": cohort, "arm": arm_name, "comparator": ctrl_arm, "stratum": sub_lbl, "outcome": ok,
                    "a_cases": a, "n_arm": int(row["total_reports"]), "rate_arm_10k": round(a / max(row["total_reports"], 1) * 10000, 1),
                    "c_ctrl": c, "n_ctrl": int(ctrl_r["total_reports"]), "rate_ctrl_10k": round(c / max(ctrl_r["total_reports"], 1) * 10000, 1),
                    "ROR": ror, "CI_95": f"[{lo:.2f}-{hi:.2f}]", "p_val": f"{pv:.2e}",
                })

df_ror = pd.DataFrame(ror_rows)
df_ror.to_csv("results/v2_audit/faers_v2_mutually_exclusive_rors.csv", index=False)
print("\n=== KEY MUTUALLY EXCLUSIVE HYPOTHYROIDISM RORs ===")
print(df_ror[df_ror["outcome"] == "Hypothyroidism"][["cohort", "arm", "stratum", "a_cases", "n_arm", "rate_arm_10k", "rate_ctrl_10k", "ROR", "CI_95", "p_val"]].to_string(index=False))

print("\n=== PART 2: RECORD-LEVEL DEDUPLICATION & SAME-DRUG-OBJECT BINDING AUDIT ===")

def fetch_all_records(query, max_records=2000):
    records = []
    skip = 0
    while skip < max_records:
        res = fda_get({"search": query, "limit": 100, "skip": skip})
        time.sleep(0.25)
        if not res or not res.get("results"):
            break
        batch = res["results"]
        records.extend(batch)
        if len(batch) < 100:
            break
        skip += 100
    return records

def audit_records(drug_name, records, valid_inds):
    by_id = {}
    for rec in records:
        sid = str(rec.get("safetyreportid", ""))
        ver = int(rec.get("safetyreportversion", 0) or 0)
        if sid not in by_id or ver > by_id[sid][0]:
            by_id[sid] = (ver, rec)
    dedup_recs = [v[1] for v in by_id.values()]

    comp_keys = set()
    same_drug_ind_ok = 0
    primary_suspect = 0
    secondary_suspect = 0
    concomitant = 0
    other_ind_leak = {}

    for rec in dedup_recs:
        pt = rec.get("patient", {})
        ck = (pt.get("patientsex"), pt.get("patientonsetage"), rec.get("occurcountry"), rec.get("receivedate"))
        comp_keys.add(ck)
        matched_drug = None
        for d in pt.get("drug", []):
            gnames = [g.upper() for g in (d.get("openfda", {}).get("generic_name") or [])]
            mp = str(d.get("medicinalproduct", "")).upper()
            if drug_name in gnames or drug_name in mp:
                matched_drug = d
                break
        if matched_drug:
            role = str(matched_drug.get("drugcharacterization", ""))
            if role == "1":
                primary_suspect += 1
            elif role == "2":
                concomitant += 1
            elif role == "3":
                secondary_suspect += 1
            ind = str(matched_drug.get("drugindication", "MISSING")).upper()
            if any(vi in ind for vi in valid_inds):
                same_drug_ind_ok += 1
            else:
                other_ind_leak[ind] = other_ind_leak.get(ind, 0) + 1

    return {
        "drug": drug_name,
        "raw_records": len(records),
        "unique_safetyreportid": len(dedup_recs),
        "unique_demo_date_keys": len(comp_keys),
        "same_drug_indication_verified": same_drug_ind_ok,
        "role_1_primary_suspect": primary_suspect,
        "role_2_concomitant": concomitant,
        "role_3_interacting": secondary_suspect,
        "top_leaked_indications": str(sorted(other_ind_leak.items(), key=lambda x: -x[1])[:5]),
    }

audit_list = []
for drug in ["SPIRONOLACTONE", "EPLERENONE"]:
    q_cv_hypo = (
        f'patient.drug.openfda.generic_name.exact:"{drug}" AND '
        'patient.drug.drugindication.exact:("HYPERTENSION" OR "CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE") AND '
        f'{EXCL_TOX} AND {OUTCOMES["Hypothyroidism"]}'
    )
    recs = fetch_all_records(q_cv_hypo, max_records=1000)
    with open(f"data/snapshots/faers/{drug.lower()}_cv_hypo_records.json", "w") as f:
        json.dump(recs, f)
    audit_list.append(audit_records(drug, recs, ["HYPERTENSION", "CARDIAC FAILURE", "HEART FAILURE"]))

df_rec_audit = pd.DataFrame(audit_list)
df_rec_audit.to_csv("results/v2_audit/faers_v2_record_level_audit.csv", index=False)
print(df_rec_audit.to_string(index=False))

print("\n=== PART 3: MUTUALLY EXCLUSIVE APREMILAST PSORIASIS AUDIT ===")
PSO_OUT = {
    "Hypothyroidism":  'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"',
    "Hyperthyroidism": 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"',
    "Hypertension_NC": 'patient.reaction.reactionmeddrapt.exact:"HYPERTENSION"',
    "Diabetes_NC":     'patient.reaction.reactionmeddrapt.exact:("TYPE 2 DIABETES MELLITUS" OR "DIABETES MELLITUS")',
    "Osteoarth_NC":    'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"',
}
pso_ap_q = 'patient.drug.openfda.generic_name.exact:"APREMILAST" AND NOT patient.drug.openfda.generic_name.exact:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB") AND patient.drug.drugindication.exact:"PSORIASIS"'
pso_ct_q = 'patient.drug.openfda.generic_name.exact:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB") AND NOT patient.drug.openfda.generic_name.exact:"APREMILAST" AND patient.drug.drugindication.exact:"PSORIASIS"'

n_ap, n_ct = fda_count(pso_ap_q), fda_count(pso_ct_q)
ap_rows = []
for ok, oq in PSO_OUT.items():
    a = fda_count(f"({pso_ap_q}) AND {oq}")
    c = fda_count(f"({pso_ct_q}) AND {oq}")
    ror, lo, hi, pv = calc_ror(a, n_ap - a, c, n_ct - c)
    ap_rows.append({"outcome": ok, "ap_cases": a, "ap_n": n_ap, "ctrl_cases": c, "ctrl_n": n_ct, "ROR": ror, "CI_95": f"[{lo:.2f}-{hi:.2f}]", "p_val": f"{pv:.2e}"})
df_ap_v2 = pd.DataFrame(ap_rows)
df_ap_v2.to_csv("results/v2_audit/faers_v2_apremilast_mutually_exclusive.csv", index=False)
print(df_ap_v2.to_string(index=False))
