import os
import re
import glob
import json
import time
import math
import socket
import datetime
import requests
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v4_audit", exist_ok=True)
SESS = requests.Session()
REPORT = {"generated_utc": datetime.datetime.utcnow().isoformat() + "Z"}

def ror_stats(a, N1, c, N0):
    b, d = N1 - a, N0 - c
    if min(a, b, c, d) <= 0:
        a_, b_, c_, d_ = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        cc_flag = True
    else:
        a_, b_, c_, d_ = a, b, c, d
        cc_flag = False
    ror = (a_ * d_) / (b_ * c_)
    se = math.sqrt(1/a_ + 1/b_ + 1/c_ + 1/d_)
    lo, hi = math.exp(math.log(ror) - 1.96*se), math.exp(math.log(ror) + 1.96*se)
    _, p = stats.fisher_exact([[a, b], [c, d]])
    return {
        "a": int(a), "b": int(b), "N1": int(N1), "rate1_10k": round(10000*a/max(N1,1), 2),
        "c": int(c), "d": int(d), "N0": int(N0), "rate0_10k": round(10000*c/max(N0,1), 2),
        "ror": round(ror, 2), "ci_lo": round(lo, 2), "ci_hi": round(hi, 2),
        "fisher_p": float(p), "continuity_corrected": cc_flag
    }

def faers_get(url, params=None):
    for attempt in range(5):
        try:
            r = SESS.get(url, params=params, timeout=45)
            if r.status_code == 429:
                time.sleep(2.5 * (attempt + 1))
                continue
            return r
        except Exception:
            time.sleep(2.0 * (attempt + 1))
    return None

def fcnt(q):
    r = faers_get("https://api.fda.gov/drug/event.json", {"search": q, "limit": 1})
    time.sleep(0.25)
    if r is None:
        return -1
    if r.status_code == 200:
        return int(r.json()["meta"]["results"]["total"])
    if r.status_code == 404:
        return 0
    return -1

def stream_all_faers_records(q, label, sleep_s=1.55):
    """Exact cursor-paginated download (limit=1000) of ALL records in a FAERS arm."""
    url = "https://api.fda.gov/drug/event.json"
    params = {"search": q, "limit": 1000}
    recs = []
    page = 0
    while url:
        page += 1
        r = faers_get(url, params=params)
        params = None  # next URL already contains query + search_after
        if r is None or r.status_code != 200:
            if r is not None and r.status_code != 404:
                print(f"    [WARN {label} p{page}: HTTP {r.status_code}]", flush=True)
            break
        js = r.json()
        batch = js.get("results", [])
        if not batch:
            break
        recs.extend(batch)
        nxt = r.links.get("next", {}).get("url")
        if page % 10 == 0 or not nxt:
            print(f"    [{label}] fetched {len(recs):,} records (page {page})", flush=True)
        url = nxt
        if url:
            time.sleep(sleep_s)
    return recs

# ==============================================================================
# 1. TRUE NON-FINNGEN INDEPENDENT GWAS LOOKUP (OPEN TARGETS v4)
# ==============================================================================
print("=" * 80, flush=True)
print("1. NON-FINNGEN INDEPENDENT GWAS LOOKUP FOR NR3C2 (rs28435578) & S1PR4 (rs61731111)", flush=True)
print("=" * 80, flush=True)

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
Q_VAR = """
query V($vid: String!) {
  variant(variantId: $vid) {
    id rsIds
    credibleSets(studyTypes: [gwas], page: {index: 0, size: 100}) {
      rows {
        studyId
        study {
          traitFromSource
          publicationFirstAuthor
          publicationDate
          nSamples
          nCases
          cohorts
        }
        beta
        pValueMantissa
        pValueExponent
        locus(variantIds: [$vid]) {
          rows { posteriorProbability }
        }
      }
    }
  }
}
"""
indep_rows = []
for gene, vid in [("NR3C2_rs28435578", "4_148725386_T_C"), ("S1PR4_rs61731111", "19_3179769_C_T")]:
    try:
        resp = SESS.post(OT_URL, json={"query": Q_VAR, "variables": {"vid": vid}}, timeout=45).json()
        rows = (((resp.get("data") or {}).get("variant") or {}).get("credibleSets") or {}).get("rows", [])
        print(f"  {gene} ({vid}): {len(rows)} GWAS credible-set entries returned", flush=True)
        for row in rows:
            st = row.get("study") or {}
            trait = str(st.get("traitFromSource") or "")
            if not any(k in trait.lower() for k in ("hypothyroid", "thyroid", "hashimoto", "graves", "tsh", "myxedema")):
                continue
            cohorts = st.get("cohorts") or []
            coh_str = ",".join(cohorts) if isinstance(cohorts, list) else str(cohorts)
            ov_fg = ("finngen" in coh_str.lower()) or ("finngen" in str(row.get("studyId", "")).lower())
            p_val = float(row["pValueMantissa"]) * (10.0 ** int(row["pValueExponent"])) if row.get("pValueMantissa") is not None else np.nan
            lrows = ((row.get("locus") or {}).get("rows") or [])
            pip = float(lrows[0]["posteriorProbability"]) if lrows else np.nan
            rec = {
                "target": gene, "studyId": row["studyId"], "author": st.get("publicationFirstAuthor"),
                "date": st.get("publicationDate"), "trait": trait[:55],
                "nSamples": st.get("nSamples"), "nCases": st.get("nCases"),
                "cohorts": coh_str[:65], "overlaps_FinnGen": ov_fg,
                "beta": row.get("beta"), "p": p_val, "pip": pip
            }
            indep_rows.append(rec)
            print(f"    {row['studyId']:24s} | ovFG={str(ov_fg):5s} | {str(st.get('publicationFirstAuthor'))[:12]:12s} | "
                  f"nCases={str(st.get('nCases')):>7s} | p={p_val:.1e} | PIP={pip:.3f} | {trait[:40]} | [{coh_str[:40]}]", flush=True)
    except Exception as e:
        print(f"  [OT lookup error {gene}: {e}]", flush=True)
pd.DataFrame(indep_rows).to_csv("results/v4_audit/v4_gwas_overlap_and_independence.csv", index=False)

# ==============================================================================
# 2. EXACT DRUG-OBJECT-LEVEL ROLE-1 & DEDUP FAERS DENOMINATORS (ALL HF & HTN ARMS)
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("2. EXACT DRUG-OBJECT-LEVEL ROLE-1, ROLE-1+3 & DEDUP FAERS DENOMINATORS", flush=True)
print("=" * 80, flush=True)

live_total_faers = fcnt('_exists_:safetyreportid')
print(f"  Live OpenFDA total FAERS reports: {live_total_faers:,}", flush=True)
REPORT["live_openfda_total_reports"] = live_total_faers

TOX_GEN = '("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB" OR "IPILIMUMAB" OR "ATEZOLIZUMAB" OR "DURVALUMAB" OR "AVELUMAB" OR "INTERFERON ALFA-2B" OR "SUNITINIB")'
TOX_MED = '("AMIODARONE" OR "CORDARONE" OR "PACERONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "KEYTRUDA" OR "NIVOLUMAB" OR "OPDIVO" OR "IPILIMUMAB" OR "YERVOY" OR "ATEZOLIZUMAB" OR "DURVALUMAB" OR "AVELUMAB" OR "INTERFERON" OR "SUNITINIB" OR "SUTENT")'
NO_TOX = f'AND NOT patient.drug.openfda.generic_name:{TOX_GEN} AND NOT patient.drug.medicinalproduct:{TOX_MED}'

LOOPS_GEN = '("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE")'
LOOPS_MED = '("FUROSEMIDE" OR "LASIX" OR "TORSEMIDE" OR "TORASEMIDE" OR "BUMETANIDE")'
NO_LOOPS = f'AND NOT patient.drug.openfda.generic_name:{LOOPS_GEN} AND NOT patient.drug.medicinalproduct:{LOOPS_MED}'

THIAZ_GEN = '("HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "INDAPAMIDE" OR "METOLAZONE")'
THIAZ_MED = '("HYDROCHLOROTHIAZIDE" OR "HCTZ" OR "CHLORTHALIDONE" OR "INDAPAMIDE" OR "METOLAZONE")'
NO_THIAZ = f'AND NOT patient.drug.openfda.generic_name:{THIAZ_GEN} AND NOT patient.drug.medicinalproduct:{THIAZ_MED}'

MRAS_GEN = '("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")'
MRAS_MED = '("SPIRONOLACTONE" OR "ALDACTONE" OR "EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA")'
NO_MRAS = f'AND NOT patient.drug.openfda.generic_name:{MRAS_GEN} AND NOT patient.drug.medicinalproduct:{MRAS_MED}'

HF_IND = 'patient.drug.drugindication.exact:("CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE" OR "CARDIAC FAILURE CHRONIC")'
HTN_IND = 'patient.drug.drugindication.exact:"HYPERTENSION" AND NOT patient.drug.drugindication.exact:("CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE" OR "CARDIAC FAILURE CHRONIC")'

COHORT_DEFS = {
    "HF_Spiro_Only":  (f'{HF_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA") {NO_LOOPS} {NO_TOX}',
                       ("spironolactone", "aldactone")),
    "HF_Epler_Only":  (f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_LOOPS} {NO_TOX}',
                       ("eplerenone", "inspra")),
    "HF_Epler_Loop":  (f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND patient.drug.openfda.generic_name:{LOOPS_GEN} AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_TOX}',
                       ("eplerenone", "inspra")),
    "HF_Loop_Ctrl":   (f'{HF_IND} AND patient.drug.openfda.generic_name:{LOOPS_GEN} {NO_MRAS} {NO_TOX}',
                       ("furosemide", "torsemide", "bumetanide", "lasix")),
    "HTN_Spiro_Only": (f'{HTN_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA") {NO_THIAZ} {NO_TOX}',
                       ("spironolactone", "aldactone")),
    "HTN_Epler_Only": (f'{HTN_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_THIAZ} {NO_TOX}',
                       ("eplerenone", "inspra")),
    "HTN_Thiaz_Ctrl": (f'{HTN_IND} AND patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_MRAS} {NO_TOX}',
                       ("hydrochlorothiazide", "hctz", "chlorthalidone", "indapamide", "metolazone")),
}

TOX_CHK = ("amiodarone", "cordarone", "pacerone", "lithium", "pembrolizumab", "keytruda",
           "nivolumab", "opdivo", "ipilimumab", "yervoy", "atezolizumab", "durvalumab",
           "avelumab", "interferon", "sunitinib", "sutent")

def summarize_arm_records(arm_name, recs, target_tokens):
    """Compute exact drug-object-level ALL, Role-1, Role-1+3, HCP, and strict-dedup counts for BOTH numerators and denominators."""
    stats_out = {}
    modes = {
        "ALL_raw": lambda r, roles: True,
        "HCP_raw": lambda r, roles: str(((r.get("primarysource") or {}).get("qualification") or "")) in ("1", "2", "3"),
        "Role1_raw": lambda r, roles: "1" in roles,
        "Role13_raw": lambda r, roles: ("1" in roles) or ("3" in roles),
        "Role1_HCP": lambda r, roles: ("1" in roles) and (str(((r.get("primarysource") or {}).get("qualification") or "")) in ("1", "2", "3")),
    }
    # Pre-parse each record once
    parsed = []
    tox_leaks = 0
    for r in recs:
        pat = r.get("patient") or {}
        drugs = pat.get("drug") or []
        rxns = {str(x.get("reactionmeddrapt") or "").upper() for x in (pat.get("reaction") or [])}
        all_dtxt = " ".join([(d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", [])) for d in drugs]).lower()
        if any(t in all_dtxt for t in TOX_CHK):
            tox_leaks += 1
        roles = set()
        for d in drugs:
            dt = ((d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", []))).lower()
            if any(tok in dt for tok in target_tokens):
                roles.add(str(d.get("drugcharacterization") or ""))
        sex = str(pat.get("patientsex") or "U")
        age = str(pat.get("patientonsetage") or "U")
        rdate = str(r.get("receiptdate") or "U")
        ctry = str(r.get("occurcountry") or "U")
        skey = (sex, age, rdate[:8], ctry)
        rkey = (sex, age, rdate[:6], ctry)
        parsed.append({"r": r, "roles": roles, "rxns": rxns, "skey": skey, "rkey": rkey, "sex": sex})

    for mname, pred in modes.items():
        sub = [p for p in parsed if pred(p["r"], p["roles"])]
        # Raw counts
        N_raw = len(sub)
        ev_raw = {
            "Hypothyroidism":  sum("HYPOTHYROIDISM" in p["rxns"] for p in sub),
            "NC_Hyperthyroid": sum("HYPERTHYROIDISM" in p["rxns"] for p in sub),
            "NC_Osteoarth":    sum("OSTEOARTHRITIS" in p["rxns"] for p in sub),
            "NC_Cataract":     sum("CATARACT" in p["rxns"] for p in sub),
            "NC_BackPain":     sum("BACK PAIN" in p["rxns"] for p in sub),
        }
        stats_out[mname] = {"N": N_raw, "events": ev_raw}
        # Strict demographic-date deduplication applied consistently to BOTH denominator & numerator!
        by_sk = {}
        for p in sub:
            k = p["skey"]
            if k not in by_sk:
                by_sk[k] = set(p["rxns"])
            else:
                by_sk[k].update(p["rxns"])
        N_dd = len(by_sk)
        ev_dd = {
            "Hypothyroidism":  sum("HYPOTHYROIDISM" in rx for rx in by_sk.values()),
            "NC_Hyperthyroid": sum("HYPERTHYROIDISM" in rx for rx in by_sk.values()),
            "NC_Osteoarth":    sum("OSTEOARTHRITIS" in rx for rx in by_sk.values()),
            "NC_Cataract":     sum("CATARACT" in rx for rx in by_sk.values()),
            "NC_BackPain":     sum("BACK PAIN" in rx for rx in by_sk.values()),
        }
        stats_out[mname.replace("_raw", "_dedup") if "_raw" in mname else mname + "_dedup"] = {"N": N_dd, "events": ev_dd}
    # Sex strata on ALL_raw
    for sex_lbl, sex_code in [("Female_raw", "2"), ("Male_raw", "1")]:
        sub = [p for p in parsed if p["sex"] == sex_code]
        stats_out[sex_lbl] = {"N": len(sub), "events": {"Hypothyroidism": sum("HYPOTHYROIDISM" in p["rxns"] for p in sub)}}
    stats_out["tox_leaks_full_arm"] = tox_leaks
    stats_out["n_fetched"] = len(parsed)
    return stats_out

arm_summaries = {}
for arm_name, (q, toks) in COHORT_DEFS.items():
    tot_api = fcnt(q)
    print(f"\n  Downloading {arm_name} (API total={tot_api:,})...", flush=True)
    recs = stream_all_faers_records(q, arm_name, sleep_s=1.55)
    arm_summaries[arm_name] = summarize_arm_records(arm_name, recs, toks)
    s = arm_summaries[arm_name]
    print(f"    DONE {arm_name}: fetched={s['n_fetched']:,} | tox_leaks={s['tox_leaks_full_arm']} | "
          f"ALL={s['ALL_raw']['events']['Hypothyroidism']}/{s['ALL_raw']['N']:,} | "
          f"Role1={s['Role1_raw']['events']['Hypothyroidism']}/{s['Role1_raw']['N']:,} "
          f"(Role1 share={100*s['Role1_raw']['N']/max(s['ALL_raw']['N'],1):.1f}%) | "
          f"Role1_dedup={s['Role1_dedup']['events']['Hypothyroidism']}/{s['Role1_dedup']['N']:,}", flush=True)

COMPARISONS = [
    ("HF_Spiro_Only",  "HF_Loop_Ctrl"),
    ("HF_Epler_Only",  "HF_Loop_Ctrl"),
    ("HF_Epler_Loop",  "HF_Loop_Ctrl"),
    ("HTN_Spiro_Only", "HTN_Thiaz_Ctrl"),
    ("HTN_Epler_Only", "HTN_Thiaz_Ctrl"),
]

print("\n[CORRECTED ROLE-SPECIFIC & DEDUPLICATED FAERS 2x2 TABLE — MATCHED NUMERATORS & DENOMINATORS]", flush=True)
corr_rows = []
for arm, ctrl in COMPARISONS:
    for mode in ["ALL_raw", "ALL_dedup", "HCP_raw", "Role1_raw", "Role1_dedup", "Role13_raw", "Role13_dedup", "Role1_HCP"]:
        outs = ["Hypothyroidism", "NC_Hyperthyroid", "NC_Osteoarth", "NC_Cataract", "NC_BackPain"] if mode in ("ALL_raw", "HCP_raw") else ["Hypothyroidism"]
        for outc in outs:
            a = arm_summaries[arm][mode]["events"][outc]
            N1 = arm_summaries[arm][mode]["N"]
            c = arm_summaries[ctrl][mode]["events"][outc]
            N0 = arm_summaries[ctrl][mode]["N"]
            res = ror_stats(a, N1, c, N0)
            row = {"arm": arm, "ctrl": ctrl, "mode": mode, "outcome": outc, **res}
            corr_rows.append(row)
            if outc == "Hypothyroidism" or mode == "HCP_raw":
                print(f"  {arm:14s} [{mode:12s}] {outc:15s} | ({a:3d}/{N1:6,d}; {res['rate1_10k']:5.1f}/10k) vs ({c:3d}/{N0:6,d}; {res['rate0_10k']:5.1f}/10k) | "
                      f"ROR={res['ror']:5.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:5.2f}] p={res['fisher_p']:.2e}", flush=True)
    if arm == "HF_Spiro_Only":
        for smode in ["Female_raw", "Male_raw"]:
            a, N1 = arm_summaries[arm][smode]["events"]["Hypothyroidism"], arm_summaries[arm][smode]["N"]
            c, N0 = arm_summaries[ctrl][smode]["events"]["Hypothyroidism"], arm_summaries[ctrl][smode]["N"]
            res = ror_stats(a, N1, c, N0)
            corr_rows.append({"arm": arm, "ctrl": ctrl, "mode": smode, "outcome": "Hypothyroidism", **res})
            print(f"  {arm:14s} [{smode:12s}] Hypothyroidism  | ({a:3d}/{N1:6,d}; {res['rate1_10k']:5.1f}/10k) vs ({c:3d}/{N0:6,d}; {res['rate0_10k']:5.1f}/10k) | "
                  f"ROR={res['ror']:5.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:5.2f}] p={res['fisher_p']:.2e}", flush=True)

pd.DataFrame(corr_rows).to_csv("results/v4_audit/v4_faers_corrected_role_denominators.csv", index=False)

# Apremilast ALL + HCP sensitivity check (no unverified GI mechanism assumptions)
print("\n[APREMILAST PSORIASIS ALL & HCP SENSITIVITY]", flush=True)
PSO = 'patient.drug.drugindication.exact:"PSORIASIS"'
APR_Q = f'{PSO} AND patient.drug.openfda.generic_name:"APREMILAST" AND NOT patient.drug.openfda.generic_name:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB")'
CMP_Q = f'{PSO} AND patient.drug.openfda.generic_name:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB") AND NOT patient.drug.openfda.generic_name:"APREMILAST"'
apr_rows = []
for sl, sq in [("ALL", ""), ("HCP", ' AND primarysource.qualification:("1" OR "2" OR "3")')]:
    N1, N0 = fcnt(APR_Q + sq), fcnt(CMP_Q + sq)
    for ol, pt in [("Hypothyroidism", "HYPOTHYROIDISM"), ("Hyperthyroidism", "HYPERTHYROIDISM"),
                   ("Hypertension", "HYPERTENSION"), ("Diabetes", "DIABETES MELLITUS"), ("Osteoarthritis", "OSTEOARTHRITIS")]:
        a = fcnt(f'{APR_Q}{sq} AND patient.reaction.reactionmeddrapt.exact:"{pt}"')
        c = fcnt(f'{CMP_Q}{sq} AND patient.reaction.reactionmeddrapt.exact:"{pt}"')
        res = ror_stats(a, N1, c, N0)
        apr_rows.append({"stratum": sl, "outcome": ol, **res})
        print(f"  Apremilast [{sl}] {ol:15s} | ({a:4d}/{N1:6,d}) vs ({c:4d}/{N0:6,d}) | ROR={res['ror']:.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:.2f}] p={res['fisher_p']:.2e}", flush=True)
pd.DataFrame(apr_rows).to_csv("results/v4_audit/v4_apremilast_all_hcp.csv", index=False)

# ==============================================================================
# 3. ALL 16 CROSS-DISEASE FINNGEN R12 TESTS (2 LOCI x 8 ENDPOINTS) + GLOBAL FDR
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("3. COMPLETE 16-TEST CROSS-DISEASE MULTIPLICITY TABLE (2 LOCI x 8 ENDPOINTS)", flush=True)
print("=" * 80, flush=True)

xd_cands = sorted(glob.glob("results/**/*cross*disease*.csv", recursive=True) + glob.glob("results/**/*pleiotropy*.csv", recursive=True) + glob.glob("results/v2_audit/*.csv"))
print(f"  Checking local v2_audit CSVs: {xd_cands}", flush=True)
xd_df = None
for f in xd_cands:
    try:
        tmp = pd.read_csv(f)
        if any("GRAVES" in str(v) for v in tmp.values.ravel()) and any("HYPTENS" in str(v) or "HEARTFAIL" in str(v) for v in tmp.values.ravel()):
            xd_df = tmp.copy()
            print(f"  Matched cross-disease table: {f} (shape={xd_df.shape})", flush=True)
            print(xd_df.to_string(index=False), flush=True)
            break
    except Exception:
        pass

if xd_df is not None:
    pcol = next((c for c in xd_df.columns if c.lower() in ("p", "pval", "p_val", "p_value")), None)
    epcol = next((c for c in xd_df.columns if any(k in c.lower() for k in ("endpoint", "pheno", "trait", "disease"))), None)
    if pcol and epcol:
        sub16 = xd_df[~xd_df[epcol].astype(str).str.contains("HYTHY_AI", case=False, na=False)].copy()
        if len(sub16) == 16:
            sub16["p_bonf_8"] = np.minimum(1.0, sub16[pcol].astype(float) * 8)
            sub16["p_bonf_16"] = np.minimum(1.0, sub16[pcol].astype(float) * 16)
            sub16["fdr_bh_16"] = multipletests(sub16[pcol].astype(float), method="fdr_bh")[1]
            sub16.to_csv("results/v4_audit/v4_cross_disease_16tests.csv", index=False)
            print("\n  [16-Test Global Multiplicity Results]", flush=True)
            print(sub16.to_string(index=False), flush=True)

# ==============================================================================
# 4. GTEx CORRELATION-BOUND SENSITIVITY & scRNA-SEQ DONOR-LEVEL BH-FDR TABLES
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("4. GTEx CORRELATION-BOUND SENSITIVITY & scRNA-SEQ DONOR-LEVEL BH-FDR", flush=True)
print("=" * 80, flush=True)

df_gt = pd.read_csv("results/v3_audit/audit4_gtex_49tissue_heterogeneity.csv")
th = df_gt[df_gt["tissue"] == "Thyroid"].iloc[0]
gt_sens = []
for _, r in df_gt[df_gt["tissue"].isin(["Thyroid", "Kidney_Cortex", "Heart_Left_Ventricle", "Artery_Aorta", "Heart_Atrial_Appendage", "Whole_Blood", "Adrenal_Gland", "Pituitary"])].iterrows():
    if r["tissue"] == "Thyroid":
        gt_sens.append({"tissue": r["tissue"], "N": int(r["N"]), "nes": round(r["nes"], 4), "se": round(r["se"], 4),
                        "p_single": r["p"], "p_het_rho0": 1.0, "p_het_worst_rho_m1": 1.0, "p_het_rho_p03": 1.0})
        continue
    rec = {"tissue": r["tissue"], "N": int(r["N"]), "nes": round(r["nes"], 4), "se": round(r["se"], 4), "p_single": r["p"]}
    for lbl, rho in [("p_het_rho0", 0.0), ("p_het_worst_rho_m1", -1.0), ("p_het_rho_p03", 0.3)]:
        se_d = math.sqrt(th["se"]**2 + r["se"]**2 - 2*rho*th["se"]*r["se"])
        z = (th["nes"] - r["nes"]) / se_d
        rec[lbl] = float(2 * stats.norm.sf(abs(z)))
    gt_sens.append(rec)
df_gt_sens = pd.DataFrame(gt_sens)
df_gt_sens.to_csv("results/v4_audit/v4_gtex_correlation_bounds.csv", index=False)
print(df_gt_sens.to_string(index=False), flush=True)

df_sc = pd.read_csv("results/v3_audit/audit1_donor_level_scrna.csv")
sc_out = []
for lin, grp in df_sc.groupby("lineage"):
    g = grp.copy()
    g["fdr_sign"] = multipletests(g["exact_sign_p"].astype(float), method="fdr_bh")[1]
    if g["wilcoxon_p"].notna().all():
        g["fdr_wilcoxon"] = multipletests(g["wilcoxon_p"].astype(float), method="fdr_bh")[1]
    else:
        g["fdr_wilcoxon"] = np.nan
    sc_out.append(g)
df_sc_fdr = pd.concat(sc_out, ignore_index=True)
df_sc_fdr.to_csv("results/v4_audit/v4_donor_scrna_with_fdr.csv", index=False)
print("\n[Donor-Level scRNA-seq with Exact BH-FDR]", flush=True)
print(df_sc_fdr[["lineage", "gene", "n_donors", "n_pos", "n_neg", "median_slope", "exact_sign_p", "fdr_sign", "wilcoxon_p", "fdr_wilcoxon"]].to_string(index=False), flush=True)

# ==============================================================================
# 5. COMPOSITE FOLLICULAR INDEX IN BULK LIMMA (CHECK LOCAL R SCRIPT & MATRICES)
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("5. INSPECTING BULK LIMMA SCRIPT & EXACT GENETICS/MR SOURCE CSVs", flush=True)
print("=" * 80, flush=True)
for f in sorted(glob.glob("results/v2_audit/*.csv")):
    try:
        d = pd.read_csv(f)
        if len(d) <= 25:
            print(f"\n  [SOURCE CSV: {f}] shape={d.shape}", flush=True)
            print(d.to_string(index=False), flush=True)
    except Exception:
        pass

with open("results/v4_audit/v4_numerical_consistency_report.json", "w") as fp:
    json.dump(REPORT, fp, indent=2)
print("\n=== V4 AUDIT RECOMPUTATION COMPLETE ===", flush=True)
