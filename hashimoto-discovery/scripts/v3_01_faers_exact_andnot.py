import os
import time
import math
import socket
import requests
import pandas as pd
from scipy import stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

SESS = requests.Session()
os.makedirs("results/v3_audit", exist_ok=True)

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

def fcnt(q):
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

def fetch_all(q, max_n=250):
    out, skip = [], 0
    while skip < max_n:
        r = SESS.get("https://api.fda.gov/drug/event.json", params={"search": q, "limit": 100, "skip": skip}, timeout=35)
        time.sleep(0.22)
        if r.status_code != 200:
            break
        b = r.json().get("results", [])
        if not b:
            break
        out.extend(b)
        if len(b) < 100:
            break
        skip += 100
    return out

def ror_stats(a, N1, c, N0):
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

HF_LOOP = f'{HF_IND} AND patient.drug.openfda.generic_name:{LOOPS_GEN} {NO_MRAS} {NO_TOX}'
HTN_THIAZ = f'{HTN_IND} AND patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_MRAS} {NO_TOX}'

ARMS = [
    ("HF_Spiro_Only",  f'{HF_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA") {NO_LOOPS} {NO_TOX}',
     "HF_Loop_Ctrl",   HF_LOOP, ("spironolactone", "aldactone")),
    ("HF_Epler_Only",  f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_LOOPS} {NO_TOX}',
     "HF_Loop_Ctrl",   HF_LOOP, ("eplerenone", "inspra")),
    ("HF_Epler_Loop",  f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND patient.drug.openfda.generic_name:{LOOPS_GEN} AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_TOX}',
     "HF_Loop_Ctrl",   HF_LOOP, ("eplerenone", "inspra")),
    ("HTN_Spiro_Only", f'{HTN_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA") {NO_THIAZ} {NO_TOX}',
     "HTN_Thiaz_Ctrl", HTN_THIAZ, ("spironolactone", "aldactone")),
    ("HTN_Epler_Only", f'{HTN_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_THIAZ} {NO_TOX}',
     "HTN_Thiaz_Ctrl", HTN_THIAZ, ("eplerenone", "inspra")),
]

OUTCOMES = [
    ("Hypothyroidism",  'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'),
    ("NC_Hyperthyroid", 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"'),
    ("NC_Osteoarth",    'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"'),
    ("NC_Cataract",     'patient.reaction.reactionmeddrapt.exact:"CATARACT"'),
    ("NC_BackPain",     'patient.reaction.reactionmeddrapt.exact:"BACK PAIN"'),
]

print("=== 1. EXACT AND-NOT TOXICANT-FREE 2x2 FAERS TABLES (ALL & HCP) ===", flush=True)
rows, n_cache = [], {}
for arm, qa, ctrl, qc, _ in ARMS:
    strata = [("ALL", ""), ("HCP", ' AND primarysource.qualification:("1" OR "2" OR "3")')]
    if arm == "HF_Spiro_Only":
        strata += [("Female", ' AND patient.patientsex:"2"'), ("Male", ' AND patient.patientsex:"1"')]
    for sl, sq in strata:
        qaf, qcf = qa + sq, qc + sq
        if qaf not in n_cache: n_cache[qaf] = fcnt(qaf)
        if qcf not in n_cache: n_cache[qcf] = fcnt(qcf)
        N1, N0 = n_cache[qaf], n_cache[qcf]
        outs = OUTCOMES if sl in ("ALL", "HCP") else OUTCOMES[:1]
        for ol, oq in outs:
            a, c = fcnt(f"{qaf} AND {oq}"), fcnt(f"{qcf} AND {oq}")
            ror, lo, hi, p = ror_stats(a, N1, c, N0)
            rows.append({"arm": arm, "ctrl": ctrl, "stratum": sl, "outcome": ol,
                         "a": a, "b": N1-a, "N1": N1, "rate1": round(10000*a/max(N1,1), 1),
                         "c": c, "d": N0-c, "N0": N0, "rate0": round(10000*c/max(N0,1), 1),
                         "ror": ror, "ci_lo": lo, "ci_hi": hi, "p": f"{p:.2e}"})
            print(f"  {arm:14s} [{sl:6s}] {ol:15s} | ({a:3d}/{N1:6,d}; {10000*a/max(N1,1):5.1f}/10k) vs ({c:3d}/{N0:6,d}; {10000*c/max(N0,1):5.1f}/10k) | ROR={ror:4.2f} [{lo:4.2f}-{hi:4.2f}] p={p:.2e}", flush=True)

pd.DataFrame(rows).to_csv("results/v3_audit/v3_faers_exact_2x2.csv", index=False)

print("\n=== 2. RECORD-LEVEL ROLE-1, DEDUPLICATION & ZERO-LEAK VERIFICATION ===", flush=True)
TOX_CHK = ("amiodarone", "cordarone", "pacerone", "lithium", "pembrolizumab", "keytruda", "nivolumab", "opdivo", "ipilimumab", "yervoy", "atezolizumab", "durvalumab", "avelumab", "interferon", "sunitinib", "sutent")
hypo_q = 'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'

def inspect(lbl, q, tdrugs):
    recs = fetch_all(f"{q} AND {hypo_q}", max_n=250)
    rc = {"1": 0, "2": 0, "3": 0}
    sks, rks, r1k, r13k = set(), set(), set(), set()
    leaks = 0
    for r in recs:
        pat = r.get("patient") or {}
        sk = (str(pat.get("patientsex","U")), str(pat.get("patientonsetage","U")), str(r.get("receiptdate") or "U")[:8], str(r.get("occurcountry","U")))
        rk = (sk[0], sk[1], sk[2][:6], sk[3])
        sks.add(sk); rks.add(rk)
        drugs = pat.get("drug") or []
        all_txt = " ".join([(d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", [])) for d in drugs]).lower()
        if any(t in all_txt for t in TOX_CHK):
            leaks += 1
        roles = {str(d.get("drugcharacterization","")) for d in drugs
                 if any(td in ((d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", []))).lower() for td in tdrugs)}
        if "1" in roles:
            rc["1"] += 1; r1k.add(sk); r13k.add(sk)
        elif "3" in roles:
            rc["3"] += 1; r13k.add(sk)
        elif "2" in roles:
            rc["2"] += 1
    print(f"  {lbl:15s} | fetched={len(recs):3d} | dedup_strict={len(sks):3d} | dedup_xMfr={len(rks):3d} | Roles(1/2/3)={rc['1']}/{rc['2']}/{rc['3']} | R1_dedup={len(r1k):3d} | R1+3_dedup={len(r13k):3d} | tox_leaks={leaks}", flush=True)
    return {"n": len(recs), "strict": len(sks), "xmfr": len(rks), "r1": rc["1"], "r2": rc["2"], "r3": rc["3"], "r1_dedup": len(r1k), "r13_dedup": len(r13k), "leaks": leaks}

rec_map = {}
for arm, qa, ctrl, qc, td in ARMS:
    rec_map[arm] = inspect(arm, qa, td)
rec_map["HF_Loop_Ctrl"] = inspect("HF_Loop_Ctrl", HF_LOOP, ("furosemide", "torsemide", "bumetanide", "lasix"))
rec_map["HTN_Thiaz_Ctrl"] = inspect("HTN_Thiaz_Ctrl", HTN_THIAZ, ("hydrochlorothiazide", "chlorthalidone", "indapamide", "metolazone"))

print("\n=== 3. DEDUPLICATED & SUSPECT ROLE-1 SENSITIVITY RORs (EXACT V2 COHORTS) ===", flush=True)
sens_rows = []
for arm, qa, ctrl, qc, _ in ARMS:
    N1, N0 = n_cache[qa], n_cache[qc]
    for mode, k1, k0 in [("Dedup_AllRoles", "strict", "strict"), ("Dedup_xMfr", "xmfr", "xmfr"),
                         ("Dedup_Role1", "r1_dedup", "r1_dedup"), ("Dedup_Role1+3", "r13_dedup", "r13_dedup")]:
        a, c = rec_map[arm][k1], rec_map[ctrl][k0]
        ror, lo, hi, p = ror_stats(a, N1, c, N0)
        sens_rows.append({"arm": arm, "ctrl": ctrl, "mode": mode, "a": a, "N1": N1, "c": c, "N0": N0, "ror": ror, "ci_lo": lo, "ci_hi": hi, "p": f"{p:.2e}"})
        print(f"  {arm:14s} | {mode:14s} | ({a:3d}/{N1:6,d} vs {c:3d}/{N0:6,d}) | ROR={ror:5.2f} [{lo:4.2f}-{hi:6.2f}] p={p:.2e}", flush=True)
pd.DataFrame(sens_rows).to_csv("results/v3_audit/v3_faers_role1_dedup.csv", index=False)

print("\n=== 4. APREMILAST PSORIASIS EXACT AND-NOT 2x2 COUNTS ===", flush=True)
PSO = 'patient.drug.drugindication.exact:"PSORIASIS"'
APR = f'{PSO} AND patient.drug.openfda.generic_name:"APREMILAST" AND NOT patient.drug.openfda.generic_name:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB")'
CMP = f'{PSO} AND patient.drug.openfda.generic_name:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB") AND NOT patient.drug.openfda.generic_name:"APREMILAST"'
N_apr, N_cmp = fcnt(APR), fcnt(CMP)
apr_rows = []
for ol, pt in [("Hypothyroidism", "HYPOTHYROIDISM"), ("Hyperthyroidism", "HYPERTHYROIDISM"),
               ("Hypertension", "HYPERTENSION"), ("Diabetes", "DIABETES MELLITUS"), ("Osteoarthritis", "OSTEOARTHRITIS")]:
    a, c = fcnt(f'{APR} AND patient.reaction.reactionmeddrapt.exact:"{pt}"'), fcnt(f'{CMP} AND patient.reaction.reactionmeddrapt.exact:"{pt}"')
    ror, lo, hi, p = ror_stats(a, N_apr, c, N_cmp)
    apr_rows.append({"outcome": ol, "a": a, "b": N_apr-a, "N1": N_apr, "c": c, "d": N_cmp-c, "N0": N_cmp, "ror": ror, "ci_lo": lo, "ci_hi": hi, "p": f"{p:.2e}"})
    print(f"  Apremilast {ol:15s} | ({a:4d}/{N_apr:6,d}) vs ({c:4d}/{N_cmp:6,d}) | ROR={ror:.2f} [{lo:.2f}-{hi:.2f}] p={p:.2e}", flush=True)
pd.DataFrame(apr_rows).to_csv("results/v3_audit/v3_apremilast_2x2.csv", index=False)
