import os
import glob
import time
import math
import socket
import requests
import numpy as np
import pandas as pd
from scipy import stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

SESS = requests.Session()
os.makedirs("results/v3_audit", exist_ok=True)

# ------------------------------------------------------------------------------
# 1. INSPECT EXISTING V2 BULK LIMMA & FAERS SCRIPTS/OUTPUTS FOR SYMMETRY
# ------------------------------------------------------------------------------
print("=== 1. CHECKING EXISTING BULK LIMMA & FAERS FILES IN REPO ===", flush=True)
for pat in ["scripts/*faers*", "scripts/*limma*", "scripts/*bulk*", "results/*limma*", "results/*bulk*", "results/*faers*"]:
    hits = sorted(glob.glob(pat))
    if hits:
        print(f"  {pat:22s}: {hits}", flush=True)

# Print any existing bulk limma summary tables so we can check PAX8/TG symmetry
for f in sorted(glob.glob("results/**/*limma*.csv", recursive=True) + glob.glob("results/**/*bulk*.csv", recursive=True)):
    try:
        df_b = pd.read_csv(f)
        print(f"\n  [File: {f}] shape={df_b.shape}, cols={list(df_b.columns)}", flush=True)
        print(df_b.head(20).to_string(index=False), flush=True)
    except Exception as e:
        print(f"  [Skip {f}: {e}]", flush=True)

# ------------------------------------------------------------------------------
# 2. CLEAN TOXICANT-FREE FAERS (EXCLUDING BOTH openfda.generic_name & medicinalproduct)
# ------------------------------------------------------------------------------
print("\n=== 2. CLEAN TOXICANT-FREE FAERS 2x2 TABLES & RECORD-LEVEL ROLE-1 AUDIT ===", flush=True)

# Exclude thyroid toxicants across BOTH openfda.generic_name AND medicinalproduct (brand + non-US names)
TOX_GEN = '("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB" OR "IPILIMUMAB" OR "ATEZOLIZUMAB" OR "DURVALUMAB" OR "AVELUMAB" OR "INTERFERON ALFA-2B" OR "SUNITINIB")'
TOX_MED = '("AMIODARONE" OR "CORDARONE" OR "PACERONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "KEYTRUDA" OR "NIVOLUMAB" OR "OPDIVO" OR "IPILIMUMAB" OR "YERVOY" OR "ATEZOLIZUMAB" OR "DURVALUMAB" OR "AVELUMAB" OR "INTERFERON" OR "SUNITINIB" OR "SUTENT")'
NO_TOX = f'NOT patient.drug.openfda.generic_name:{TOX_GEN} NOT patient.drug.medicinalproduct:{TOX_MED}'

LOOPS_GEN = '("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE")'
LOOPS_MED = '("FUROSEMIDE" OR "LASIX" OR "TORSEMIDE" OR "TORASEMIDE" OR "BUMETANIDE")'
NO_LOOPS = f'NOT patient.drug.openfda.generic_name:{LOOPS_GEN} NOT patient.drug.medicinalproduct:{LOOPS_MED}'

THIAZ_GEN = '("HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "INDAPAMIDE" OR "METOLAZONE")'
MRAS_GEN = '("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")'
MRAS_MED = '("SPIRONOLACTONE" OR "ALDACTONE" OR "EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA")'
NO_MRAS = f'NOT patient.drug.openfda.generic_name:{MRAS_GEN} NOT patient.drug.medicinalproduct:{MRAS_MED}'

HF_EXACT = '(patient.drug.drugindication.exact:"CARDIAC FAILURE" OR patient.drug.drugindication.exact:"CARDIAC FAILURE CONGESTIVE" OR patient.drug.drugindication.exact:"HEART FAILURE")'
HTN_EXACT = 'patient.drug.drugindication.exact:"HYPERTENSION" NOT patient.drug.drugindication.exact:"CARDIAC FAILURE" NOT patient.drug.drugindication.exact:"CARDIAC FAILURE CONGESTIVE" NOT patient.drug.drugindication.exact:"HEART FAILURE"'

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

def fetch_all(q, max_n=300):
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

ARMS = [
    ("HF_Spiro_Only",  f'{HF_EXACT} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") {NO_LOOPS} {NO_TOX}',
     "HF_Loop_Ctrl",   f'{HF_EXACT} AND patient.drug.openfda.generic_name:{LOOPS_GEN} {NO_MRAS} {NO_TOX}',
     ("spironolactone", "aldactone")),
    ("HF_Epler_Only",  f'{HF_EXACT} AND patient.drug.openfda.generic_name:"EPLERENONE" NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") {NO_LOOPS} {NO_TOX}',
     "HF_Loop_Ctrl",   f'{HF_EXACT} AND patient.drug.openfda.generic_name:{LOOPS_GEN} {NO_MRAS} {NO_TOX}',
     ("eplerenone", "inspra")),
    ("HF_Epler_Loop",  f'{HF_EXACT} AND patient.drug.openfda.generic_name:"EPLERENONE" AND patient.drug.openfda.generic_name:{LOOPS_GEN} NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") {NO_TOX}',
     "HF_Loop_Ctrl",   f'{HF_EXACT} AND patient.drug.openfda.generic_name:{LOOPS_GEN} {NO_MRAS} {NO_TOX}',
     ("eplerenone", "inspra")),
    ("HTN_Spiro_Only", f'{HTN_EXACT} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") NOT patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_TOX}',
     "HTN_Thiaz_Ctrl", f'{HTN_EXACT} AND patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_MRAS} {NO_TOX}',
     ("spironolactone", "aldactone")),
    ("HTN_Epler_Only", f'{HTN_EXACT} AND patient.drug.openfda.generic_name:"EPLERENONE" NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") NOT patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_TOX}',
     "HTN_Thiaz_Ctrl", f'{HTN_EXACT} AND patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_MRAS} {NO_TOX}',
     ("eplerenone", "inspra")),
]

OUTCOMES = [
    ("Hypothyroidism",  'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'),
    ("NC_Hyperthyroid", 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"'),
    ("NC_Osteoarth",    'patient.reaction.reactionmeddrapt.exact:"OSTEOARTHRITIS"'),
    ("NC_Cataract",     'patient.reaction.reactionmeddrapt.exact:"CATARACT"'),
    ("NC_BackPain",     'patient.reaction.reactionmeddrapt.exact:"BACK PAIN"'),
]

rows_2x2, n_cache = [], {}
for arm, qa, ctrl, qc, _ in ARMS:
    for st_lbl, st_q in [("ALL", ""), ("HCP", ' AND primarysource.qualification:("1" OR "2" OR "3")')]:
        qaf, qcf = qa + st_q, qc + st_q
        if qaf not in n_cache: n_cache[qaf] = fcnt(qaf)
        if qcf not in n_cache: n_cache[qcf] = fcnt(qcf)
        N1, N0 = n_cache[qaf], n_cache[qcf]
        for ol, oq in OUTCOMES:
            a, c = fcnt(f"{qaf} AND {oq}"), fcnt(f"{qcf} AND {oq}")
            ror, lo, hi, p = ror_stats(a, N1, c, N0)
            rows_2x2.append({"arm": arm, "ctrl": ctrl, "stratum": st_lbl, "outcome": ol, "a": a, "b": N1-a, "N1": N1, "c": c, "d": N0-c, "N0": N0, "ror": ror, "ci_lo": lo, "ci_hi": hi, "p": f"{p:.2e}"})
            print(f"  {arm:14s} [{st_lbl}] {ol:15s} | ({a:3d}/{N1:6,d}) vs ({c:3d}/{N0:6,d}) | ROR={ror:4.2f} [{lo:4.2f}-{hi:4.2f}] p={p:.2e}", flush=True)

pd.DataFrame(rows_2x2).to_csv("results/v3_audit/clean_faers_2x2.csv", index=False)

# Record-level Role-1, Dedup, and zero-leak confirmation on Hypothyroidism cases
print("\n[CLEAN RECORD-LEVEL ROLE-1, DEDUP & ZERO-TOXICANT-LEAK CHECK]", flush=True)
TOX_CHK = ("amiodarone", "cordarone", "lithium", "pembrolizumab", "nivolumab", "ipilimumab", "atezolizumab", "durvalumab", "avelumab", "interferon", "sunitinib")
hypo_q = 'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'

def audit_records(lbl, q, tdrugs):
    recs = fetch_all(f"{q} AND {hypo_q}", max_n=250)
    r_cnt = {"1": 0, "2": 0, "3": 0, "O": 0}
    strict_k, relax_k, r1_k, r13_k = set(), set(), set(), set()
    leaks = 0
    for r in recs:
        pat = r.get("patient") or {}
        sk = (str(pat.get("patientsex","U")), str(pat.get("patientonsetage","U")), str(r.get("receiptdate") or "U")[:8], str(r.get("occurcountry","U")))
        rk = (sk[0], sk[1], sk[2][:6], sk[3])
        strict_k.add(sk); relax_k.add(rk)
        drugs = pat.get("drug") or []
        all_txt = " ".join([(d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", [])) for d in drugs]).lower()
        if any(t in all_txt for t in TOX_CHK):
            leaks += 1
        roles = {str(d.get("drugcharacterization","")) for d in drugs
                 if any(td in ((d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", []))).lower() for td in tdrugs)}
        if "1" in roles:
            r_cnt["1"] += 1; r1_k.add(sk); r13_k.add(sk)
        elif "3" in roles:
            r_cnt["3"] += 1; r13_k.add(sk)
        elif "2" in roles:
            r_cnt["2"] += 1
        else:
            r_cnt["O"] += 1
    print(f"  {lbl:15s} | n={len(recs):3d} | dedup_strict={len(strict_k):3d} | dedup_xMfr={len(relax_k):3d} | Roles(1/2/3)={r_cnt['1']}/{r_cnt['2']}/{r_cnt['3']} | R1_dedup={len(r1_k):3d} | R1+3_dedup={len(r13_k):3d} | tox_leaks={leaks}", flush=True)
    return {"n": len(recs), "strict": len(strict_k), "r1_dedup": len(r1_k), "r13_dedup": len(r13_k)}

rec_res = {}
for arm, qa, ctrl, qc, td in ARMS:
    rec_res[arm] = audit_records(arm, qa, td)
rec_res["HF_Loop_Ctrl"] = audit_records("HF_Loop_Ctrl", ARMS[0][3], ("furosemide", "torsemide", "bumetanide", "lasix"))
rec_res["HTN_Thiaz_Ctrl"] = audit_records("HTN_Thiaz_Ctrl", ARMS[3][3], ("hydrochlorothiazide", "chlorthalidone", "indapamide", "metolazone"))

print("\n[CLEAN DEDUP & ROLE-1 SENSITIVITY RORs (Using Arm Totals as Conservative Denominator)]", flush=True)
N_hf_loop = n_cache[ARMS[0][3]]
for i, arm in [(0, "HF_Spiro_Only"), (1, "HF_Epler_Only"), (2, "HF_Epler_Loop")]:
    N1 = n_cache[ARMS[i][1]]
    r_all = ror_stats(rec_res[arm]["strict"], N1, rec_res["HF_Loop_Ctrl"]["strict"], N_hf_loop)
    r_r1  = ror_stats(rec_res[arm]["r1_dedup"], N1, rec_res["HF_Loop_Ctrl"]["r1_dedup"], N_hf_loop)
    r_r13 = ror_stats(rec_res[arm]["r13_dedup"], N1, rec_res["HF_Loop_Ctrl"]["r13_dedup"], N_hf_loop)
    print(f"  {arm:14s} | Dedup All : ({rec_res[arm]['strict']:2d}/{N1:5,d} vs {rec_res['HF_Loop_Ctrl']['strict']:2d}/{N_hf_loop:6,d}) ROR={r_all[0]:4.2f} [{r_all[1]:.2f}-{r_all[2]:.2f}] p={r_all[3]:.2e}", flush=True)
    print(f"  {arm:14s} | Dedup R1  : ({rec_res[arm]['r1_dedup']:2d}/{N1:5,d} vs {rec_res['HF_Loop_Ctrl']['r1_dedup']:2d}/{N_hf_loop:6,d}) ROR={r_r1[0]:4.2f} [{r_r1[1]:.2f}-{r_r1[2]:.2f}] p={r_r1[3]:.2e}", flush=True)
    print(f"  {arm:14s} | Dedup R1+3: ({rec_res[arm]['r13_dedup']:2d}/{N1:5,d} vs {rec_res['HF_Loop_Ctrl']['r13_dedup']:2d}/{N_hf_loop:6,d}) ROR={r_r13[0]:4.2f} [{r_r13[1]:.2f}-{r_r13[2]:.2f}] p={r_r13[3]:.2e}", flush=True)

# Apremilast exact 2x2 counts (for Figure 3 / Section 3.3 reproducibility)
print("\n[APREMILAST PSORIASIS EXACT 2x2 COUNTS]", flush=True)
PSO = 'patient.drug.drugindication.exact:"PSORIASIS"'
APR_Q = f'{PSO} AND patient.drug.openfda.generic_name:"APREMILAST" NOT patient.drug.openfda.generic_name:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB")'
CMP_Q = f'{PSO} AND patient.drug.openfda.generic_name:("METHOTREXATE" OR "ADALIMUMAB" OR "USTEKINUMAB") NOT patient.drug.openfda.generic_name:"APREMILAST"'
N_apr, N_cmp = fcnt(APR_Q), fcnt(CMP_Q)
for ol, pt in [("Hypothyroidism", "HYPOTHYROIDISM"), ("Hyperthyroidism", "HYPERTHYROIDISM"),
               ("Hypertension", "HYPERTENSION"), ("Diabetes", "DIABETES MELLITUS"), ("Osteoarthritis", "OSTEOARTHRITIS")]:
    a = fcnt(f'{APR_Q} AND patient.reaction.reactionmeddrapt.exact:"{pt}"')
    c = fcnt(f'{CMP_Q} AND patient.reaction.reactionmeddrapt.exact:"{pt}"')
    ror, lo, hi, p = ror_stats(a, N_apr, c, N_cmp)
    print(f"  Apremilast {ol:15s} | ({a:4d}/{N_apr:6,d}) vs ({c:4d}/{N_cmp:6,d}) | ROR={ror:.2f} [{lo:.2f}-{hi:.2f}] p={p:.2e}", flush=True)

# ------------------------------------------------------------------------------
# 3. ANNOTATE FINNISH LD PROXIES OF S1PR4 rs61731111 (rs79926321, rs143941560)
# ------------------------------------------------------------------------------
print("\n=== 3. ENSEMBL VEP ANNOTATION OF S1PR4 FINNISH LD PROXIES ===", flush=True)
for rs in ["rs61731111", "rs79926321", "rs143941560"]:
    r = SESS.get(f"https://rest.ensembl.org/vep/human/id/{rs}", headers={"Accept": "application/json"}, timeout=25)
    if r.status_code == 200 and r.json():
        j = r.json()[0]
        genes = sorted({tc.get("gene_symbol", "") for tc in j.get("transcript_consequences", []) if tc.get("gene_symbol")})
        print(f"  {rs:12s} | chr{j.get('seq_region_name')}:{j.get('start')} | cons={j.get('most_severe_consequence')} | genes={genes[:5]}", flush=True)
