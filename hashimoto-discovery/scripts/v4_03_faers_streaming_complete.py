import os
import gc
import math
import time
import json
import socket
import datetime
import requests
import pandas as pd
from scipy import stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v4_audit/arm_cache", exist_ok=True)
SESS = requests.Session()
SESS.headers.update({"User-Agent": "hashimoto-v4-audit/1.1 (academic research)"})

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
    "HF_Epler_Only":  (f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_LOOPS} {NO_TOX}',
                       ("eplerenone", "inspra")),
    "HF_Epler_Loop":  (f'{HF_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND patient.drug.openfda.generic_name:{LOOPS_GEN} AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_TOX}',
                       ("eplerenone", "inspra")),
    "HF_Spiro_Only":  (f'{HF_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA") {NO_LOOPS} {NO_TOX}',
                       ("spironolactone", "aldactone")),
    "HF_Loop_Ctrl":   (f'{HF_IND} AND patient.drug.openfda.generic_name:{LOOPS_GEN} {NO_MRAS} {NO_TOX}',
                       ("furosemide", "torsemide", "bumetanide", "lasix")),
    "HTN_Epler_Only": (f'{HTN_IND} AND patient.drug.openfda.generic_name:"EPLERENONE" AND NOT patient.drug.openfda.generic_name:("SPIRONOLACTONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("SPIRONOLACTONE" OR "ALDACTONE" OR "FINERENONE" OR "KERENDIA") {NO_THIAZ} {NO_TOX}',
                       ("eplerenone", "inspra")),
    "HTN_Spiro_Only": (f'{HTN_IND} AND patient.drug.openfda.generic_name:"SPIRONOLACTONE" AND NOT patient.drug.openfda.generic_name:("EPLERENONE" OR "FINERENONE") AND NOT patient.drug.medicinalproduct:("EPLERENONE" OR "INSPRA" OR "FINERENONE" OR "KERENDIA") {NO_THIAZ} {NO_TOX}',
                       ("spironolactone", "aldactone")),
    "HTN_Thiaz_Ctrl": (f'{HTN_IND} AND patient.drug.openfda.generic_name:{THIAZ_GEN} {NO_MRAS} {NO_TOX}',
                       ("hydrochlorothiazide", "hctz", "chlorthalidone", "indapamide", "metolazone")),
}

TOX_CHK = ("amiodarone", "cordarone", "pacerone", "lithium", "pembrolizumab", "keytruda",
           "nivolumab", "opdivo", "ipilimumab", "yervoy", "atezolizumab", "durvalumab",
           "avelumab", "interferon", "sunitinib", "sutent")

TRACKED_PTS = {
    "HYPOTHYROIDISM":  1,
    "HYPERTHYROIDISM": 2,
    "OSTEOARTHRITIS":  4,
    "CATARACT":        8,
    "BACK PAIN":       16,
}
OUTCOME_BITS = [
    ("Hypothyroidism",  1),
    ("NC_Hyperthyroid", 2),
    ("NC_Osteoarth",    4),
    ("NC_Cataract",     8),
    ("NC_BackPain",     16),
]

def faers_get(params):
    for attempt in range(6):
        try:
            r = SESS.get("https://api.fda.gov/drug/event.json", params=params, timeout=45)
            if r.status_code == 429:
                wait = 4.0 * (attempt + 1)
                print(f"    [429 rate-limit, sleeping {wait:.0f}s]", flush=True)
                time.sleep(wait)
                continue
            if r.status_code >= 500:
                time.sleep(3.0 * (attempt + 1))
                continue
            return r
        except Exception as e:
            time.sleep(3.0 * (attempt + 1))
    return None

def fcnt(q):
    r = faers_get({"search": q, "limit": 1})
    time.sleep(0.35)
    if r is not None and r.status_code == 200:
        return int(r.json()["meta"]["results"]["total"])
    return 0

def parse_batch_into(batch, target_tokens, store):
    """Stream-extract compact tuples (~150 bytes/record) and discard raw JSON immediately."""
    for r in batch:
        sid = str(r.get("safetyreportid") or "")
        if not sid or sid in store:
            continue
        pat = r.get("patient") or {}
        drugs = pat.get("drug") or []
        rxn_mask = 0
        for x in (pat.get("reaction") or []):
            pt = str(x.get("reactionmeddrapt") or "").upper()
            b = TRACKED_PTS.get(pt, 0)
            if b:
                rxn_mask |= b
        role_mask = 0
        tox_leak = False
        for d in drugs:
            dt = ((d.get("medicinalproduct") or "") + " " + " ".join((d.get("openfda") or {}).get("generic_name", []))).lower()
            if not tox_leak and any(t in dt for t in TOX_CHK):
                tox_leak = True
            if any(tok in dt for tok in target_tokens):
                dc = str(d.get("drugcharacterization") or "")
                if dc == "1":
                    role_mask |= 1
                elif dc == "2":
                    role_mask |= 2
                elif dc == "3":
                    role_mask |= 4
        sex = str(pat.get("patientsex") or "U")
        age = str(pat.get("patientonsetage") or "U")
        rdate = str(r.get("receiptdate") or "U")
        ctry = str(r.get("occurcountry") or "U")
        skey = f"{sex}|{age}|{rdate[:8]}|{ctry}"
        rkey = f"{sex}|{age}|{rdate[:6]}|{ctry}"
        hcp = str(((r.get("primarysource") or {}).get("qualification") or "")) in ("1", "2", "3")
        store[sid] = (role_mask, rxn_mask, skey, rkey, sex, hcp, tox_leak)

def stream_slice(q, label, target_tokens, store, lim=500, sleep_s=1.60):
    tot = fcnt(q)
    if tot == 0:
        return
    skip = 0
    while skip < tot and skip <= 24500:
        r = faers_get({"search": q, "limit": lim, "skip": skip})
        if r is None or r.status_code != 200:
            print(f"    [WARN {label} skip={skip}: HTTP {r.status_code if r else 'ERR'}]", flush=True)
            break
        batch = r.json().get("results", [])
        if not batch:
            break
        parse_batch_into(batch, target_tokens, store)
        skip += len(batch)
        del batch, r
        if skip % 5000 == 0 or skip >= tot:
            print(f"    [{label}] streamed {skip:,}/{tot:,} (unique_sid={len(store):,})", flush=True)
        if skip < tot:
            time.sleep(sleep_s)
    gc.collect()

def fetch_arm_recursive_slices(q, label, target_tokens, store, d0, d1):
    sq = f"{q} AND receivedate:[{d0.strftime('%Y%m%d')} TO {d1.strftime('%Y%m%d')}]"
    st = fcnt(sq)
    if st == 0:
        return
    if st <= 20000 or (d1 - d0).days <= 1:
        print(f"    [{label} {d0}..{d1}] subtotal={st:,}", flush=True)
        stream_slice(sq, f"{label}_{d0.strftime('%Y%m')}", target_tokens, store)
    else:
        mid = d0 + datetime.timedelta(days=(d1 - d0).days // 2)
        fetch_arm_recursive_slices(q, label, target_tokens, store, d0, mid)
        fetch_arm_recursive_slices(q, label, target_tokens, store, mid + datetime.timedelta(days=1), d1)

def summarize_store(store):
    vals = list(store.values())
    tox_leaks = sum(1 for v in vals if v[6])
    out = {"n_fetched_uniq_sid": len(vals), "tox_leaks_full_arm": tox_leaks}

    modes = {
        "ALL_raw":    lambda v: True,
        "HCP_raw":    lambda v: v[5],
        "Role1_raw":  lambda v: (v[0] & 1) != 0,
        "Role13_raw": lambda v: (v[0] & 5) != 0,
        "Role1_HCP":  lambda v: ((v[0] & 1) != 0) and v[5],
    }
    for mname, pred in modes.items():
        sub = [v for v in vals if pred(v)]
        ev_raw = {oname: sum(1 for v in sub if (v[1] & obit) != 0) for oname, obit in OUTCOME_BITS}
        out[mname] = {"N": len(sub), "events": ev_raw}

        # Consistent strict demographic-date dedup on BOTH denominator & numerator
        by_sk = {}
        for v in sub:
            by_sk[v[2]] = by_sk.get(v[2], 0) | v[1]
        ev_dd = {oname: sum(1 for mask in by_sk.values() if (mask & obit) != 0) for oname, obit in OUTCOME_BITS}
        dd_key = mname.replace("_raw", "_dedup") if "_raw" in mname else mname + "_dedup"
        out[dd_key] = {"N": len(by_sk), "events": ev_dd}

        # Relaxed month-level cross-manufacturer dedup on ALL and Role1
        if mname in ("ALL_raw", "Role1_raw"):
            by_rk = {}
            for v in sub:
                by_rk[v[3]] = by_rk.get(v[3], 0) | v[1]
            out[mname.replace("_raw", "_xMfr")] = {
                "N": len(by_rk),
                "events": {"Hypothyroidism": sum(1 for mask in by_rk.values() if (mask & 1) != 0)}
            }
    for sl, sc in [("Female_raw", "2"), ("Male_raw", "1")]:
        sub = [v for v in vals if v[4] == sc]
        out[sl] = {"N": len(sub), "events": {"Hypothyroidism": sum(1 for v in sub if (v[1] & 1) != 0)}}
    return out

def ror_stats(a, N1, c, N0):
    b, d = N1 - a, N0 - c
    cc = min(a, b, c, d) <= 0
    a_, b_, c_, d_ = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if cc else (a, b, c, d)
    ror = (a_ * d_) / (b_ * c_)
    se = math.sqrt(1/a_ + 1/b_ + 1/c_ + 1/d_)
    lo, hi = math.exp(math.log(ror) - 1.96*se), math.exp(math.log(ror) + 1.96*se)
    _, p = stats.fisher_exact([[a, b], [c, d]])
    return {"a": int(a), "b": int(b), "N1": int(N1), "rate1_10k": round(10000*a/max(N1,1), 2),
            "c": int(c), "d": int(d), "N0": int(N0), "rate0_10k": round(10000*c/max(N0,1), 2),
            "ror": round(ror, 2), "ci_lo": round(lo, 2), "ci_hi": round(hi, 2), "fisher_p": float(p), "cc": cc}

arm_sum = {}
for arm_name, (q, toks) in COHORT_DEFS.items():
    cache_f = f"results/v4_audit/arm_cache/{arm_name}.json"
    if os.path.exists(cache_f):
        with open(cache_f) as fp:
            arm_sum[arm_name] = json.load(fp)
        s = arm_sum[arm_name]
        print(f"  [CACHED] {arm_name:14s}: ALL={s['ALL_raw']['events']['Hypothyroidism']}/{s['ALL_raw']['N']:,} | Role1_dd={s['Role1_dedup']['events']['Hypothyroidism']}/{s['Role1_dedup']['N']:,}", flush=True)
        continue

    tot = fcnt(q)
    print(f"\n  Streaming {arm_name} (API total={tot:,})...", flush=True)
    store = {}
    if tot <= 20000:
        stream_slice(q, arm_name, toks, store)
    else:
        fetch_arm_recursive_slices(q, arm_name, toks, store, datetime.date(2004, 1, 1), datetime.date(2027, 12, 31))
        # Check for any records without receivedate
        miss_q = f"{q} AND NOT _exists_:receivedate"
        if fcnt(miss_q) > 0:
            stream_slice(miss_q, f"{arm_name}_nodate", toks, store)

    s = summarize_store(store)
    arm_sum[arm_name] = s
    with open(cache_f, "w") as fp:
        json.dump(s, fp, indent=2)
    del store
    gc.collect()
    print(f"  DONE {arm_name:14s}: ALL={s['ALL_raw']['events']['Hypothyroidism']}/{s['ALL_raw']['N']:,} | "
          f"ALL_dd={s['ALL_dedup']['events']['Hypothyroidism']}/{s['ALL_dedup']['N']:,} | "
          f"Role1={s['Role1_raw']['events']['Hypothyroidism']}/{s['Role1_raw']['N']:,} ({100*s['Role1_raw']['N']/max(s['ALL_raw']['N'],1):.1f}%) | "
          f"Role1_dd={s['Role1_dedup']['events']['Hypothyroidism']}/{s['Role1_dedup']['N']:,} | "
          f"Role13_dd={s['Role13_dedup']['events']['Hypothyroidism']}/{s['Role13_dedup']['N']:,} | tox_leaks={s['tox_leaks_full_arm']}", flush=True)

with open("results/v4_audit/v4_faers_arm_summaries.json", "w") as fp:
    json.dump(arm_sum, fp, indent=2)

COMPS = [
    ("HF_Spiro_Only",  "HF_Loop_Ctrl"),
    ("HF_Epler_Only",  "HF_Loop_Ctrl"),
    ("HF_Epler_Loop",  "HF_Loop_Ctrl"),
    ("HTN_Spiro_Only", "HTN_Thiaz_Ctrl"),
    ("HTN_Epler_Only", "HTN_Thiaz_Ctrl"),
]
print("\n=== VERIFIED MATCHED-DENOMINATOR FAERS 2x2 TABLE (ALL 7 ARMS) ===", flush=True)
rows = []
for arm, ctrl in COMPS:
    for mode in ["ALL_raw", "ALL_dedup", "ALL_xMfr", "HCP_raw", "HCP_dedup", "Role1_raw", "Role1_dedup", "Role1_xMfr", "Role13_raw", "Role13_dedup", "Role1_HCP"]:
        outs = [o[0] for o in OUTCOME_BITS] if mode in ("ALL_raw", "HCP_raw") else ["Hypothyroidism"]
        for outc in outs:
            a, N1 = arm_sum[arm][mode]["events"][outc], arm_sum[arm][mode]["N"]
            c, N0 = arm_sum[ctrl][mode]["events"][outc], arm_sum[ctrl][mode]["N"]
            res = ror_stats(a, N1, c, N0)
            rows.append({"arm": arm, "ctrl": ctrl, "mode": mode, "outcome": outc, **res})
            if outc == "Hypothyroidism":
                print(f"  {arm:14s} [{mode:12s}] | ({a:3d}/{N1:6,d}; {res['rate1_10k']:5.1f}/10k) vs ({c:3d}/{N0:6,d}; {res['rate0_10k']:5.1f}/10k) | "
                      f"ROR={res['ror']:5.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:6.2f}] p={res['fisher_p']:.2e}", flush=True)
    if arm == "HF_Spiro_Only":
        for smode in ["Female_raw", "Male_raw"]:
            a, N1 = arm_sum[arm][smode]["events"]["Hypothyroidism"], arm_sum[arm][smode]["N"]
            c, N0 = arm_sum[ctrl][smode]["events"]["Hypothyroidism"], arm_sum[ctrl][smode]["N"]
            res = ror_stats(a, N1, c, N0)
            rows.append({"arm": arm, "ctrl": ctrl, "mode": smode, "outcome": "Hypothyroidism", **res})
            print(f"  {arm:14s} [{smode:12s}] | ({a:3d}/{N1:6,d}; {res['rate1_10k']:5.1f}/10k) vs ({c:3d}/{N0:6,d}; {res['rate0_10k']:5.1f}/10k) | "
                  f"ROR={res['ror']:5.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:6.2f}] p={res['fisher_p']:.2e}", flush=True)

pd.DataFrame(rows).to_csv("results/v4_audit/v4_faers_corrected_role_denominators.csv", index=False)
print("\n=== V4_03 STREAMING FAERS COMPLETE ===", flush=True)
