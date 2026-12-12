import os
import math
import time
import json
import socket
import subprocess
import requests
import numpy as np
import pandas as pd
from scipy import stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v4_audit", exist_ok=True)
SESS = requests.Session()
SESS.headers.update({"User-Agent": "hashimoto-v4-audit/1.0 (academic research)"})

# ==============================================================================
# 1. FIX S1PR4 (rs61731111) NON-FINNGEN INDEPENDENT GWAS LOOKUP
# ==============================================================================
print("=" * 80, flush=True)
print("1. S1PR4 (rs61731111) EXACT VARIANT ID & NON-FINNGEN REPLICATION LOOKUP", flush=True)
print("=" * 80, flush=True)

fm_path = "results/v2_audit/finemapping_S1PR4_rs61731111.csv"
if os.path.exists(fm_path):
    df_fm = pd.read_csv(fm_path)
    print(f"Local {fm_path} shape={df_fm.shape}, cols={list(df_fm.columns)}", flush=True)
    print(df_fm.head(15).to_string(index=False), flush=True)

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
# Resolve exact variantId for rs61731111 via Open Targets search
Q_SEARCH = """
query S($q: String!) {
  search(queryString: $q, entityNames: ["variant"], page: {index: 0, size: 5}) {
    hits { id name entity }
  }
}
"""
r_s = SESS.post(OT_URL, json={"query": Q_SEARCH, "variables": {"q": "rs61731111"}}, timeout=30).json()
hits = (((r_s.get("data") or {}).get("search") or {}).get("hits") or [])
print(f"Open Targets search hits for rs61731111: {hits}", flush=True)
s1pr4_vid = hits[0]["id"] if hits else "19_3179769_C_T"

Q_VAR = """
query V($vid: String!) {
  variant(variantId: $vid) {
    id rsIds chromosome position referenceAllele alternateAllele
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
resp = SESS.post(OT_URL, json={"query": Q_VAR, "variables": {"vid": s1pr4_vid}}, timeout=45).json()
vobj = (resp.get("data") or {}).get("variant") or {}
rows = ((vobj.get("credibleSets") or {}).get("rows") or [])
print(f"Resolved S1PR4 variant={vobj.get('id')} (chr{vobj.get('chromosome')}:{vobj.get('position')} {vobj.get('referenceAllele')}/{vobj.get('alternateAllele')}) -> {len(rows)} GWAS credible sets", flush=True)

s1_rows = []
for row in rows:
    st = row.get("study") or {}
    trait = str(st.get("traitFromSource") or "")
    cohorts = st.get("cohorts") or []
    coh_str = ",".join(cohorts) if isinstance(cohorts, list) else str(cohorts)
    ov_fg = ("finngen" in coh_str.lower()) or ("finngen" in str(row.get("studyId", "")).lower())
    p_val = float(row["pValueMantissa"]) * (10.0 ** int(row["pValueExponent"])) if row.get("pValueMantissa") is not None else np.nan
    lrows = ((row.get("locus") or {}).get("rows") or [])
    pip = float(lrows[0]["posteriorProbability"]) if lrows else np.nan
    is_thy = any(k in trait.lower() for k in ("hypothyroid", "thyroid", "hashimoto", "graves", "tsh", "myxedema"))
    s1_rows.append({
        "target": "S1PR4_rs61731111", "variantId": s1pr4_vid, "studyId": row["studyId"],
        "author": st.get("publicationFirstAuthor"), "date": st.get("publicationDate"),
        "trait": trait[:60], "is_thyroid": is_thy, "nSamples": st.get("nSamples"),
        "nCases": st.get("nCases"), "cohorts": coh_str[:65], "overlaps_FinnGen": ov_fg,
        "beta": row.get("beta"), "p": p_val, "pip": pip
    })
    if is_thy:
        print(f"  [THYROID] {row['studyId']:24s} | ovFG={str(ov_fg):5s} | {str(st.get('publicationFirstAuthor'))[:12]:12s} | "
              f"nCases={str(st.get('nCases')):>7s} | beta={str(row.get('beta'))[:7]:>7s} | p={p_val:.1e} | PIP={pip:.3f} | {trait[:40]} | [{coh_str[:40]}]", flush=True)
pd.DataFrame(s1_rows).to_csv("results/v4_audit/v4_s1pr4_gwas_overlap.csv", index=False)

# ==============================================================================
# 2. COMPOSITE FOLLICULAR INDEX (NR3C2 - mean(PAX8, TG, TPO)) IN BULK LIMMA
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("2. BULK TRANSCRIPTOMICS COMPOSITE FOLLICULAR NORMALIZATION (GSE138198 & GSE29315)", flush=True)
print("=" * 80, flush=True)

r_code = r'''
suppressPackageStartupMessages(library(limma))
run_cohort <- function(expr_f, pheno_f, label) {
  ex <- read.csv(expr_f, row.names=1, check.names=FALSE)
  ph <- read.csv(pheno_f, stringsAsFactors=FALSE)
  # Align sample order
  samples <- intersect(colnames(ex), ph$geo_accession)
  ex <- as.matrix(ex[, samples, drop=FALSE])
  ph <- ph[match(samples, ph$geo_accession), ]
  # Add composite follicular contrasts
  foll3 <- colMeans(ex[c("PAX8", "TG", "TPO"), , drop=FALSE], na.rm=TRUE)
  foll4 <- colMeans(ex[c("PAX8", "TG", "TPO", "PDE8B"), , drop=FALSE], na.rm=TRUE)
  extra <- rbind(
    NR3C2_minus_PAX8 = ex["NR3C2", ] - ex["PAX8", ],
    NR3C2_minus_TG   = ex["NR3C2", ] - ex["TG", ],
    NR3C2_minus_TPO  = ex["NR3C2", ] - ex["TPO", ],
    NR3C2_minus_Foll3 = ex["NR3C2", ] - foll3,
    NR3C2_minus_Foll4 = ex["NR3C2", ] - foll4
  )
  # Fit limma on raw genes + empirical Bayes; fit contrast rows directly with limma
  grp <- factor(ph$group, levels=c("Ctrl", "HT"))
  des <- model.matrix(~ grp)
  fit_c <- eBayes(lmFit(extra, des))
  tt <- topTable(fit_c, coef="grpHT", number=Inf, sort.by="none")
  tt$contrast <- rownames(tt)
  tt$cohort <- label
  tt$fold_change <- round(2^tt$logFC, 3)
  # Also ordinary two-sample Welch t-test for exact sensitivity check
  tt$welch_p <- sapply(rownames(extra), function(rn) {
    t.test(extra[rn, grp=="HT"], extra[rn, grp=="Ctrl"])$p.value
  })
  return(tt[, c("cohort", "contrast", "logFC", "fold_change", "AveExpr", "t", "P.Value", "welch_p")])
}
out1 <- run_cohort("results/v2_audit/GSE138198_gene_expr.csv", "results/v2_audit/GSE138198_pheno.csv", "GSE138198")
out2 <- run_cohort("results/v2_audit/GSE29315_gene_expr.csv",  "results/v2_audit/GSE29315_pheno.csv",  "GSE29315")
res <- rbind(out1, out2)
write.csv(res, "results/v4_audit/v4_bulk_composite_follicular.csv", row.names=FALSE)
print(res, row.names=FALSE)
'''
with open("scripts/v4_02b_composite_limma.R", "w") as fp:
    fp.write(r_code)
subprocess.run(["Rscript", "scripts/v4_02b_composite_limma.R"], check=True)

# ==============================================================================
# 3. PROBE OPENFDA LIMIT & DOWNLOAD EXACT DRUG-OBJECT-LEVEL ROLE-1 DENOMINATORS
# ==============================================================================
print("\n" + "=" * 80, flush=True)
print("3. EXACT DRUG-OBJECT-LEVEL FAERS ROLE-1 & DEDUP DENOMINATORS (HTTP 403 FIX)", flush=True)
print("=" * 80, flush=True)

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

# Probe max allowed page size on HF_Epler_Only
test_q = COHORT_DEFS["HF_Epler_Only"][0]
best_lim = 100
for cand in [1000, 500, 250, 100]:
    r_p = SESS.get("https://api.fda.gov/drug/event.json", params={"search": test_q, "limit": cand}, timeout=30)
    print(f"  OpenFDA probe limit={cand:4d} -> HTTP {r_p.status_code} | snippet={r_p.text[:140].replace(chr(10),' ')}", flush=True)
    time.sleep(0.5)
    if r_p.status_code == 200:
        best_lim = cand
        break
print(f"  Using page_limit={best_lim}", flush=True)

def faers_get(url, params=None):
    for attempt in range(5):
        try:
            r = SESS.get(url, params=params, timeout=45)
            if r.status_code == 429:
                time.sleep(3.0 * (attempt + 1))
                continue
            return r
        except Exception:
            time.sleep(2.0 * (attempt + 1))
    return None

def fcnt(q):
    r = faers_get("https://api.fda.gov/drug/event.json", {"search": q, "limit": 1})
    time.sleep(0.30)
    if r is not None and r.status_code == 200:
        return int(r.json()["meta"]["results"]["total"])
    return 0

def fetch_slice_skip(q, label, lim, sleep_s=1.55):
    """Fetch ALL records for a query with total <= 25,000 using skip pagination (avoids search_after 403)."""
    tot = fcnt(q)
    recs = []
    skip = 0
    while skip < tot and skip <= 25000:
        r = faers_get("https://api.fda.gov/drug/event.json", {"search": q, "limit": lim, "skip": skip})
        if r is None or r.status_code != 200:
            print(f"    [WARN {label} skip={skip}: HTTP {r.status_code if r else 'ERR'}]", flush=True)
            break
        batch = r.json().get("results", [])
        if not batch:
            break
        recs.extend(batch)
        skip += len(batch)
        if skip % (lim * 10) == 0 or skip >= tot:
            print(f"    [{label}] {len(recs):,}/{tot:,}", flush=True)
        if skip < tot:
            time.sleep(sleep_s)
    return recs

def fetch_arm_exact(q, label, lim):
    """Exact full download; splits by receivedate slices if total > 25,000."""
    tot = fcnt(q)
    print(f"\n  Fetching {label} (API total={tot:,})...", flush=True)
    if tot <= 24000:
        return fetch_slice_skip(q, label, lim)
    # Partition by receivedate into slices < 20,000 each
    slices = [
        ("20040101", "20161231"),
        ("20170101", "20191231"),
        ("20200101", "20221231"),
        ("20230101", "20261231"),
    ]
    all_recs = []
    for d0, d1 in slices:
        sq = f"{q} AND receivedate:[{d0} TO {d1}]"
        st = fcnt(sq)
        print(f"    [{label} {d0}-{d1}] subtotal={st:,}", flush=True)
        if st > 24000:
            # Split midpoint year
            mid = str((int(d0[:4]) + int(d1[:4])) // 2)
            for sd0, sd1 in [(d0, f"{mid}1231"), (f"{int(mid)+1}0101", d1)]:
                all_recs.extend(fetch_slice_skip(f"{q} AND receivedate:[{sd0} TO {sd1}]", f"{label}_{sd0[:4]}", lim))
        elif st > 0:
            all_recs.extend(fetch_slice_skip(sq, f"{label}_{d0[:4]}", lim))
    return all_recs

def ror_stats(a, N1, c, N0):
    b, d = N1 - a, N0 - c
    if min(a, b, c, d) <= 0:
        a_, b_, c_, d_ = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        cc = True
    else:
        a_, b_, c_, d_ = a, b, c, d
        cc = False
    ror = (a_ * d_) / (b_ * c_)
    se = math.sqrt(1/a_ + 1/b_ + 1/c_ + 1/d_)
    lo, hi = math.exp(math.log(ror) - 1.96*se), math.exp(math.log(ror) + 1.96*se)
    _, p = stats.fisher_exact([[a, b], [c, d]])
    return {"a": int(a), "b": int(b), "N1": int(N1), "rate1_10k": round(10000*a/max(N1,1), 2),
            "c": int(c), "d": int(d), "N0": int(N0), "rate0_10k": round(10000*c/max(N0,1), 2),
            "ror": round(ror, 2), "ci_lo": round(lo, 2), "ci_hi": round(hi, 2), "fisher_p": float(p), "cc": cc}

def summarize_arm(arm_name, recs, target_tokens):
    # Deduplicate by safetyreportid first in case date-slice boundaries overlapped
    uniq = {}
    for r in recs:
        sid = str(r.get("safetyreportid") or id(r))
        uniq[sid] = r
    recs = list(uniq.values())

    parsed = []
    for r in recs:
        pat = r.get("patient") or {}
        drugs = pat.get("drug") or []
        rxns = {str(x.get("reactionmeddrapt") or "").upper() for x in (pat.get("reaction") or [])}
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
        is_hcp = str(((r.get("primarysource") or {}).get("qualification") or "")) in ("1", "2", "3")
        parsed.append({"roles": roles, "rxns": rxns, "skey": skey, "rkey": rkey, "sex": sex, "hcp": is_hcp})

    out = {"n_fetched_uniq_sid": len(parsed)}
    modes = {
        "ALL_raw":    lambda p: True,
        "HCP_raw":    lambda p: p["hcp"],
        "Role1_raw":  lambda p: "1" in p["roles"],
        "Role13_raw": lambda p: ("1" in p["roles"]) or ("3" in p["roles"]),
        "Role1_HCP":  lambda p: ("1" in p["roles"]) and p["hcp"],
    }
    for mname, pred in modes.items():
        sub = [p for p in parsed if pred(p)]
        ev_raw = {
            "Hypothyroidism":  sum("HYPOTHYROIDISM" in p["rxns"] for p in sub),
            "NC_Hyperthyroid": sum("HYPERTHYROIDISM" in p["rxns"] for p in sub),
            "NC_Osteoarth":    sum("OSTEOARTHRITIS" in p["rxns"] for p in sub),
            "NC_Cataract":     sum("CATARACT" in p["rxns"] for p in sub),
            "NC_BackPain":     sum("BACK PAIN" in p["rxns"] for p in sub),
        }
        out[mname] = {"N": len(sub), "events": ev_raw}
        # Consistent strict demographic-date dedup applied to BOTH denominator AND numerator
        by_sk = {}
        for p in sub:
            by_sk.setdefault(p["skey"], set()).update(p["rxns"])
        ev_dd = {
            "Hypothyroidism":  sum("HYPOTHYROIDISM" in rx for rx in by_sk.values()),
            "NC_Hyperthyroid": sum("HYPERTHYROIDISM" in rx for rx in by_sk.values()),
            "NC_Osteoarth":    sum("OSTEOARTHRITIS" in rx for rx in by_sk.values()),
            "NC_Cataract":     sum("CATARACT" in rx for rx in by_sk.values()),
            "NC_BackPain":     sum("BACK PAIN" in rx for rx in by_sk.values()),
        }
        out[mname.replace("_raw", "_dedup") if "_raw" in mname else mname + "_dedup"] = {"N": len(by_sk), "events": ev_dd}
        # Relaxed cross-manufacturer dedup (month-level) on ALL and Role1
        if mname in ("ALL_raw", "Role1_raw"):
            by_rk = {}
            for p in sub:
                by_rk.setdefault(p["rkey"], set()).update(p["rxns"])
            out[mname.replace("_raw", "_xMfr")] = {
                "N": len(by_rk),
                "events": {"Hypothyroidism": sum("HYPOTHYROIDISM" in rx for rx in by_rk.values())}
            }
    for sl, sc in [("Female_raw", "2"), ("Male_raw", "1")]:
        sub = [p for p in parsed if p["sex"] == sc]
        out[sl] = {"N": len(sub), "events": {"Hypothyroidism": sum("HYPOTHYROIDISM" in p["rxns"] for p in sub)}}
    return out

# Download all 4 HF arms + HTN_Epler_Only + HTN_Spiro_Only + HTN_Thiaz_Ctrl
# (Note: if best_lim == 100, HTN_Thiaz_Ctrl needs ~480 reqs; warn if >300 reqs and still execute cleanly if under daily quota)
arm_sum = {}
for arm_name, (q, toks) in COHORT_DEFS.items():
    recs = fetch_arm_exact(q, arm_name, best_lim)
    arm_sum[arm_name] = summarize_arm(arm_name, recs, toks)
    s = arm_sum[arm_name]
    print(f"    SUMMARY {arm_name:14s}: ALL={s['ALL_raw']['events']['Hypothyroidism']}/{s['ALL_raw']['N']:,} | "
          f"ALL_dd={s['ALL_dedup']['events']['Hypothyroidism']}/{s['ALL_dedup']['N']:,} | "
          f"Role1={s['Role1_raw']['events']['Hypothyroidism']}/{s['Role1_raw']['N']:,} ({100*s['Role1_raw']['N']/max(s['ALL_raw']['N'],1):.1f}% of arm) | "
          f"Role1_dd={s['Role1_dedup']['events']['Hypothyroidism']}/{s['Role1_dedup']['N']:,} | "
          f"Role13_dd={s['Role13_dedup']['events']['Hypothyroidism']}/{s['Role13_dedup']['N']:,}", flush=True)

with open("results/v4_audit/v4_faers_arm_summaries.json", "w") as fp:
    json.dump(arm_sum, fp, indent=2)

COMPS = [
    ("HF_Spiro_Only",  "HF_Loop_Ctrl"),
    ("HF_Epler_Only",  "HF_Loop_Ctrl"),
    ("HF_Epler_Loop",  "HF_Loop_Ctrl"),
    ("HTN_Spiro_Only", "HTN_Thiaz_Ctrl"),
    ("HTN_Epler_Only", "HTN_Thiaz_Ctrl"),
]
print("\n=== CORRECTED MATCHED-DENOMINATOR FAERS 2x2 RESULTS ===", flush=True)
rows = []
for arm, ctrl in COMPS:
    for mode in ["ALL_raw", "ALL_dedup", "ALL_xMfr", "HCP_raw", "Role1_raw", "Role1_dedup", "Role1_xMfr", "Role13_raw", "Role13_dedup", "Role1_HCP"]:
        outs = ["Hypothyroidism", "NC_Hyperthyroid", "NC_Osteoarth", "NC_Cataract", "NC_BackPain"] if mode in ("ALL_raw", "HCP_raw") else ["Hypothyroidism"]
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
print("\n=== V4_02 FIX COMPLETE ===", flush=True)
