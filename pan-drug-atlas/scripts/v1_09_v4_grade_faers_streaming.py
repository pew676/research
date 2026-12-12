#!/usr/bin/env python3
"""
Phase 4A (v1_09): V4-Grade Drug-Object-Level OpenFDA FAERS Streaming & Forensic Deduplication
Streams ALL individual JSON records (using receivedate year-partitioning to avoid the 25k skip cap)
for our two surviving live-FAERS flagship investigations:
  1. Heart Failure (MME & ACE vs. ARB):
       - HF_Sacubitril (MMEi, excluding ACEi)
       - HF_ACEi_Only  (excluding Sacubitril & ARB) + BBB-penetrating vs. non-BBB-penetrating split
       - HF_ARB_Only   (neutral AGTR1 comparator, excluding Sacubitril & ACEi)
  2. Acromegaly (GHR vs. SSA):
       - Acro_Pegv_Only
       - Acro_Pegv_Plus_SSA
       - Acro_SSA_Only

Computes matched-denominator Role-1, Role-1+3, HCP-only, strict dedup, xMfr dedup,
age/sex distributions, temporal notoriety split, and 4 negative controls per arm.
"""

import json
import math
import os
import time
from collections import Counter
from pathlib import Path
import requests
from scipy.stats import fisher_exact

ROOT = Path("/workspaces/research/pan-drug-atlas")
DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "results" / "v1_audit"
CACHE_DIR = DATA_DIR / "faers_stream_cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OPENFDA_URL = "https://api.fda.gov/drug/event.json"
PAGE_LIMIT = 999
OPENFDA_API_KEY = os.environ.get("OPENFDA_API_KEY", "").strip()

# Exact MedDRA Preferred Terms (uppercased for matching)
PT_DEM_STRICT = {"DEMENTIA ALZHEIMER'S TYPE", "DEMENTIA"}
PT_COG_BROAD = {
    "DEMENTIA ALZHEIMER'S TYPE", "DEMENTIA", "MEMORY IMPAIRMENT",
    "COGNITIVE DISORDER", "ALZHEIMER'S DISEASE",
}
PT_AFIB = {"ATRIAL FIBRILLATION", "ATRIAL FLUTTER"}
PT_NEG = {
    "NC_Osteoarthritis": {"OSTEOARTHRITIS"},
    "NC_Cataract": {"CATARACT"},
    "NC_BackPain": {"BACK PAIN"},
    "NC_Hypothyroidism": {"HYPOTHYROIDISM"},
}

# Drug token matchers (checked against both openfda.generic_name and medicinalproduct)
TOKENS = {
    "SACU": ["SACUBITRIL", "ENTRESTO"],
    "ACEI_CNS": ["RAMIPRIL", "ALTACE", "PERINDOPRIL", "COVERSYL", "CAPTOPRIL", "CAPOTEN", "FOSINOPRIL", "MONOPRIL", "TRANDOLAPRIL", "MAVIK"],
    "ACEI_NONCNS": ["LISINOPRIL", "ZESTRIL", "PRINIVIL", "ENALAPRIL", "VASOTEC", "BENAZEPRIL", "LOTENSIN", "QUINAPRIL", "ACCUPRIL"],
    "ARB": ["LOSARTAN", "COZAAR", "VALSARTAN", "DIOVAN", "CANDESARTAN", "ATACAND", "IRBESARTAN", "AVAPRO", "OLMESARTAN", "BENICAR", "TELMISARTAN", "MICARDIS"],
    "PEGV": ["PEGVISOMANT", "SOMAVERT"],
    "SSA": ["OCTREOTIDE", "SANDOSTATIN", "LANREOTIDE", "SOMATULINE", "PASIREOTIDE", "SIGNIFOR"],
}
TOKENS["ACEI_ALL"] = TOKENS["ACEI_CNS"] + TOKENS["ACEI_NONCNS"]


def dual_drug(generics: list[str], brands: list[str]) -> str:
    parts = [f'patient.drug.openfda.generic_name:"{g}"' for g in generics]
    parts += [f'patient.drug.medicinalproduct:"{b}"' for b in brands]
    return "(" + " OR ".join(parts) + ")"


def openfda_get(params: dict, retries: int = 4) -> dict | None:
    req_params = dict(params)
    if OPENFDA_API_KEY:
        req_params["api_key"] = OPENFDA_API_KEY
    for attempt in range(retries):
        try:
            r = requests.get(OPENFDA_URL, params=req_params, timeout=35)
            if r.status_code == 404:
                return None
            if r.status_code in (429, 500, 502, 503):
                time.sleep(1.5 * (attempt + 1))
                continue
            r.raise_for_status()
            return r.json()
        except requests.RequestException:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    return None


def parse_age_years(patient: dict) -> float | None:
    raw_age = patient.get("patientonsetage")
    unit = str(patient.get("patientonsetageunit", ""))
    if raw_age is None:
        return None
    try:
        val = float(raw_age)
    except ValueError:
        return None
    if unit == "800":
        val *= 10.0
    elif unit == "801" or unit == "":
        pass
    elif unit == "802":
        val /= 12.0
    elif unit == "803":
        val /= 52.0
    elif unit == "804":
        val /= 365.25
    elif unit == "805":
        val /= 8760.0
    else:
        return None
    return val if 0.0 <= val <= 115.0 else None


def drug_matches_tokens(drug_obj: dict, token_list: list[str]) -> bool:
    fields = []
    mp = drug_obj.get("medicinalproduct")
    if mp:
        fields.append(str(mp).upper())
    openfda = drug_obj.get("openfda") or {}
    for g in openfda.get("generic_name") or []:
        fields.append(str(g).upper())
    for b in openfda.get("brand_name") or []:
        fields.append(str(b).upper())
    joined = " | ".join(fields)
    return any(tok in joined for tok in token_list)


def extract_slim_record(rec: dict, target_tokens: list[str], extra_token_groups: dict[str, list[str]]) -> dict:
    patient = rec.get("patient") or {}
    drugs = patient.get("drug") or []
    reactions = {
        str(rx.get("reactionmeddrapt", "")).upper().strip()
        for rx in (patient.get("reaction") or [])
        if rx.get("reactionmeddrapt")
    }

    target_roles = set()
    group_hits = {k: False for k in extra_token_groups}
    group_roles = {k: set() for k in extra_token_groups}

    for d in drugs:
        role = str(d.get("drugcharacterization", "")).strip()
        if drug_matches_tokens(d, target_tokens):
            if role:
                target_roles.add(role)
        for gk, gtoks in extra_token_groups.items():
            if drug_matches_tokens(d, gtoks):
                group_hits[gk] = True
                if role:
                    group_roles[gk].add(role)

    qual = str((rec.get("primarysource") or {}).get("qualification", "")).strip()
    age_yr = parse_age_years(patient)
    rdate = str(rec.get("receivedate", "")).strip()

    return {
        "id": str(rec.get("safetyreportid", "")),
        "rdate": rdate,
        "year": int(rdate[:4]) if len(rdate) >= 4 and rdate[:4].isdigit() else 0,
        "country": str(rec.get("occurcountry") or (rec.get("primarysource") or {}).get("reportercountry") or "").upper(),
        "sex": str(patient.get("patientsex", "")).strip(),
        "age_yr": round(age_yr, 1) if age_yr is not None else None,
        "is_hcp": qual in {"1", "2", "3"},
        "role1": "1" in target_roles,
        "role13": bool(target_roles & {"1", "3"}),
        "groups": group_hits,
        "group_role1": {k: ("1" in v) for k, v in group_roles.items()},
        "dem_strict": bool(reactions & PT_DEM_STRICT),
        "cog_broad": bool(reactions & PT_COG_BROAD),
        "afib": bool(reactions & PT_AFIB),
        "nc_oa": bool(reactions & PT_NEG["NC_Osteoarthritis"]),
        "nc_cat": bool(reactions & PT_NEG["NC_Cataract"]),
        "nc_bp": bool(reactions & PT_NEG["NC_BackPain"]),
        "nc_hypo": bool(reactions & PT_NEG["NC_Hypothyroidism"]),
    }


def stream_arm(arm_name: str, base_query: str, target_tokens: list[str], extra_groups: dict[str, list[str]]) -> list[dict]:
    cache_file = CACHE_DIR / f"{arm_name}.jsonl"
    if cache_file.exists() and cache_file.stat().st_size > 0:
        rows = [json.loads(line) for line in cache_file.read_text().splitlines() if line.strip()]
        print(f"  [{arm_name}] Loaded {len(rows):,} cached unique records.")
        return rows

    print(f"  [{arm_name}] Streaming via receivedate year-slices...")
    seen_ids = set()
    records = []

    # Fast path: skip year-slicing when total fits under openFDA's 25k skip ceiling
    slices = []
    top_meta = openfda_get({"search": base_query, "limit": 1})
    time.sleep(0.10)
    top_tot = int((top_meta or {}).get("meta", {}).get("results", {}).get("total", 0))
    if top_tot == 0:
        print(f"  [{arm_name}] Total=0, skipping.")
        return []
    if top_tot <= 22000:
        slices.append(("ALL", base_query, top_tot))
    else:
      for yr in range(2004, 2027):
          q_yr = f"({base_query}) AND receivedate:[{yr}0101 TO {yr}1231]"
          meta = openfda_get({"search": q_yr, "limit": 1})
          time.sleep(0.08)
          if not meta:
              continue
          tot = int(meta.get("meta", {}).get("results", {}).get("total", 0))
          if tot == 0:
              continue
          if tot <= 22000:
              slices.append((f"{yr}", q_yr, tot))
          else:
              for q_lbl, s_d, e_d in [
                  (f"{yr}Q1", f"{yr}0101", f"{yr}0331"),
                  (f"{yr}Q2", f"{yr}0401", f"{yr}0630"),
                  (f"{yr}Q3", f"{yr}0701", f"{yr}0930"),
                  (f"{yr}Q4", f"{yr}1001", f"{yr}1231"),
              ]:
                  q_q = f"({base_query}) AND receivedate:[{s_d} TO {e_d}]"
                  m2 = openfda_get({"search": q_q, "limit": 1})
                  time.sleep(0.08)
                  if m2:
                      t2 = int(m2.get("meta", {}).get("results", {}).get("total", 0))
                      if t2 > 0:
                          slices.append((q_lbl, q_q, t2))

    expected_sum = sum(s[2] for s in slices)
    print(f"  [{arm_name}] Active slices={len(slices)} | expected total={expected_sum:,}")

    for lbl, q_slice, tot in slices:
        skip = 0
        while skip < min(tot, 25000):
            data = openfda_get({"search": q_slice, "limit": PAGE_LIMIT, "skip": skip})
            time.sleep(0.26)
            if not data or not data.get("results"):
                break
            batch = data["results"]
            for rec in batch:
                rid = str(rec.get("safetyreportid", ""))
                if rid and rid not in seen_ids:
                    seen_ids.add(rid)
                    records.append(extract_slim_record(rec, target_tokens, extra_groups))
            skip += len(batch)
            if len(batch) < PAGE_LIMIT:
                break

    with open(cache_file, "w") as f:
        for r in records:
            f.write(json.dumps(r) + "\n")
    print(f"  [{arm_name}] Streamed & cached {len(records):,} unique safetyreportid records.")
    return records


def deduplicate(rows: list[dict], mode: str) -> list[dict]:
    """
    strict: (sex, age_yr, rdate, country) — keeps records missing key fields if safetyreportid is unique
    xmfr:   (sex, age_yr, rdate[:6], country) — cross-manufacturer relaxed month dedup
    """
    seen = set()
    out = []
    for r in rows:
        if r["sex"] and r["age_yr"] is not None and r["rdate"]:
            date_key = r["rdate"] if mode == "strict" else r["rdate"][:6]
            key = (r["sex"], r["age_yr"], date_key, r["country"])
            if key in seen:
                continue
            seen.add(key)
        out.append(r)
    return out


def compute_ror(test_rows: list[dict], ctrl_rows: list[dict], field: str) -> dict:
    n1 = len(test_rows)
    n0 = len(ctrl_rows)
    a = sum(1 for r in test_rows if r[field])
    c = sum(1 for r in ctrl_rows if r[field])
    b = n1 - a
    d = n0 - c
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided") if (n1 > 0 and n0 > 0) else (1.0, 1.0)
    corr = 0.5 if min(a, b, c, d) == 0 else 0.0
    aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    return {
        "a": a, "b": b, "n1": n1, "rate1_10k": round(10000.0 * a / n1, 1) if n1 else 0.0,
        "c": c, "d": d, "n0": n0, "rate0_10k": round(10000.0 * c / n0, 1) if n0 else 0.0,
        "ror": round(ror, 2), "ci_lo": round(lo, 2), "ci_hi": round(hi, 2), "p": pval,
    }


def demographics(rows: list[dict]) -> dict:
    ages = sorted([r["age_yr"] for r in rows if r["age_yr"] is not None])
    med_age = ages[len(ages) // 2] if ages else None
    n_f = sum(1 for r in rows if r["sex"] == "2")
    n_m = sum(1 for r in rows if r["sex"] == "1")
    pct_f = round(100.0 * n_f / (n_f + n_m), 1) if (n_f + n_m) else None
    pct_hcp = round(100.0 * sum(1 for r in rows if r["is_hcp"]) / len(rows), 1) if rows else 0.0
    pct_r1 = round(100.0 * sum(1 for r in rows if r["role1"]) / len(rows), 1) if rows else 0.0
    return {
        "n": len(rows), "median_age": med_age, "n_age": len(ages),
        "pct_female": pct_f, "pct_hcp": pct_hcp, "pct_role1": pct_r1,
    }


def filter_stratum(rows: list[dict], stratum: str) -> list[dict]:
    if stratum == "ALL_raw":
        return rows
    if stratum == "ALL_dedup":
        return deduplicate(rows, "strict")
    if stratum == "HCP_dedup":
        return deduplicate([r for r in rows if r["is_hcp"]], "strict")
    if stratum == "Role1_raw":
        return [r for r in rows if r["role1"]]
    if stratum == "Role1_dedup":
        return deduplicate([r for r in rows if r["role1"]], "strict")
    if stratum == "Role1_xMfr":
        return deduplicate([r for r in rows if r["role1"]], "xmfr")
    if stratum == "Role1_HCP_dedup":
        return deduplicate([r for r in rows if r["role1"] and r["is_hcp"]], "strict")
    if stratum == "Role13_dedup":
        return deduplicate([r for r in rows if r["role13"]], "strict")
    if stratum == "Age65plus_HCP_dedup":
        return deduplicate([r for r in rows if r["is_hcp"] and r["age_yr"] is not None and r["age_yr"] >= 65], "strict")
    raise ValueError(stratum)


def run_comparison_suite(title: str, test_rows: list[dict], ctrl_rows: list[dict], outcomes: list[tuple[str, str]], strata: list[str]) -> list[dict]:
    print(f"\n==================== {title} ====================")
    print(f"  Demographics Test: {demographics(test_rows)}")
    print(f"  Demographics Ctrl: {demographics(ctrl_rows)}")
    results = []
    for st_name in strata:
        t_sub = filter_stratum(test_rows, st_name)
        c_sub = filter_stratum(ctrl_rows, st_name)
        for out_lbl, field in outcomes:
            # Only print negative controls on ALL_dedup, HCP_dedup, and Role1_dedup to keep output readable
            if out_lbl.startswith("NC_") and st_name not in ("ALL_dedup", "HCP_dedup", "Role1_dedup"):
                continue
            res = compute_ror(t_sub, c_sub, field)
            res.update({"comparison": title, "stratum": st_name, "outcome": out_lbl})
            results.append(res)
            sig = "***" if res["p"] < 0.001 else ("**" if res["p"] < 0.01 else ("*" if res["p"] < 0.05 else ""))
            print(
                f"  {st_name:19s} | {out_lbl:18s} | Test={res['a']:4d}/{res['n1']:5d} ({res['rate1_10k']:5.1f}) | "
                f"Ctrl={res['c']:4d}/{res['n0']:5d} ({res['rate0_10k']:5.1f}) | ROR={res['ror']:5.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:.2f}] | p={res['p']:.2e} {sig}"
            )
    return results


def main():
    t0 = time.time()

    SACU = dual_drug(["SACUBITRIL"], ["ENTRESTO", "SACUBITRIL"])
    ARB = dual_drug(["LOSARTAN", "VALSARTAN", "CANDESARTAN", "IRBESARTAN", "OLMESARTAN", "TELMISARTAN"], ["COZAAR", "DIOVAN", "ATACAND", "AVAPRO"])
    ACEI = dual_drug(["LISINOPRIL", "RAMIPRIL", "ENALAPRIL", "PERINDOPRIL", "CAPTOPRIL", "BENAZEPRIL", "FOSINOPRIL", "QUINAPRIL", "TRANDOLAPRIL"], ["ZESTRIL", "PRINIVIL", "ALTACE", "VASOTEC", "COVERSYL"])
    PEGV = dual_drug(["PEGVISOMANT"], ["SOMAVERT", "PEGVISOMANT"])
    SSA = dual_drug(["OCTREOTIDE", "LANREOTIDE", "PASIREOTIDE"], ["SANDOSTATIN", "SOMATULINE", "SIGNIFOR", "OCTREOTIDE", "LANREOTIDE"])

    IND_HF = '(patient.drug.drugindication:"CARDIAC FAILURE" OR patient.drug.drugindication:"HEART FAILURE" OR patient.drug.drugindication:"CARDIAC FAILURE CONGESTIVE")'
    IND_ACRO = 'patient.drug.drugindication:"ACROMEGALY"'

    print("=== 1. Streaming All 6 Flagship Arms at Drug-Object Level ===")
    hf_sacu = stream_arm(
        "HF_Sacubitril", f"({SACU} AND NOT {ACEI}) AND ({IND_HF})",
        TOKENS["SACU"], {},
    )
    hf_acei = stream_arm(
        "HF_ACEi_Only", f"({ACEI} AND NOT {SACU} AND NOT {ARB}) AND ({IND_HF})",
        TOKENS["ACEI_ALL"], {"acei_cns": TOKENS["ACEI_CNS"], "acei_noncns": TOKENS["ACEI_NONCNS"]},
    )
    hf_arb = stream_arm(
        "HF_ARB_Only", f"({ARB} AND NOT {SACU} AND NOT {ACEI}) AND ({IND_HF})",
        TOKENS["ARB"], {},
    )
    acro_pegv_only = stream_arm(
        "Acro_Pegv_Only", f"({PEGV} AND NOT {SSA}) AND ({IND_ACRO})",
        TOKENS["PEGV"], {},
    )
    acro_pegv_ssa = stream_arm(
        "Acro_Pegv_Plus_SSA", f"({PEGV} AND {SSA}) AND ({IND_ACRO})",
        TOKENS["PEGV"], {"ssa": TOKENS["SSA"]},
    )
    acro_ssa_only = stream_arm(
        "Acro_SSA_Only", f"({SSA} AND NOT {PEGV}) AND ({IND_ACRO})",
        TOKENS["SSA"], {},
    )

    all_results = []
    hf_outcomes = [
        ("Strict_Dementia_AD", "dem_strict"),
        ("Broad_Cognitive", "cog_broad"),
        ("NC_Osteoarthritis", "nc_oa"),
        ("NC_Cataract", "nc_cat"),
        ("NC_BackPain", "nc_bp"),
        ("NC_Hypothyroidism", "nc_hypo"),
    ]
    hf_strata = [
        "ALL_raw", "ALL_dedup", "HCP_dedup", "Age65plus_HCP_dedup",
        "Role1_raw", "Role1_dedup", "Role1_xMfr", "Role1_HCP_dedup", "Role13_dedup",
    ]

    all_results += run_comparison_suite("HF_Sacubitril_vs_ARB", hf_sacu, hf_arb, hf_outcomes, hf_strata)
    all_results += run_comparison_suite("HF_ACEi_vs_ARB", hf_acei, hf_arb, hf_outcomes, hf_strata)

    # Mechanistic BBB-penetration sub-analysis inside HF ACEi
    acei_cns_only = [r for r in hf_acei if r["groups"].get("acei_cns") and not r["groups"].get("acei_noncns")]
    acei_noncns_only = [r for r in hf_acei if r["groups"].get("acei_noncns") and not r["groups"].get("acei_cns")]
    bbb_strata = ["ALL_dedup", "HCP_dedup", "Age65plus_HCP_dedup", "Role1_dedup", "Role1_HCP_dedup"]
    all_results += run_comparison_suite("HF_ACEi_CNS_Penetrating_vs_ARB", acei_cns_only, hf_arb, hf_outcomes[:2], bbb_strata)
    all_results += run_comparison_suite("HF_ACEi_NonCNS_vs_ARB", acei_noncns_only, hf_arb, hf_outcomes[:2], bbb_strata)
    all_results += run_comparison_suite("HF_ACEi_CNS_vs_NonCNS_Direct", acei_cns_only, acei_noncns_only, hf_outcomes[:2], bbb_strata)

    # Temporal notoriety check for Sacubitril (2015-2019 vs 2020-2026)
    print("\n=== 2. Temporal Notoriety Audit: HF Sacubitril vs. ARB (2015-2019 vs. 2020-2026, HCP Dedup) ===")
    for period, ylo, yhi in [("Pre_2020 (2015-2019)", 2015, 2019), ("Post_2020 (2020-2026)", 2020, 2026)]:
        t_p = deduplicate([r for r in hf_sacu if r["is_hcp"] and ylo <= r["year"] <= yhi], "strict")
        c_p = deduplicate([r for r in hf_arb if r["is_hcp"] and ylo <= r["year"] <= yhi], "strict")
        for lbl, fld in [("Strict_Dementia_AD", "dem_strict"), ("Broad_Cognitive", "cog_broad")]:
            res = compute_ror(t_p, c_p, fld)
            print(
                f"  {period:22s} | {lbl:18s} | Sacu={res['a']:3d}/{res['n1']:5d} ({res['rate1_10k']:5.1f}) | "
                f"ARB={res['c']:3d}/{res['n0']:4d} ({res['rate0_10k']:5.1f}) | ROR={res['ror']:5.2f} [{res['ci_lo']:.2f}-{res['ci_hi']:.2f}] | p={res['p']:.2e}"
            )

    # Acromegaly Pegvisomant audit
    acro_outcomes = [
        ("AFib_Flutter", "afib"),
        ("NC_Osteoarthritis", "nc_oa"),
        ("NC_Cataract", "nc_cat"),
        ("NC_BackPain", "nc_bp"),
    ]
    acro_strata = ["ALL_raw", "ALL_dedup", "HCP_dedup", "Role1_dedup", "Role1_xMfr", "Role1_HCP_dedup"]
    all_results += run_comparison_suite("Acro_PegvOnly_vs_SSAOnly", acro_pegv_only, acro_ssa_only, acro_outcomes, acro_strata)
    all_results += run_comparison_suite("Acro_PegvPlusSSA_vs_SSAOnly", acro_pegv_ssa, acro_ssa_only, acro_outcomes, acro_strata)

    # Check clustering of the 48 Acro Pegv+SSA AFib reports (by country & year to detect ACROSTUDY duplicates!)
    afib_combo = [r for r in acro_pegv_ssa if r["afib"]]
    afib_combo_strict = deduplicate(afib_combo, "strict")
    afib_combo_xmfr = deduplicate(afib_combo, "xmfr")
    print("\n=== 3. Forensic Cluster Check: Acromegaly Pegv+SSA AFib Reports ===")
    print(f"  Raw AFib reports: {len(afib_combo)} | Strict dedup: {len(afib_combo_strict)} | xMfr dedup: {len(afib_combo_xmfr)}")
    print(f"  Top years: {Counter(r['year'] for r in afib_combo).most_common(6)}")
    print(f"  Top countries: {Counter(r['country'] for r in afib_combo).most_common(6)}")
    print(f"  Pegvisomant Role-1 among AFib combo cases: {sum(1 for r in afib_combo if r['role1'])}/{len(afib_combo)} | SSA Role-1: {sum(1 for r in afib_combo if r['group_role1'].get('ssa'))}/{len(afib_combo)}")

    out_path = AUDIT_DIR / "v1_09_v4_grade_faers_streaming.json"
    out_path.write_text(json.dumps({
        "results": all_results,
        "demographics": {
            "HF_Sacubitril": demographics(hf_sacu),
            "HF_ACEi_Only": demographics(hf_acei),
            "HF_ARB_Only": demographics(hf_arb),
            "Acro_Pegv_Only": demographics(acro_pegv_only),
            "Acro_Pegv_Plus_SSA": demographics(acro_pegv_ssa),
            "Acro_SSA_Only": demographics(acro_ssa_only),
        },
        "elapsed_sec": round(time.time() - t0, 1),
    }, indent=2))
    print(f"\nSaved V4-grade FAERS audit to {out_path} ({round(time.time() - t0, 1)}s)")


if __name__ == "__main__":
    main()
