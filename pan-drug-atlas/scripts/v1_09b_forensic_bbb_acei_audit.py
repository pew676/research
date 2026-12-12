#!/usr/bin/env python3
"""
Phase 4A-audit (v1_09b): Forensic Stress-Test of the HF CNS-Penetrating vs. Non-CNS ACEi Dementia Signal
Reads cached JSONLs from data/faers_stream_cache/ (instant) and fetches full case JSONs
ONLY for the ~62 strict dementia cases across HF ACEi + HF ARB to inspect:
  1. All 4 negative controls on CNS-ACEi vs. ARB and CNS-ACEi vs. Non-CNS ACEi
  2. Country/Region stratification (US-only vs. Europe/Rest-of-World) & year/country clustering
  3. Per-drug breakdown (ramipril, perindopril, captopril, fosinopril vs. lisinopril, enalapril, benazepril)
  4. Concomitant anti-dementia meds (donepezil/memantine/rivastigmine) & literature/study batch flags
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
CACHE_DIR = ROOT / "data" / "faers_stream_cache"
AUDIT_DIR = ROOT / "results" / "v1_audit"
OPENFDA_URL = "https://api.fda.gov/drug/event.json"
OPENFDA_API_KEY = os.environ.get("OPENFDA_API_KEY", "").strip()

INDIVIDUAL_ACEIS = {
    "RAMIPRIL": ("CNS", ["RAMIPRIL", "ALTACE"]),
    "PERINDOPRIL": ("CNS", ["PERINDOPRIL", "COVERSYL"]),
    "CAPTOPRIL": ("CNS", ["CAPTOPRIL", "CAPOTEN"]),
    "FOSINOPRIL": ("CNS", ["FOSINOPRIL", "MONOPRIL"]),
    "TRANDOLAPRIL": ("CNS", ["TRANDOLAPRIL", "MAVIK"]),
    "LISINOPRIL": ("NONCNS", ["LISINOPRIL", "ZESTRIL", "PRINIVIL"]),
    "ENALAPRIL": ("NONCNS", ["ENALAPRIL", "VASOTEC"]),
    "BENAZEPRIL": ("NONCNS", ["BENAZEPRIL", "LOTENSIN"]),
    "QUINAPRIL": ("NONCNS", ["QUINAPRIL", "ACCUPRIL"]),
}

DEMENTIA_MEDS = ["DONEPEZIL", "ARICEPT", "MEMANTINE", "NAMENDA", "RIVASTIGMINE", "EXELON", "GALANTAMINE"]


def load_jsonl(name: str) -> list[dict]:
    p = CACHE_DIR / f"{name}.jsonl"
    return [json.loads(line) for line in p.read_text().splitlines() if line.strip()]


def dedup_strict(rows: list[dict]) -> list[dict]:
    seen = set()
    out = []
    for r in rows:
        if r["sex"] and r["age_yr"] is not None and r["rdate"]:
            k = (r["sex"], r["age_yr"], r["rdate"], r["country"])
            if k in seen:
                continue
            seen.add(k)
        out.append(r)
    return out


def compute_ror(test_rows: list[dict], ctrl_rows: list[dict], field: str) -> dict:
    n1, n0 = len(test_rows), len(ctrl_rows)
    a = sum(1 for r in test_rows if r[field])
    c = sum(1 for r in ctrl_rows if r[field])
    b, d = n1 - a, n0 - c
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided") if (n1 and n0) else (1.0, 1.0)
    corr = 0.5 if min(a, b, c, d) == 0 else 0.0
    aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return {
        "a": a, "n1": n1, "r1": round(10000.0 * a / n1, 1) if n1 else 0.0,
        "c": c, "n0": n0, "r0": round(10000.0 * c / n0, 1) if n0 else 0.0,
        "ror": round(ror, 2),
        "lo": round(math.exp(math.log(ror) - 1.96 * se), 2),
        "hi": round(math.exp(math.log(ror) + 1.96 * se), 2),
        "p": pval,
    }


def fetch_cases_by_ids(report_ids: list[str]) -> list[dict]:
    if not report_ids:
        return []
    out = []
    # Fetch in chunks of 25 IDs using OR query
    for i in range(0, len(report_ids), 25):
        chunk = report_ids[i : i + 25]
        q = " OR ".join(f'safetyreportid:"{rid}"' for rid in chunk)
        params = {"search": q, "limit": 100}
        if OPENFDA_API_KEY:
            params["api_key"] = OPENFDA_API_KEY
        r = requests.get(OPENFDA_URL, params=params, timeout=30)
        if r.status_code == 200:
            out.extend(r.json().get("results", []))
        time.sleep(0.25)
    return out


def main():
    hf_acei = load_jsonl("HF_ACEi_Only")
    hf_arb = load_jsonl("HF_ARB_Only")

    cns = [r for r in hf_acei if r["groups"].get("acei_cns") and not r["groups"].get("acei_noncns")]
    noncns = [r for r in hf_acei if r["groups"].get("acei_noncns") and not r["groups"].get("acei_cns")]

    print("=== 1. Country Distribution of Full Arms vs. Strict Dementia Cases ===")
    for lbl, rows in [("CNS_ACEi", cns), ("NonCNS_ACEi", noncns), ("HF_ARB", hf_arb)]:
        dem = [r for r in rows if r["dem_strict"]]
        print(f"  [{lbl:12s}] All N={len(rows):5d} | Top countries: {Counter(r['country'] for r in rows).most_common(6)}")
        print(f"  [{lbl:12s}] Dem n={len(dem):5d} | Top countries: {Counter(r['country'] for r in dem).most_common(6)}")
        print(f"  [{lbl:12s}] Dem years:     {Counter(r['year'] for r in dem).most_common(6)}")

    print("\n=== 2. Negative-Control Audit on CNS-ACEi vs. Non-CNS ACEi & vs. ARB ===")
    outcomes = [
        ("Strict_Dementia", "dem_strict"),
        ("Broad_Cognitive", "cog_broad"),
        ("NC_Osteoarthritis", "nc_oa"),
        ("NC_Cataract", "nc_cat"),
        ("NC_BackPain", "nc_bp"),
        ("NC_Hypothyroidism", "nc_hypo"),
    ]
    for title, t_all, c_all in [
        ("CNS_ACEi vs. NonCNS_ACEi", cns, noncns),
        ("CNS_ACEi vs. HF_ARB", cns, hf_arb),
    ]:
        print(f"\n  --- {title} ---")
        for st_lbl, fn in [
            ("HCP_dedup", lambda xs: dedup_strict([r for r in xs if r["is_hcp"]])),
            ("Role1_dedup", lambda xs: dedup_strict([r for r in xs if r["role1"]])),
        ]:
            ts, cs = fn(t_all), fn(c_all)
            for olbl, fld in outcomes:
                res = compute_ror(ts, cs, fld)
                sig = "***" if res["p"] < 0.001 else ("**" if res["p"] < 0.01 else ("*" if res["p"] < 0.05 else ""))
                print(
                    f"    {st_lbl:12s} | {olbl:17s} | Test={res['a']:3d}/{res['n1']:4d} ({res['r1']:5.1f}) | "
                    f"Ctrl={res['c']:3d}/{res['n0']:4d} ({res['r0']:5.1f}) | ROR={res['ror']:5.2f} [{res['lo']:.2f}-{res['hi']:.2f}] | p={res['p']:.2e} {sig}"
                )

    print("\n=== 3. Within-Region Stratification (US-Only vs. Europe/CA/UK/Rest-of-World, HCP Dedup) ===")
    eu_ca_uk = {"FR", "DE", "GB", "IT", "ES", "CA", "NL", "BE", "SE", "CH", "PL", "AT", "DK", "FI", "NO", "IE", "PT"}
    for reg_lbl, pred in [
        ("US_ONLY", lambda r: r["country"] == "US"),
        ("NON_US_ALL", lambda r: r["country"] != "US" and r["country"] != ""),
        ("EU_UK_CA", lambda r: r["country"] in eu_ca_uk),
        ("NON_FR_NON_US", lambda r: r["country"] not in ("US", "FR", "")),
        ("EXCLUDE_TOP1_COUNTRY_FR", lambda r: r["country"] != "FR"),
    ]:
        t_cns = dedup_strict([r for r in cns if r["is_hcp"] and pred(r)])
        t_nc = dedup_strict([r for r in noncns if r["is_hcp"] and pred(r)])
        t_arb = dedup_strict([r for r in hf_arb if r["is_hcp"] and pred(r)])
        r_vs_nc = compute_ror(t_cns, t_nc, "dem_strict")
        r_vs_arb = compute_ror(t_cns, t_arb, "dem_strict")
        print(f"  [{reg_lbl:23s}] CNS vs NonCNS: {r_vs_nc['a']:2d}/{r_vs_nc['n1']:4d} ({r_vs_nc['r1']:5.1f}) vs {r_vs_nc['c']:2d}/{r_vs_nc['n0']:4d} ({r_vs_nc['r0']:5.1f}) | ROR={r_vs_nc['ror']:5.2f} [{r_vs_nc['lo']:.2f}-{r_vs_nc['hi']:.2f}] p={r_vs_nc['p']:.2e}")
        print(f"  [{reg_lbl:23s}] CNS vs ARB   : {r_vs_arb['a']:2d}/{r_vs_arb['n1']:4d} ({r_vs_arb['r1']:5.1f}) vs {r_vs_arb['c']:2d}/{r_vs_arb['n0']:4d} ({r_vs_arb['r0']:5.1f}) | ROR={r_vs_arb['ror']:5.2f} [{r_vs_arb['lo']:.2f}-{r_vs_arb['hi']:.2f}] p={r_vs_arb['p']:.2e}")

    print("\n=== 4. Case-Level Forensic Inspection of ALL Strict Dementia Cases (CNS-ACEi + NonCNS-ACEi + ARB) ===")
    cns_dem_ids = [r["id"] for r in dedup_strict(cns) if r["dem_strict"]]
    nc_dem_ids = [r["id"] for r in dedup_strict(noncns) if r["dem_strict"]]
    arb_dem_ids = [r["id"] for r in dedup_strict(hf_arb) if r["dem_strict"]]
    print(f"  Fetching full openFDA records for {len(cns_dem_ids)} CNS-ACEi + {len(nc_dem_ids)} NonCNS-ACEi + {len(arb_dem_ids)} ARB strict dementia cases...")

    cns_full = fetch_cases_by_ids(cns_dem_ids)
    nc_full = fetch_cases_by_ids(nc_dem_ids)
    arb_full = fetch_cases_by_ids(arb_dem_ids)

    def summarize_cases(label: str, recs: list[dict]):
        drug_counts = Counter()
        sender_counts = Counter()
        lit_count = 0
        dem_med_count = 0
        pt_counts = Counter()
        date_counts = Counter()
        for rec in recs:
            sender = (rec.get("sender") or {}).get("senderorganization", "UNKNOWN")
            sender_counts[sender] += 1
            if (rec.get("primarysource") or {}).get("literaturereference"):
                lit_count += 1
            date_counts[str(rec.get("receivedate", ""))[:6]] += 1
            patient = rec.get("patient") or {}
            for rx in patient.get("reaction") or []:
                pt = str(rx.get("reactionmeddrapt", "")).upper()
                if "DEMENTIA" in pt or "ALZHEIMER" in pt or "COGNIT" in pt or "MEMORY" in pt:
                    pt_counts[pt] += 1
            found_acei = set()
            has_dmed = False
            for d in patient.get("drug") or []:
                txt = " ".join(
                    [str(d.get("medicinalproduct") or "")]
                    + list((d.get("openfda") or {}).get("generic_name") or [])
                ).upper()
                for aname, (_, toks) in INDIVIDUAL_ACEIS.items():
                    if any(t in txt for t in toks):
                        found_acei.add(aname)
                if any(dm in txt for dm in DEMENTIA_MEDS):
                    has_dmed = True
            for fa in found_acei:
                drug_counts[fa] += 1
            if has_dmed:
                dem_med_count += 1
        print(f"\n  [{label}] Fetched {len(recs)} full JSON cases:")
        print(f"    Individual ACEi drugs : {drug_counts.most_common()}")
        print(f"    Dementia PTs          : {pt_counts.most_common(6)}")
        print(f"    Top Senders/Orgs      : {sender_counts.most_common(6)}")
        print(f"    Top YYYYMM clusters   : {date_counts.most_common(6)}")
        print(f"    Literature refs       : {lit_count}/{len(recs)} | Co-prescribed anti-dementia meds: {dem_med_count}/{len(recs)}")

    summarize_cases("CNS_ACEi_Dementia", cns_full)
    summarize_cases("NonCNS_ACEi_Dementia", nc_full)
    summarize_cases("HF_ARB_Dementia", arb_full)

    # Also check the Role1_dedup NC_Hypothyroidism spike in HF_ACEi_Only
    hypo_r1 = [r for r in dedup_strict(hf_acei) if r["role1"] and r["nc_hypo"]]
    print("\n=== 5. Quick Check: Why did HF_ACEi Role1 NC_Hypothyroidism spike (26 cases)? ===")
    print(f"  Countries: {Counter(r['country'] for r in hypo_r1).most_common(6)}")
    print(f"  Years    : {Counter(r['year'] for r in hypo_r1).most_common(6)}")
    print(f"  CNS vs NonCNS split: CNS={sum(1 for r in hypo_r1 if r['groups'].get('acei_cns'))} | NonCNS={sum(1 for r in hypo_r1 if r['groups'].get('acei_noncns'))}")


if __name__ == "__main__":
    main()
