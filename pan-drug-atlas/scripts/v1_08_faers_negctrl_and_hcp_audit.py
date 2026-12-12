#!/usr/bin/env python3
"""
Phase 3C (v1_08): Fast Mutually Exclusive, Dual-Field, ALL vs. HCP-Only FAERS Audit
with 4 Negative Controls across our Top 5 Flagship Axes.

Tests before full drug-object-level Role-1 streaming:
  1. Acromegaly: Pegvisomant ONLY vs. SSA ONLY (Octreotide/Lanreotide/Pasireotide) -> AFib/Flutter
     (plus Pegvisomant + SSA combination arm)
  2. Heart Failure: Sacubitril/Valsartan ONLY vs. ARB ONLY & ACEi ONLY -> Strict Dementia/AD vs. Broad Cognitive
  3. Hypertension: ACEi ONLY vs. ARB ONLY -> Strict Dementia/AD
  4. Hyperlipidemia: PCSK9i ONLY vs. Statin/Ezetimibe ONLY -> Abdominal/Aortic Aneurysm
  5. NSCLC: Brain-Penetrant EGFR TKIs ONLY vs. Non-EGFR NSCLC Therapies -> Dementia/Cognitive
  6. Osteoporosis: Denosumab ONLY vs. Bisphosphonates ONLY -> Hypothyroidism (11x inversion audit)
"""

import json
import math
import time
from pathlib import Path
import requests
from scipy.stats import fisher_exact

ROOT = Path("/workspaces/research/pan-drug-atlas")
AUDIT_DIR = ROOT / "results" / "v1_audit"
OPENFDA_URL = "https://api.fda.gov/drug/event.json"

HCP_FILTER = "(primarysource.qualification:1 OR primarysource.qualification:2 OR primarysource.qualification:3)"

NEG_CONTROLS = [
    ("NC_Osteoarthritis", 'patient.reaction.reactionmeddrapt:"OSTEOARTHRITIS"'),
    ("NC_Cataract", 'patient.reaction.reactionmeddrapt:"CATARACT"'),
    ("NC_BackPain", 'patient.reaction.reactionmeddrapt:"BACK PAIN"'),
    ("NC_Hypothyroidism", 'patient.reaction.reactionmeddrapt:"HYPOTHYROIDISM"'),
]

NEG_CONTROLS_OSTEO = [
    ("NC_Osteoarthritis", 'patient.reaction.reactionmeddrapt:"OSTEOARTHRITIS"'),
    ("NC_Cataract", 'patient.reaction.reactionmeddrapt:"CATARACT"'),
    ("NC_BackPain", 'patient.reaction.reactionmeddrapt:"BACK PAIN"'),
    ("NC_Hyperthyroidism", 'patient.reaction.reactionmeddrapt:"HYPERTHYROIDISM"'),
]


def dual_drug(generics: list[str], brands: list[str]) -> str:
    parts = [f'patient.drug.openfda.generic_name:"{g}"' for g in generics]
    parts += [f'patient.drug.medicinalproduct:"{b}"' for b in brands]
    return "(" + " OR ".join(parts) + ")"


def openfda_count(search_str: str) -> int:
    for attempt in range(4):
        try:
            r = requests.get(OPENFDA_URL, params={"search": search_str, "limit": 1}, timeout=25)
            if r.status_code == 404:
                return 0
            if r.status_code in (429, 500, 502, 503):
                time.sleep(1.5 * (attempt + 1))
                continue
            r.raise_for_status()
            return int(r.json().get("meta", {}).get("results", {}).get("total", 0))
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return 0


def ror_stats(a: int, n1: int, c: int, n0: int) -> dict:
    b = max(0, n1 - a)
    d = max(0, n0 - c)
    # Two-sided Fisher exact on raw counts
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    # Haldane-Anscombe 0.5 correction if any cell is 0
    corr = 0.5 if min(a, b, c, d) == 0 else 0.0
    aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    return {
        "a": a, "b": b, "n1": n1, "rate1_10k": round(10000.0 * a / n1, 2) if n1 else 0.0,
        "c": c, "d": d, "n0": n0, "rate0_10k": round(10000.0 * c / n0, 2) if n0 else 0.0,
        "ror": round(ror, 3), "ci_lo": round(lo, 3), "ci_hi": round(hi, 3),
        "fisher_p": pval,
    }


def main():
    t0 = time.time()

    # Reusable drug clause blocks (dual-field generic + major brands)
    PEGV = dual_drug(["PEGVISOMANT"], ["SOMAVERT", "PEGVISOMANT"])
    SSA = dual_drug(["OCTREOTIDE", "LANREOTIDE", "PASIREOTIDE"], ["SANDOSTATIN", "SOMATULINE", "SIGNIFOR", "OCTREOTIDE", "LANREOTIDE"])

    SACU = dual_drug(["SACUBITRIL"], ["ENTRESTO", "SACUBITRIL"])
    ARB = dual_drug(["LOSARTAN", "VALSARTAN", "CANDESARTAN", "IRBESARTAN", "OLMESARTAN", "TELMISARTAN"], ["COZAAR", "DIOVAN", "ATACAND", "AVAPRO"])
    ACEI = dual_drug(["LISINOPRIL", "RAMIPRIL", "ENALAPRIL", "PERINDOPRIL", "CAPTOPRIL", "BENAZEPRIL"], ["ZESTRIL", "PRINIVIL", "ALTACE", "VASOTEC"])

    PCSK9 = dual_drug(["EVOLOCUMAB", "ALIROCUMAB", "INCLISIRAN"], ["REPATHA", "PRALUENT", "LEQVIO"])
    STATIN_EZ = dual_drug(["ATORVASTATIN", "ROSUVASTATIN", "SIMVASTATIN", "EZETIMIBE"], ["LIPITOR", "CRESTOR", "ZOCOR", "ZETIA"])

    EGFR_TKI = dual_drug(["OSIMERTINIB", "AFATINIB", "ERLOTINIB", "GEFITINIB", "DACOMITINIB"], ["TAGRISSO", "GILOTRIF", "TARCEVA", "IRESSA"])
    NSCLC_CTRL = dual_drug(["PEMBROLIZUMAB", "ATEZOLIZUMAB", "ALECTINIB", "CRIZOTINIB", "PEMETREXED"], ["KEYTRUDA", "TECENTRIQ", "ALECENSA", "XALKORI", "ALIMTA"])

    DENOS = dual_drug(["DENOSUMAB"], ["PROLIA", "XGEVA", "DENOSUMAB"])
    BISPH = dual_drug(["ALENDRONATE", "ZOLEDRONIC ACID", "RISEDRONATE", "IBANDRONATE"], ["FOSAMAX", "RECLAST", "ACTONEL", "BONIVA"])

    # Indications
    IND_ACRO = 'patient.drug.drugindication:"ACROMEGALY"'
    IND_HF = '(patient.drug.drugindication:"CARDIAC FAILURE" OR patient.drug.drugindication:"HEART FAILURE" OR patient.drug.drugindication:"CARDIAC FAILURE CONGESTIVE")'
    IND_HTN = 'patient.drug.drugindication:"HYPERTENSION" AND NOT ' + IND_HF
    IND_LIPID = '(patient.drug.drugindication:"HYPERCHOLESTEROLAEMIA" OR patient.drug.drugindication:"HYPERLIPIDAEMIA" OR patient.drug.drugindication:"BLOOD CHOLESTEROL INCREASED")'
    IND_NSCLC = '(patient.drug.drugindication:"NON-SMALL CELL LUNG CANCER" OR patient.drug.drugindication:"LUNG NEOPLASM MALIGNANT" OR patient.drug.drugindication:"LUNG ADENOCARCINOMA")'
    IND_OSTEO = 'patient.drug.drugindication:"OSTEOPOROSIS"'

    # Outcomes
    OUT_AFIB = '(patient.reaction.reactionmeddrapt:"ATRIAL FIBRILLATION" OR patient.reaction.reactionmeddrapt:"ATRIAL FLUTTER")'
    OUT_DEM_STRICT = '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA")'
    OUT_COG_BROAD = '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA" OR patient.reaction.reactionmeddrapt:"MEMORY IMPAIRMENT" OR patient.reaction.reactionmeddrapt:"COGNITIVE DISORDER")'
    OUT_AAA = '(patient.reaction.reactionmeddrapt:"AORTIC ANEURYSM" OR patient.reaction.reactionmeddrapt:"ABDOMINAL AORTIC ANEURYSM" OR patient.reaction.reactionmeddrapt:"AORTIC DISSECTION")'
    OUT_HYPO = '(patient.reaction.reactionmeddrapt:"HYPOTHYROIDISM" OR patient.reaction.reactionmeddrapt:"AUTOIMMUNE THYROIDITIS")'

    comparisons = [
        {
            "name": "1A_Acro_PegvOnly_vs_SSAOnly_AFib",
            "test_q": f"({PEGV} AND NOT {SSA}) AND ({IND_ACRO})",
            "ctrl_q": f"({SSA} AND NOT {PEGV}) AND ({IND_ACRO})",
            "outcomes": [("Target_AFib_Flutter", OUT_AFIB)] + NEG_CONTROLS,
        },
        {
            "name": "1B_Acro_PegvPlusSSA_vs_SSAOnly_AFib",
            "test_q": f"({PEGV} AND {SSA}) AND ({IND_ACRO})",
            "ctrl_q": f"({SSA} AND NOT {PEGV}) AND ({IND_ACRO})",
            "outcomes": [("Target_AFib_Flutter", OUT_AFIB)] + NEG_CONTROLS[:3],
        },
        {
            "name": "2A_HF_Sacubitril_vs_ARBOnly_Dementia",
            "test_q": f"({SACU} AND NOT {ACEI}) AND ({IND_HF})",
            "ctrl_q": f"({ARB} AND NOT {SACU} AND NOT {ACEI}) AND ({IND_HF})",
            "outcomes": [
                ("Target_Strict_Dementia_AD", OUT_DEM_STRICT),
                ("Target_Broad_Cognitive", OUT_COG_BROAD),
            ] + NEG_CONTROLS,
        },
        {
            "name": "2B_HF_ACEiOnly_vs_ARBOnly_Dementia",
            "test_q": f"({ACEI} AND NOT {SACU} AND NOT {ARB}) AND ({IND_HF})",
            "ctrl_q": f"({ARB} AND NOT {SACU} AND NOT {ACEI}) AND ({IND_HF})",
            "outcomes": [
                ("Target_Strict_Dementia_AD", OUT_DEM_STRICT),
                ("Target_Broad_Cognitive", OUT_COG_BROAD),
            ] + NEG_CONTROLS[:3],
        },
        {
            "name": "2C_HTN_ACEiOnly_vs_ARBOnly_Dementia",
            "test_q": f"({ACEI} AND NOT {SACU} AND NOT {ARB}) AND ({IND_HTN})",
            "ctrl_q": f"({ARB} AND NOT {SACU} AND NOT {ACEI}) AND ({IND_HTN})",
            "outcomes": [
                ("Target_Strict_Dementia_AD", OUT_DEM_STRICT),
                ("Target_Broad_Cognitive", OUT_COG_BROAD),
            ] + NEG_CONTROLS[:3],
        },
        {
            "name": "3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA",
            "test_q": f"({PCSK9} AND NOT {STATIN_EZ}) AND ({IND_LIPID})",
            "ctrl_q": f"({STATIN_EZ} AND NOT {PCSK9}) AND ({IND_LIPID})",
            "outcomes": [("Target_Aortic_Aneurysm", OUT_AAA)] + NEG_CONTROLS,
        },
        {
            "name": "4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia",
            "test_q": f"({EGFR_TKI} AND NOT {NSCLC_CTRL}) AND ({IND_NSCLC})",
            "ctrl_q": f"({NSCLC_CTRL} AND NOT {EGFR_TKI}) AND ({IND_NSCLC})",
            "outcomes": [
                ("Target_Strict_Dementia_AD", OUT_DEM_STRICT),
                ("Target_Broad_Cognitive", OUT_COG_BROAD),
            ] + NEG_CONTROLS[:3],
        },
        {
            "name": "5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo",
            "test_q": f"({DENOS} AND NOT {BISPH}) AND ({IND_OSTEO})",
            "ctrl_q": f"({BISPH} AND NOT {DENOS}) AND ({IND_OSTEO})",
            "outcomes": [("Target_Hypothyroidism", OUT_HYPO)] + NEG_CONTROLS_OSTEO,
        },
    ]

    all_rows = []
    for comp in comparisons:
        print(f"\n================ {comp['name']} ================")
        for mode_name, extra_filter in [("ALL", ""), ("HCP", HCP_FILTER)]:
            tq = f"({comp['test_q']}) AND {extra_filter}" if extra_filter else comp["test_q"]
            cq = f"({comp['ctrl_q']}) AND {extra_filter}" if extra_filter else comp["ctrl_q"]
            n1 = openfda_count(tq)
            time.sleep(0.15)
            n0 = openfda_count(cq)
            time.sleep(0.15)
            print(f"  [{mode_name}] Denominators: Test N1={n1:,} | Ctrl N0={n0:,}")

            for out_label, out_q in comp["outcomes"]:
                a = openfda_count(f"({tq}) AND ({out_q})") if n1 > 0 else 0
                time.sleep(0.12)
                c = openfda_count(f"({cq}) AND ({out_q})") if n0 > 0 else 0
                time.sleep(0.12)
                st = ror_stats(a, n1, c, n0)
                st.update({"comparison": comp["name"], "mode": mode_name, "outcome": out_label})
                all_rows.append(st)
                sig_flag = "***" if st["fisher_p"] < 0.001 else ("**" if st["fisher_p"] < 0.01 else ("*" if st["fisher_p"] < 0.05 else ""))
                print(
                    f"    {mode_name:3s} | {out_label:26s} | Test={a:4d}/{n1:6d} ({st['rate1_10k']:5.1f}) | "
                    f"Ctrl={c:4d}/{n0:6d} ({st['rate0_10k']:5.1f}) | ROR={st['ror']:6.2f} [{st['ci_lo']:.2f}-{st['ci_hi']:.2f}] | p={st['fisher_p']:.2e} {sig_flag}"
                )

    out_json = AUDIT_DIR / "v1_08_faers_negctrl_hcp_audit.json"
    out_json.write_text(json.dumps({"results": all_rows, "elapsed_sec": round(time.time() - t0, 1)}, indent=2))
    print(f"\nSaved complete audit to {out_json} ({round(time.time() - t0, 1)}s)")


if __name__ == "__main__":
    main()
