#!/usr/bin/env python3
"""
Phase 3B (v1_07): Tissue-Specific Polarity & Live OpenFDA Active-Comparator Feasibility Pre-Flight
Checks our Top 9 L2G-verified clinical leads before launching full V4 untruncated R coloc.abf
and matched-denominator drug-object-level FAERS streaming.
"""

import json
import time
from pathlib import Path
import duckdb
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "results" / "v1_audit"
OPENFDA_URL = "https://api.fda.gov/drug/event.json"

CANDIDATES = [
    ("ACE", "MONDO_0004975", "Alzheimer disease"),
    ("MME", "MONDO_0004975", "Alzheimer disease"),
    ("EGFR", "MONDO_0004975", "Alzheimer disease"),
    ("GHR", "MONDO_0004981", "Atrial fibrillation"),
    ("IGF1R", "MONDO_0004981", "Atrial fibrillation"),
    ("EDNRA", "MONDO_0005010", "Coronary artery disorder"),
    ("CYP19A1", "MONDO_0005010", "Coronary artery disorder"),
    ("PCSK9", "MONDO_0005350", "Abdominal aortic aneurysm"),
    ("CDK6", "MONDO_0005350", "Abdominal aortic aneurysm"),
    ("TNFSF11", "MONDO_0005420", "Hypothyroidism"),
]

# Active-comparator indication-restricted FAERS feasibility checks
# (label, drug_query, indication_query, outcome_query)
FAERS_FEASIBILITY = [
    # 1. ACE & MME (Neprilysin) -> Alzheimer's / Dementia in Heart Failure & Hypertension
    ("HF_Sacubitril_vs_ARB [Sacubitril]",
     'patient.drug.openfda.generic_name:"SACUBITRIL"',
     '(patient.drug.drugindication:"CARDIAC FAILURE" OR patient.drug.drugindication:"HEART FAILURE")',
     '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA" OR patient.reaction.reactionmeddrapt:"MEMORY IMPAIRMENT" OR patient.reaction.reactionmeddrapt:"COGNITIVE DISORDER")'),
    ("HF_Sacubitril_vs_ARB [ACEi_Ctrl]",
     '(patient.drug.openfda.generic_name:"LISINOPRIL" OR patient.drug.openfda.generic_name:"RAMIPRIL" OR patient.drug.openfda.generic_name:"ENALAPRIL") AND NOT patient.drug.openfda.generic_name:"SACUBITRIL"',
     '(patient.drug.drugindication:"CARDIAC FAILURE" OR patient.drug.drugindication:"HEART FAILURE")',
     '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA" OR patient.reaction.reactionmeddrapt:"MEMORY IMPAIRMENT" OR patient.reaction.reactionmeddrapt:"COGNITIVE DISORDER")'),
    ("HF_Sacubitril_vs_ARB [ARB_Ctrl]",
     '(patient.drug.openfda.generic_name:"LOSARTAN" OR patient.drug.openfda.generic_name:"VALSARTAN" OR patient.drug.openfda.generic_name:"CANDESARTAN") AND NOT patient.drug.openfda.generic_name:"SACUBITRIL"',
     '(patient.drug.drugindication:"CARDIAC FAILURE" OR patient.drug.drugindication:"HEART FAILURE")',
     '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA" OR patient.reaction.reactionmeddrapt:"MEMORY IMPAIRMENT" OR patient.reaction.reactionmeddrapt:"COGNITIVE DISORDER")'),
    ("HTN_ACEi_vs_ARB [ACEi]",
     '(patient.drug.openfda.generic_name:"LISINOPRIL" OR patient.drug.openfda.generic_name:"RAMIPRIL" OR patient.drug.openfda.generic_name:"ENALAPRIL") AND NOT (patient.drug.openfda.generic_name:"LOSARTAN" OR patient.drug.openfda.generic_name:"VALSARTAN")',
     'patient.drug.drugindication:"HYPERTENSION"',
     '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA")'),
    ("HTN_ACEi_vs_ARB [ARB]",
     '(patient.drug.openfda.generic_name:"LOSARTAN" OR patient.drug.openfda.generic_name:"VALSARTAN" OR patient.drug.openfda.generic_name:"IRBESARTAN") AND NOT (patient.drug.openfda.generic_name:"LISINOPRIL" OR patient.drug.openfda.generic_name:"RAMIPRIL" OR patient.drug.openfda.generic_name:"SACUBITRIL")',
     'patient.drug.drugindication:"HYPERTENSION"',
     '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA")'),

    # 2. GHR & IGF1R -> Atrial Fibrillation
    ("Acro_Pegvisomant_vs_Octreotide [Pegvisomant]",
     'patient.drug.openfda.generic_name:"PEGVISOMANT"',
     'patient.drug.drugindication:"ACROMEGALY"',
     '(patient.reaction.reactionmeddrapt:"ATRIAL FIBRILLATION" OR patient.reaction.reactionmeddrapt:"ATRIAL FLUTTER")'),
    ("Acro_Pegvisomant_vs_Octreotide [Octreotide/Lanreotide]",
     '(patient.drug.openfda.generic_name:"OCTREOTIDE" OR patient.drug.openfda.generic_name:"LANREOTIDE") AND NOT patient.drug.openfda.generic_name:"PEGVISOMANT"',
     'patient.drug.drugindication:"ACROMEGALY"',
     '(patient.reaction.reactionmeddrapt:"ATRIAL FIBRILLATION" OR patient.reaction.reactionmeddrapt:"ATRIAL FLUTTER")'),
    ("TED_Teprotumumab [Teprotumumab_ALL]",
     'patient.drug.openfda.generic_name:"TEPROTUMUMAB"',
     '',
     '(patient.reaction.reactionmeddrapt:"ATRIAL FIBRILLATION" OR patient.reaction.reactionmeddrapt:"ATRIAL FLUTTER")'),

    # 3. EDNRA -> Coronary Artery Disease / MI in Pulmonary Arterial Hypertension
    ("PAH_ERA_vs_PDE5i [Ambrisentan/Macitentan/Bosentan]",
     '(patient.drug.openfda.generic_name:"AMBRISENTAN" OR patient.drug.openfda.generic_name:"MACITENTAN" OR patient.drug.openfda.generic_name:"BOSENTAN") AND NOT (patient.drug.openfda.generic_name:"SILDENAFIL" OR patient.drug.openfda.generic_name:"TADALAFIL")',
     '(patient.drug.drugindication:"PULMONARY ARTERIAL HYPERTENSION" OR patient.drug.drugindication:"PULMONARY HYPERTENSION")',
     '(patient.reaction.reactionmeddrapt:"MYOCARDIAL INFARCTION" OR patient.reaction.reactionmeddrapt:"CORONARY ARTERY DISEASE" OR patient.reaction.reactionmeddrapt:"ACUTE MYOCARDIAL INFARCTION")'),
    ("PAH_ERA_vs_PDE5i [Sildenafil/Tadalafil]",
     '(patient.drug.openfda.generic_name:"SILDENAFIL" OR patient.drug.openfda.generic_name:"TADALAFIL") AND NOT (patient.drug.openfda.generic_name:"AMBRISENTAN" OR patient.drug.openfda.generic_name:"MACITENTAN" OR patient.drug.openfda.generic_name:"BOSENTAN")',
     '(patient.drug.drugindication:"PULMONARY ARTERIAL HYPERTENSION" OR patient.drug.drugindication:"PULMONARY HYPERTENSION")',
     '(patient.reaction.reactionmeddrapt:"MYOCARDIAL INFARCTION" OR patient.reaction.reactionmeddrapt:"CORONARY ARTERY DISEASE" OR patient.reaction.reactionmeddrapt:"ACUTE MYOCARDIAL INFARCTION")'),

    # 4. CYP19A1 (Aromatase Inhibitors) -> CAD/MI vs Tamoxifen in Breast Cancer
    ("BC_AI_vs_Tamoxifen [Anastrozole/Letrozole/Exemestane]",
     '(patient.drug.openfda.generic_name:"ANASTROZOLE" OR patient.drug.openfda.generic_name:"LETROZOLE" OR patient.drug.openfda.generic_name:"EXEMESTANE") AND NOT patient.drug.openfda.generic_name:"TAMOXIFEN"',
     'patient.drug.drugindication:"BREAST CANCER"',
     '(patient.reaction.reactionmeddrapt:"MYOCARDIAL INFARCTION" OR patient.reaction.reactionmeddrapt:"CORONARY ARTERY DISEASE" OR patient.reaction.reactionmeddrapt:"ACUTE MYOCARDIAL INFARCTION")'),
    ("BC_AI_vs_Tamoxifen [Tamoxifen]",
     'patient.drug.openfda.generic_name:"TAMOXIFEN" AND NOT (patient.drug.openfda.generic_name:"ANASTROZOLE" OR patient.drug.openfda.generic_name:"LETROZOLE" OR patient.drug.openfda.generic_name:"EXEMESTANE")',
     'patient.drug.drugindication:"BREAST CANCER"',
     '(patient.reaction.reactionmeddrapt:"MYOCARDIAL INFARCTION" OR patient.reaction.reactionmeddrapt:"CORONARY ARTERY DISEASE" OR patient.reaction.reactionmeddrapt:"ACUTE MYOCARDIAL INFARCTION")'),

    # 5. TNFSF11 (Denosumab) -> Hypothyroidism vs Bisphosphonates in Osteoporosis
    ("Osteo_Denosumab_vs_Bisph [Denosumab]",
     'patient.drug.openfda.generic_name:"DENOSUMAB" AND NOT (patient.drug.openfda.generic_name:"ALENDRONATE" OR patient.drug.openfda.generic_name:"ZOLEDRONIC ACID" OR patient.drug.openfda.generic_name:"RISEDRONATE")',
     'patient.drug.drugindication:"OSTEOPOROSIS"',
     '(patient.reaction.reactionmeddrapt:"HYPOTHYROIDISM" OR patient.reaction.reactionmeddrapt:"AUTOIMMUNE THYROIDITIS")'),
    ("Osteo_Denosumab_vs_Bisph [Bisphosphonates]",
     '(patient.drug.openfda.generic_name:"ALENDRONATE" OR patient.drug.openfda.generic_name:"ZOLEDRONIC ACID" OR patient.drug.openfda.generic_name:"RISEDRONATE") AND NOT patient.drug.openfda.generic_name:"DENOSUMAB"',
     'patient.drug.drugindication:"OSTEOPOROSIS"',
     '(patient.reaction.reactionmeddrapt:"HYPOTHYROIDISM" OR patient.reaction.reactionmeddrapt:"AUTOIMMUNE THYROIDITIS")'),

    # 6. PCSK9i -> Aortic Aneurysm vs Statins/Ezetimibe in Hypercholesterolemia
    ("Lipid_PCSK9i_vs_Statin [PCSK9i]",
     '(patient.drug.openfda.generic_name:"EVOLOCUMAB" OR patient.drug.openfda.generic_name:"ALIROCUMAB" OR patient.drug.openfda.generic_name:"INCLISIRAN")',
     '(patient.drug.drugindication:"HYPERCHOLESTEROLAEMIA" OR patient.drug.drugindication:"HYPERLIPIDAEMIA")',
     '(patient.reaction.reactionmeddrapt:"AORTIC ANEURYSM" OR patient.reaction.reactionmeddrapt:"ABDOMINAL AORTIC ANEURYSM")'),
    ("Lipid_PCSK9i_vs_Statin [Ezetimibe/Atorvastatin]",
     '(patient.drug.openfda.generic_name:"ATORVASTATIN" OR patient.drug.openfda.generic_name:"EZETIMIBE") AND NOT (patient.drug.openfda.generic_name:"EVOLOCUMAB" OR patient.drug.openfda.generic_name:"ALIROCUMAB")',
     '(patient.drug.drugindication:"HYPERCHOLESTEROLAEMIA" OR patient.drug.drugindication:"HYPERLIPIDAEMIA")',
     '(patient.reaction.reactionmeddrapt:"AORTIC ANEURYSM" OR patient.reaction.reactionmeddrapt:"ABDOMINAL AORTIC ANEURYSM")'),

    # 7. CDK4/6i -> Aortic Aneurysm vs AI-only in Breast Cancer
    ("BC_CDK46_vs_AI [Palbo/Ribo/Abema]",
     '(patient.drug.openfda.generic_name:"PALBOCICLIB" OR patient.drug.openfda.generic_name:"RIBOCICLIB" OR patient.drug.openfda.generic_name:"ABEMACICLIB")',
     'patient.drug.drugindication:"BREAST CANCER"',
     '(patient.reaction.reactionmeddrapt:"AORTIC ANEURYSM" OR patient.reaction.reactionmeddrapt:"ABDOMINAL AORTIC ANEURYSM" OR patient.reaction.reactionmeddrapt:"AORTIC DISSECTION")'),
]


def openfda_count(search_str: str) -> int:
    for attempt in range(3):
        r = requests.get(OPENFDA_URL, params={"search": search_str, "limit": 1}, timeout=25)
        if r.status_code == 404:
            return 0
        if r.status_code == 429:
            time.sleep(2 * (attempt + 1))
            continue
        r.raise_for_status()
        return int(r.json().get("meta", {}).get("results", {}).get("total", 0))
    return -1


def main():
    t0 = time.time()
    con = duckdb.connect()
    cis_pq = str(DATA_DIR / "atlas_coloc_hits_strict_cis.parquet")

    print("=== 1. TISSUE-BY-TISSUE CIS-COLOC POLARITY & INDEPENDENT COHORT AUDIT (TOP 10 LEADS) ===")
    tissue_report = {}
    for gene, dis_id, label in CANDIDATES:
        rows = con.execute(f"""
            SELECT
                qtl_type,
                tissue_name,
                COUNT(DISTINCT gwas_study_id) AS n_gwas,
                COUNT(DISTINCT CASE WHEN has_finngen THEN gwas_study_id END) AS n_fg,
                COUNT(DISTINCT CASE WHEN NOT has_finngen THEN gwas_study_id END) AS n_nonfg,
                ROUND(MAX(h4), 3) AS max_h4,
                ROUND(AVG(beta_sign), 2) AS avg_sign,
                ANY_VALUE(gwas_lead_variant) AS sample_var
            FROM read_parquet('{cis_pq}')
            WHERE gene_symbol = '{gene}'
              AND disease_id = '{dis_id}'
              AND h4 >= 0.80
              AND qtl_type IN ('pqtl', 'eqtl', 'sceqtl')
            GROUP BY 1, 2
            ORDER BY (CASE WHEN qtl_type='pqtl' THEN 0 WHEN qtl_type='eqtl' THEN 1 ELSE 2 END),
                     n_gwas DESC, max_h4 DESC
            LIMIT 12
        """).fetchall()
        print(f"\n  >>> {gene} -> {label} ({dis_id}) <<<")
        tissue_report[f"{gene}_{dis_id}"] = []
        for r in rows:
            print(
                f"      {r[0]:6s} | {str(r[1])[:34]:34s} | H4={r[5]:.3f} | sign={str(r[6]):5s} | "
                f"GWAS={r[2]:2d} (FG={r[3]},nonFG={r[4]}) | var={r[7]}"
            )
            tissue_report[f"{gene}_{dis_id}"].append({
                "qtl_type": r[0], "tissue": r[1], "n_gwas": r[2],
                "n_fg": r[3], "n_nonfg": r[4], "max_h4": r[5], "avg_sign": r[6], "var": r[7]
            })

    print("\n=== 2. LIVE OPENFDA ACTIVE-COMPARATOR FEASIBILITY (PRE-STREAMING SAMPLE SIZES) ===")
    faers_results = []
    for label, drug_q, ind_q, out_q in FAERS_FEASIBILITY:
        base_q = f"({drug_q}) AND ({ind_q})" if ind_q else f"({drug_q})"
        ev_q = f"({base_q}) AND ({out_q})"
        n_total = openfda_count(base_q)
        time.sleep(0.2)
        n_ev = openfda_count(ev_q) if n_total > 0 else 0
        time.sleep(0.2)
        rate_10k = (10000.0 * n_ev / n_total) if n_total > 0 else 0.0
        print(f"  {label:56s} | N={n_total:7,} | Events={n_ev:5,} ({rate_10k:6.1f}/10k)")
        faers_results.append({
            "arm": label, "n_total": n_total, "n_events": n_ev, "rate_per_10k": round(rate_10k, 2)
        })

    out = {
        "tissue_polarity_audit": tissue_report,
        "faers_feasibility": faers_results,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    out_file = AUDIT_DIR / "v1_07_preflight_audit.json"
    out_file.write_text(json.dumps(out, indent=2))
    print(f"\nSaved pre-flight audit to {out_file} ({out['elapsed_sec']}s)")


if __name__ == "__main__":
    main()
