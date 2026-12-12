#!/usr/bin/env python3
"""
Phase 7 (v1_15): Comprehensive V1.1 Peer-Review Remediation Suite
Addresses all quantitative blockers raised in peer review and exports one clean .txt bundle:
  results/v1_audit/v1_15_remediation_bundle.txt

Modules:
  1. Gate 1-2 Locus-Level Purge, Approved-Indication Enrichment, Exact Funnel, S1 & S2 Audit
  2. Gate 7 Sensitivity Ladder, Remaining PL/EU Forensics, Symmetric ARB/NonCNS Audit,
     Mantel-Haenszel Adjusted ORs, and HTN Ramipril vs. ARB External Check
  3. Gate 6 Acromegaly SSA-Role-1 Complement, Canada-Excluded Analysis, Symmetric Forensics
  4. Untruncated R coloc.abf Additions (MME Brain/Nerve + IGF1R Atrial Appendage),
     Full PP.H0-H4, min_p12, p2=1e-3 Sensitivity, and Regional min_p Diagnostics
"""

import json
import math
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from pathlib import Path
import duckdb
import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))
import v1_12_untruncated_coloc_r as v12
import v1_12c_matched_tissue_coloc_r as v12c

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
DATA_DIR = ROOT / "data"
CACHE_DIR = DATA_DIR / "faers_stream_cache"
AUDIT_DIR = ROOT / "results" / "v1_audit"
OPENFDA_URL = "https://api.fda.gov/drug/event.json"
OPENFDA_API_KEY = os.environ.get("OPENFDA_API_KEY", "").strip()

NEW_COLOC_LOCI = [
    ("IGF1R_AFib_Atrial", "IGF1R", "I9_AF", 63532, 232461, ["heart_atrial_appendage", "heart_atrial"]),
    ("MME_AD_Cortex", "MME", "G6_ALZHEIMER", 13393, 486955, ["brain_frontal_cortex", "brain_cortex"]),
    ("MME_AD_Hippocampus", "MME", "G6_ALZHEIMER", 13393, 486955, ["brain_hippocampus", "hippocampus"]),
    ("MME_AD_Cerebellum", "MME", "G6_ALZHEIMER", 13393, 486955, ["brain_cerebellum", "cerebellum"]),
    ("MME_AD_NerveTibial", "MME", "G6_ALZHEIMER", 13393, 486955, ["nerve_tibial", "tibial_nerve", "tibial"]),
]

DEMENTIA_MEDS = ["DONEPEZIL", "ARICEPT", "MEMANTINE", "NAMENDA", "RIVASTIGMINE", "EXELON", "GALANTAMINE"]


def load_jsonl(name: str) -> list[dict]:
    return [json.loads(ln) for ln in (CACHE_DIR / f"{name}.jsonl").read_text().splitlines() if ln.strip()]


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


def compute_ror(a: int, n1: int, c: int, n0: int) -> dict:
    b, d = max(0, n1 - a), max(0, n0 - c)
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided") if (n1 and n0) else (1.0, 1.0)
    corr = 0.5 if min(a, b, c, d) == 0 else 0.0
    aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return {
        "a": a, "n1": n1, "c": c, "n0": n0,
        "r1": round(10000.0 * a / n1, 1) if n1 else 0.0,
        "r0": round(10000.0 * c / n0, 1) if n0 else 0.0,
        "ror": round(ror, 2),
        "lo": round(math.exp(math.log(ror) - 1.96 * se), 2),
        "hi": round(math.exp(math.log(ror) + 1.96 * se), 2),
        "p": pval,
    }


def mantel_haenszel(test_rows: list[dict], ctrl_rows: list[dict], outcome_field: str, strat_fn) -> dict:
    """Exact Mantel-Haenszel OR with Robins-Breslow-Greenland 95% CI across strata."""
    strata = defaultdict(lambda: [0, 0, 0, 0])  # a, b, c, d
    for r in test_rows:
        k = strat_fn(r)
        if r[outcome_field]:
            strata[k][0] += 1
        else:
            strata[k][1] += 1
    for r in ctrl_rows:
        k = strat_fn(r)
        if r[outcome_field]:
            strata[k][2] += 1
        else:
            strata[k][3] += 1

    R = S = 0.0
    P_R = Q_S = P_S_Q_R = 0.0
    n_inf = 0
    for a, b, c, d in strata.values():
        t = a + b + c + d
        if t == 0 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
            continue
        n_inf += 1
        r_i = (a * d) / t
        s_i = (b * c) / t
        p_i = (a + d) / t
        q_i = (b + c) / t
        R += r_i
        S += s_i
        P_R += p_i * r_i
        Q_S += q_i * s_i
        P_S_Q_R += p_i * s_i + q_i * r_i

    if R <= 0 or S <= 0:
        return {"or_mh": None, "lo": None, "hi": None, "n_strata": n_inf}
    or_mh = R / S
    var_ln = (P_R / (2.0 * R * R)) + (P_S_Q_R / (2.0 * R * S)) + (Q_S / (2.0 * S * S))
    se_ln = math.sqrt(max(var_ln, 1e-12))
    return {
        "or_mh": round(or_mh, 2),
        "lo": round(math.exp(math.log(or_mh) - 1.96 * se_ln), 2),
        "hi": round(math.exp(math.log(or_mh) + 1.96 * se_ln), 2),
        "n_strata": n_inf,
    }


def fetch_cases_by_ids(report_ids: list[str]) -> list[dict]:
    if not report_ids:
        return []
    out = []
    for i in range(0, len(report_ids), 25):
        chunk = report_ids[i : i + 25]
        q = " OR ".join(f'safetyreportid:"{rid}"' for rid in chunk)
        params = {"search": q, "limit": 100}
        if OPENFDA_API_KEY:
            params["api_key"] = OPENFDA_API_KEY
        for attempt in range(3):
            r = requests.get(OPENFDA_URL, params=params, timeout=30)
            if r.status_code == 200:
                out.extend(r.json().get("results", []))
                break
            if r.status_code == 404:
                break
            time.sleep(1.5 * (attempt + 1))
        time.sleep(0.25)
    return out


def openfda_count(search_str: str) -> int:
    params = {"search": search_str, "limit": 1}
    if OPENFDA_API_KEY:
        params["api_key"] = OPENFDA_API_KEY
    for attempt in range(4):
        r = requests.get(OPENFDA_URL, params=params, timeout=25)
        if r.status_code == 404:
            return 0
        if r.status_code == 200:
            return int(r.json().get("meta", {}).get("results", {}).get("total", 0))
        time.sleep(1.5 * (attempt + 1))
    return 0


def run_module_1_genetics_audit(lines: list[str]):
    con = duckdb.connect()
    raw_pq = str(DATA_DIR / "atlas_coloc_hits_raw.parquet")
    cis_pq = str(DATA_DIR / "atlas_coloc_hits_strict_cis.parquet")
    aud_pq = str(AUDIT_DIR / "v1_06_audited_atlas.parquet")
    t2_csv = str(AUDIT_DIR / "v1_06_tier2_gold_shortlist.csv")
    t1_csv = str(AUDIT_DIR / "v1_06_tier1_clean_atlas.csv")
    ind_pq = str(DATA_DIR / "known_indications.parquet")
    drugs_pq = str(DATA_DIR / "approved_drug_targets.parquet")
    dis_glob = str(RAW_OT / "disease" / "*.parquet")
    mol_glob = str(RAW_OT / "molecule" / "*.parquet")

    lines.append("\n" + "=" * 88)
    lines.append("[MODULE 1] GATE 1-2 LOCUS-LEVEL AUDIT, APPROVED-PAIR ENRICHMENT, S1 & S2 VERIFICATION")
    lines.append("=" * 88)

    # 1A. Unique (gene, disease) and unique (qtl_lead_variant, gene) cis purge (not just row-level!)
    lines.append("\n--- 1A. Row-Level vs. Unique Pair & Unique QTL-Locus Cis-Purge Audit ---")
    for qtype in ["pqtl", "eqtl", "sqtl", "sceqtl"]:
        r_row, r_pair, r_var = con.execute(f"""
            SELECT COUNT(*), COUNT(DISTINCT ensembl_gene_id || '_' || disease_id),
                   COUNT(DISTINCT ensembl_gene_id || '_' || COALESCE(qtl_lead_variant, ''))
            FROM read_parquet('{raw_pq}') WHERE qtl_type = '{qtype}'
        """).fetchone()
        c_row, c_pair, c_var = con.execute(f"""
            SELECT COUNT(*), COUNT(DISTINCT ensembl_gene_id || '_' || disease_id),
                   COUNT(DISTINCT ensembl_gene_id || '_' || COALESCE(qtl_lead_variant, ''))
            FROM read_parquet('{cis_pq}') WHERE qtl_type = '{qtype}'
        """).fetchone()
        lines.append(
            f"  {qtype:6s} | Rows: {c_row:7,}/{r_row:7,} ({100*(r_row-c_row)/r_row:5.1f}% purged) | "
            f"Unique Gene-Disease: {c_pair:4,}/{r_pair:4,} ({100*(r_pair-c_pair)/r_pair:5.1f}% purged) | "
            f"Unique Gene-LeadVar: {c_var:5,}/{r_var:5,} ({100*(r_var-c_var)/r_var:5.1f}% purged)"
        )

    # Top trans-pQTL pleiotropy hubs empirically (variants associated with >N distinct druggable proteins)
    lines.append("\n--- 1B. Empirical Trans-pQTL Pleiotropy Hubs (Top 10 Lead Variants by # Distinct Targets) ---")
    hubs = con.execute(f"""
        WITH raw_p AS (
            SELECT qtl_lead_variant, ensembl_gene_id, gene_symbol, disease_id
            FROM read_parquet('{raw_pq}') WHERE qtl_type = 'pqtl'
        ),
        cis_p AS (
            SELECT DISTINCT qtl_lead_variant, ensembl_gene_id
            FROM read_parquet('{cis_pq}') WHERE qtl_type = 'pqtl'
        )
        SELECT
            r.qtl_lead_variant,
            COUNT(DISTINCT r.ensembl_gene_id) AS n_targets,
            COUNT(DISTINCT r.disease_id) AS n_diseases,
            COUNT(*) AS n_rows
        FROM raw_p r
        LEFT JOIN cis_p c ON r.qtl_lead_variant = c.qtl_lead_variant AND r.ensembl_gene_id = c.ensembl_gene_id
        WHERE c.ensembl_gene_id IS NULL
        GROUP BY 1 ORDER BY n_targets DESC, n_rows DESC LIMIT 10
    """).fetchall()
    for v, nt, nd, nr in hubs:
        lines.append(f"  {str(v):24s} | distinct_druggable_proteins={nt:3d} | diseases={nd:3d} | coloc_rows={nr:5,}")

    # 1C. Positive-Control Enrichment (Known APPROVED Drug-Target-Disease pairs before vs after Gates 1 & 2)
    lines.append("\n--- 1C. Positive-Control Enrichment: Known Approved Gene-Disease Pairs Before vs After Gates 1 & 2 ---")
    con.execute(f"""
        CREATE TEMP TABLE approved_gd AS
        WITH dis_rel AS (
            SELECT id AS disease_id, id AS rel_id FROM read_parquet('{dis_glob}')
            UNION
            SELECT id AS disease_id, UNNEST(descendants) AS rel_id FROM read_parquet('{dis_glob}') WHERE len(descendants) > 0
            UNION
            SELECT id AS disease_id, UNNEST(parents) AS rel_id FROM read_parquet('{dis_glob}') WHERE len(parents) > 0
        )
        SELECT DISTINCT dt.ensembl_gene_id, dr.disease_id
        FROM read_parquet('{drugs_pq}') dt
        JOIN read_parquet('{ind_pq}') ki ON dt.drug_chembl_id = ki.drug_chembl_id
        JOIN dis_rel dr ON ki.disease_id = dr.rel_id
        WHERE ki.max_clinical_stage = 'APPROVAL'
    """)

    # Evaluate across all 214 clinical diseases at unique (ensembl_gene_id, disease_id) level
    stages_sql = [
        ("Stage0_Raw_Coloc_AllModalities_H4>=0.70",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{raw_pq}')"),
        ("Stage0b_Raw_pQTL_Only_H4>=0.70",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{raw_pq}') WHERE qtl_type='pqtl'"),
        ("Stage1_StrictCis_AllModalities_H4>=0.70",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{cis_pq}')"),
        ("Stage1b_StrictCis_pQTL_Only_H4>=0.70",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{cis_pq}') WHERE qtl_type='pqtl'"),
        ("Stage2_Cis_H4>=0.80_Replicated_AllL2G",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG')"),
        ("Stage3_Cis_Repl_L2G_Dom>=0.25",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG') AND l2g_verdict IN ('L2G_DOMINANT_STRONG','L2G_DOMINANT_MODERATE')"),
        ("Stage3b_Cis_Repl_L2G_Strong>=0.50",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG') AND l2g_verdict = 'L2G_DOMINANT_STRONG'"),
        ("Stage3c_L2G_Bystanders_Only",
         f"SELECT DISTINCT ensembl_gene_id, disease_id FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG') AND l2g_verdict = 'L2G_LIKELY_BYSTANDER'"),
    ]
    for slbl, q in stages_sql:
        tot, app = con.execute(f"""
            WITH s AS ({q})
            SELECT COUNT(*), SUM(CASE WHEN a.ensembl_gene_id IS NOT NULL THEN 1 ELSE 0 END)
            FROM s LEFT JOIN approved_gd a ON s.ensembl_gene_id = a.ensembl_gene_id AND s.disease_id = a.disease_id
        """).fetchone()
        pct = 100.0 * app / tot if tot else 0.0
        lines.append(f"  {slbl:42s} | total_pairs={tot:5,} | approved_known={app:4,} ({pct:5.2f}%)")

    # 1D. Exact Funnel Accounting (4,166 -> 636 and 252 -> 80) + S1 Audit for PSMA4/ESR2/ERBB2 & L2G>=0.50
    lines.append("\n--- 1D. Exact Funnel Accounting & S1 Consistency Check (PSMA4, ESR2, ERBB2, L2G>=0.50) ---")
    funnel_steps = [
        ("Cis unique gene-disease pairs (raw v1_05)", f"SELECT COUNT(DISTINCT ensembl_gene_id||'_'||disease_id) FROM read_parquet('{AUDIT_DIR}/v1_05_atlas_gene_disease_summary.parquet')"),
        ("After non-disease trait purge (v1_06 audited)", f"SELECT COUNT(DISTINCT ensembl_gene_id||'_'||disease_id) FROM read_parquet('{aud_pq}')"),
        ("H4 >= 0.80 & Replicated (FG+nonFG or >=2 nonFG)", f"SELECT COUNT(DISTINCT ensembl_gene_id||'_'||disease_id) FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG')"),
        ("+ Strictly NOVEL (ontology-checked) & not withdrawn", f"SELECT COUNT(DISTINCT ensembl_gene_id||'_'||disease_id) FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG') AND known_clinical_status='NOVEL' AND is_withdrawn=FALSE"),
        ("+ Directional clinical role (Repurp or Safety)", f"SELECT COUNT(DISTINCT ensembl_gene_id||'_'||disease_id) FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG') AND known_clinical_status='NOVEL' AND is_withdrawn=FALSE AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE','ON_TARGET_SAFETY_RISK')"),
        ("+ L2G Dominant (Strong or Moderate, >=0.25) [unique gene-dis]", f"SELECT COUNT(DISTINCT ensembl_gene_id||'_'||disease_id) FROM read_parquet('{aud_pq}') WHERE max_h4_any>=0.80 AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG','REPLICATED_MULTI_NONFG') AND known_clinical_status='NOVEL' AND is_withdrawn=FALSE AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE','ON_TARGET_SAFETY_RISK') AND l2g_verdict IN ('L2G_DOMINANT_STRONG','L2G_DOMINANT_MODERATE')"),
        ("Tier-1 CSV rows (gene x disease x role)", f"SELECT COUNT(*) FROM read_csv_auto('{t1_csv}')"),
        ("Tier-1 unique gene-disease pairs (ignoring dual-MoA split)", f"SELECT COUNT(DISTINCT gene_symbol||'_'||disease_id) FROM read_csv_auto('{t1_csv}')"),
        ("Tier-1 rows with L2G >= 0.50", f"SELECT COUNT(*) FROM read_csv_auto('{t1_csv}') WHERE max_target_l2g >= 0.50"),
        ("Tier-2 Gold CSV rows (slot x gene x role)", f"SELECT COUNT(*) FROM read_csv_auto('{t2_csv}')"),
        ("Tier-2 Gold unique (slot x gene)", f"SELECT COUNT(DISTINCT tier2_slot||'_'||gene_symbol) FROM read_csv_auto('{t2_csv}')"),
        ("Tier-2 Gold rows with L2G >= 0.50", f"SELECT COUNT(*) FROM read_csv_auto('{t2_csv}') WHERE target_l2g >= 0.50"),
    ]
    for lbl, q in funnel_steps:
        lines.append(f"  {lbl:60s}: {con.execute(q).fetchone()[0]:,}")

    t2_df = pd.read_csv(t2_csv)
    lines.append("\n  Checking PSMA4 / ESR2 / ERBB2 / CHRNA3 / HMGCR / PCSK9 inside S1 (v1_06_tier2_gold_shortlist.csv):")
    chk = t2_df[t2_df["gene_symbol"].isin(["PSMA4", "ESR2", "ERBB2", "CHRNA3", "CHRNA4", "HMGCR", "PCSK9", "ALDH2"])]
    for _, r in chk.iterrows():
        lines.append(
            f"    {r['tier2_slot']:22s} | {r['gene_symbol']:7s} | {r['predicted_clinical_role']:21s} | "
            f"L2G={r['target_l2g']:.2f} | top_gene={r['top_l2g_gene']}:{r['top_l2g_score']:.2f} | verdict={r['best_l2g_verdict']}"
        )

    # Check rows in S1 where top_l2g_gene != gene_symbol (partial dominance across multiple GWAS studies!)
    non_dom = t2_df[t2_df["gene_symbol"] != t2_df["top_l2g_gene"]]
    lines.append(f"\n  Rows in S1 where max-score top_l2g_gene != gene_symbol (mixed dominance across studies): {len(non_dom)}/{len(t2_df)}")
    for _, r in non_dom.iterrows():
        lines.append(
            f"    MIXED_L2G: {r['tier2_slot']:22s} | {r['gene_symbol']:8s} (L2G={r['target_l2g']:.2f}) vs peak_top={r['top_l2g_gene']} ({r['top_l2g_score']:.2f})"
        )

    # 1E. Deduplicated Non-Nested GWAS Study Count in S2
    lines.append("\n--- 1E. S2 Flagship GWAS Deduplication by Publication/Consortium (Fixing Nested Meta-Analysis Counting) ---")
    ov = pd.read_csv(AUDIT_DIR / "v1_11_flagship_cohort_overlap_audit.csv")
    ov["pub_key"] = ov["first_author"].astype(str) + "_" + ov["pub_date"].astype(str).str[:4]
    for (g, d), grp in ov.groupby(["gene_symbol", "disease_name"]):
        nonfg = grp[grp["independence_status"] == "STRICTLY_NON_FINNGEN"]
        fg = grp[grp["independence_status"] == "PRIMARY_FINNGEN_R12"]
        lines.append(
            f"  {g:8s} -> {d:26s} | raw_studies={len(grp):2d} (nonFG={len(nonfg):2d}) | "
            f"distinct_nonFG_pubs={nonfg['pub_key'].nunique():2d} {list(nonfg['pub_key'].unique())[:5]} | FG_R12={len(fg)}"
        )


def run_module_2_gate7_and_hf(lines: list[str]):
    lines.append("\n" + "=" * 88)
    lines.append("[MODULE 2] GATE 7 COMPLETE SENSITIVITY LADDER, SYMMETRIC COMPARATOR AUDIT & MH ADJUSTMENT")
    lines.append("=" * 88)

    hf_sacu = load_jsonl("HF_Sacubitril")
    hf_acei = load_jsonl("HF_ACEi_Only")
    hf_arb = load_jsonl("HF_ARB_Only")
    ram_for = json.loads((AUDIT_DIR / "v1_11_ramipril_cluster_forensics.json").read_text())

    cns = [r for r in hf_acei if r["groups"].get("acei_cns") and not r["groups"].get("acei_noncns")]
    noncns = [r for r in hf_acei if r["groups"].get("acei_noncns") and not r["groups"].get("acei_cns")]

    # Map case metadata from ram_for by safetyreportid
    ram_meta = {str(c["safetyreportid"]): c for c in ram_for["cases"]}
    golonko_ids = {
        str(c["safetyreportid"]) for c in ram_for["cases"]
        if "golonko" in (c.get("literaturereference") or "").lower()
        or "falls in an elderly person" in (c.get("literaturereference") or "").lower()
        or "upadki u starszej" in (c.get("literaturereference") or "").lower()
    }
    any_lit_ids = {str(c["safetyreportid"]) for c in ram_for["cases"] if (c.get("literaturereference") or "").strip()}

    # Inspect the remaining 15 PL/EU NON-literature CNS-ACEi strict dementia cases in full detail!
    lines.append("\n--- 2A. Deep Inspection of Remaining PL/EU Non-Literature CNS-ACEi Dementia Cases ---")
    cns_by_id = {r["id"]: r for r in cns}
    nonlit_pl_eu = [
        c for c in ram_for["cases"]
        if c.get("country") in ("PL", "EU") and str(c["safetyreportid"]) not in any_lit_ids
    ]
    nonlit_other = [
        c for c in ram_for["cases"]
        if c.get("country") not in ("PL", "EU") and str(c["safetyreportid"]) not in any_lit_ids
    ]
    lines.append(f"  Golonko lit IDs={len(golonko_ids)} | Non-lit PL/EU={len(nonlit_pl_eu)} | Non-lit Other countries={len(nonlit_other)}")
    for c in sorted(nonlit_pl_eu, key=lambda x: str(x.get("receivedate") or "")):
        rid = str(c["safetyreportid"])
        rec = cns_by_id.get(rid, {})
        lines.append(
            f"    PL/EU_NONLIT id={rid} | date={c.get('receivedate')} | ctry={c.get('country')} | "
            f"age={rec.get('age_yr')} | sex={rec.get('sex')} | hcp={rec.get('is_hcp')} | role1={rec.get('role1')} | "
            f"comp={str(c.get('companynumb'))[:24]}"
        )
    lines.append("  Non-lit OTHER-COUNTRY CNS-ACEi strict dementia cases:")
    for c in sorted(nonlit_other, key=lambda x: str(x.get("receivedate") or "")):
        rid = str(c["safetyreportid"])
        rec = cns_by_id.get(rid, {})
        lines.append(
            f"    OTHER_NONLIT id={rid} | date={c.get('receivedate')} | ctry={c.get('country')} | "
            f"age={rec.get('age_yr')} | sex={rec.get('sex')} | hcp={rec.get('is_hcp')} | role1={rec.get('role1')} | "
            f"comp={str(c.get('companynumb'))[:24]}"
        )

    # Fetch full JSONs for ALL 39 CNS-ACEi to check concomitant anti-dementia meds per case ID
    cns_full = fetch_cases_by_ids(list(ram_meta.keys()))
    dmed_ids = set()
    for rec in cns_full:
        rid = str(rec.get("safetyreportid", ""))
        for d in (rec.get("patient") or {}).get("drug") or []:
            txt = " ".join([str(d.get("medicinalproduct") or "")] + list((d.get("openfda") or {}).get("generic_name") or [])).upper()
            if any(dm in txt for dm in DEMENTIA_MEDS):
                dmed_ids.add(rid)
                break
    lines.append(f"  Concomitant anti-dementia meds breakdown: total={len(dmed_ids)}/39 | in Golonko={len(dmed_ids & golonko_ids)}/16 | in non-lit PL/EU={len(dmed_ids & {str(c['safetyreportid']) for c in nonlit_pl_eu})}/{len(nonlit_pl_eu)} | in Other={len(dmed_ids & {str(c['safetyreportid']) for c in nonlit_other})}/{len(nonlit_other)}")

    # 2B. Symmetric Gate 7 Audit on HF ARB (12 cases) and Non-CNS ACEi (11 cases)
    lines.append("\n--- 2B. Symmetric Gate 7 Audit on Comparator Arms (HF ARB & Non-CNS ACEi Strict Dementia) ---")
    for lbl, arm in [("HF_ARB_StrictDem", hf_arb), ("HF_NonCNS_ACEi_StrictDem", noncns)]:
        ids = [r["id"] for r in dedup_strict(arm) if r["dem_strict"]]
        full = fetch_cases_by_ids(ids)
        lits = sum(1 for rec in full if ((rec.get("primarysource") or {}).get("literaturereference") or "").strip())
        ctrys = Counter((rec.get("occurcountry") or (rec.get("primarysource") or {}).get("reportercountry") or "") for rec in full)
        ym = Counter(str(rec.get("receivedate", ""))[:6] for rec in full)
        comps = Counter(str(rec.get("companynumb") or "")[:12] for rec in full)
        lines.append(f"  [{lbl}] n={len(full)} | lit_refs={lits} | countries={ctrys.most_common(5)} | top_YYYYMM={ym.most_common(4)} | top_comp={comps.most_common(4)}")

    # 2C. Exact Gate 7 Sensitivity Ladder (Recomputed on REAL data — BOTH HCP_dedup and Role1_HCP_dedup!)
    lines.append("\n--- 2C. Exact Gate 7 Sensitivity Ladder (HF CNS-ACEi vs. HF ARB & vs. Non-CNS ACEi) ---")
    cns_hcp = dedup_strict([r for r in cns if r["is_hcp"]])
    nc_hcp = dedup_strict([r for r in noncns if r["is_hcp"]])
    arb_hcp = dedup_strict([r for r in hf_arb if r["is_hcp"]])

    cns_r1h = dedup_strict([r for r in cns if r["is_hcp"] and r["role1"]])
    nc_r1h = dedup_strict([r for r in noncns if r["is_hcp"] and r["role1"]])
    arb_r1h = dedup_strict([r for r in hf_arb if r["is_hcp"] and r["role1"]])

    dec21_pl_eu_ids = {
        str(c["safetyreportid"]) for c in ram_for["cases"]
        if c.get("country") in ("PL", "EU") and str(c.get("receivedate") or "")[:4] in ("2021", "2022", "2023")
    }

    ladder_specs = [
        ("Rung0_Baseline", lambda r: True, lambda r: True),
        ("Rung1_Excl_16_GolonkoLit", lambda r: r["id"] not in golonko_ids, lambda r: True),
        ("Rung2_Excl_All_PL_Country", lambda r: r["country"] != "PL", lambda r: r["country"] != "PL"),
        ("Rung3_Excl_PL_and_GenericEU", lambda r: r["country"] not in ("PL", "EU"), lambda r: r["country"] not in ("PL", "EU")),
        ("Rung4_Excl_Golonko_AND_CoDementiaMeds", lambda r: r["id"] not in (golonko_ids | dmed_ids), lambda r: True),
        ("Rung5_Excl_2021_2023_PL_EU_Cluster", lambda r: r["id"] not in dec21_pl_eu_ids, lambda r: True),
    ]
    for strat_lbl, t_base, nc_base, arb_base in [
        ("HCP_dedup", cns_hcp, nc_hcp, arb_hcp),
        ("Role1_HCP_dedup", cns_r1h, nc_r1h, arb_r1h),
    ]:
        lines.append(f"  [{strat_lbl}]")
        for rlbl, t_pred, c_pred in ladder_specs:
            t_sub = [r for r in t_base if t_pred(r)]
            a_sub = [r for r in arb_base if c_pred(r)]
            n_sub = [r for r in nc_base if c_pred(r)]
            res_arb = compute_ror(sum(r["dem_strict"] for r in t_sub), len(t_sub), sum(r["dem_strict"] for r in a_sub), len(a_sub))
            res_nc = compute_ror(sum(r["dem_strict"] for r in t_sub), len(t_sub), sum(r["dem_strict"] for r in n_sub), len(n_sub))
            lines.append(
                f"    {rlbl:38s} | vsARB: {res_arb['a']:2d}/{res_arb['n1']:4d} vs {res_arb['c']:2d}/{res_arb['n0']:4d} ROR={res_arb['ror']:5.2f} [{res_arb['lo']:.2f}-{res_arb['hi']:.2f}] p={res_arb['p']:.2e} | "
                f"vsNonCNS: {res_nc['a']:2d}/{res_nc['n1']:4d} vs {res_nc['c']:2d}/{res_nc['n0']:4d} ROR={res_nc['ror']:5.2f} [{res_nc['lo']:.2f}-{res_nc['hi']:.2f}] p={res_nc['p']:.2e}"
            )

    # 2D. Mantel-Haenszel Adjusted ORs (Stratified by Age Bin x Sex x HCP x Region[US/EU/Other] x Era)
    lines.append("\n--- 2D. Mantel-Haenszel Stratified ORs (AgeBin x Sex x HCP x Region x Era) ---")
    def mh_key(r):
        age = r["age_yr"]
        ab = "NA" if age is None else ("<65" if age < 65 else ("65-74" if age < 75 else "75+"))
        reg = "US" if r["country"] in ("US", "UNITED STATES") else ("PL_EU" if r["country"] in ("PL", "EU") else "OTHER")
        era = "pre2020" if r["year"] < 2020 else "2020+"
        return (ab, r["sex"] or "U", r["is_hcp"], reg, era)

    mh_tests = [
        ("HF_Sacubitril vs ARB (StrictDem, ALL_dedup)", dedup_strict(hf_sacu), dedup_strict(hf_arb), "dem_strict"),
        ("HF_Sacubitril vs ARB (BroadCog, ALL_dedup)", dedup_strict(hf_sacu), dedup_strict(hf_arb), "cog_broad"),
        ("HF_NonCNS_ACEi vs ARB (StrictDem, ALL_dedup)", dedup_strict(noncns), dedup_strict(hf_arb), "dem_strict"),
        ("HF_CNS_ACEi vs ARB (StrictDem, ALL_dedup)", dedup_strict(cns), dedup_strict(hf_arb), "dem_strict"),
        ("HF_CNS_ACEi(excl PL+EU) vs ARB(excl PL+EU) (StrictDem)", dedup_strict([r for r in cns if r["country"] not in ("PL", "EU")]), dedup_strict([r for r in hf_arb if r["country"] not in ("PL", "EU")]), "dem_strict"),
    ]
    for lbl, t_r, c_r, fld in mh_tests:
        mh = mantel_haenszel(t_r, c_r, fld, mh_key)
        lines.append(f"  {lbl:58s} | OR_MH={mh['or_mh']} [{mh['lo']}-{mh['hi']}] (informative strata={mh['n_strata']})")

    # 2E. External HTN Check: Ramipril ONLY vs ARB ONLY (HCP) — tests class/drug-specific signal outside HF
    lines.append("\n--- 2E. External Hypertension Check: Ramipril Only vs. ARB Only (HCP, OpenFDA) ---")
    IND_HTN = 'patient.drug.drugindication:"HYPERTENSION" AND NOT (patient.drug.drugindication:"CARDIAC FAILURE" OR patient.drug.drugindication:"HEART FAILURE")'
    HCP = "(primarysource.qualification:1 OR primarysource.qualification:2 OR primarysource.qualification:3)"
    RAM_Q = '(patient.drug.openfda.generic_name:"RAMIPRIL" OR patient.drug.medicinalproduct:"ALTACE")'
    ARB_Q = '(patient.drug.openfda.generic_name:"LOSARTAN" OR patient.drug.openfda.generic_name:"VALSARTAN" OR patient.drug.openfda.generic_name:"CANDESARTAN" OR patient.drug.openfda.generic_name:"IRBESARTAN")'
    DEM_Q = '(patient.reaction.reactionmeddrapt:"DEMENTIA ALZHEIMER\'S TYPE" OR patient.reaction.reactionmeddrapt:"DEMENTIA")'
    tq = f"({RAM_Q} AND NOT {ARB_Q}) AND ({IND_HTN}) AND {HCP}"
    cq = f"({ARB_Q} AND NOT {RAM_Q}) AND ({IND_HTN}) AND {HCP}"
    n1 = openfda_count(tq)
    n0 = openfda_count(cq)
    a = openfda_count(f"({tq}) AND ({DEM_Q})")
    c = openfda_count(f"({cq}) AND ({DEM_Q})")
    res_htn = compute_ror(a, n1, c, n0)
    lines.append(f"  HTN_Ramipril_vs_ARB (HCP) | {a}/{n1:,} ({res_htn['r1']}/10k) vs {c}/{n0:,} ({res_htn['r0']}/10k) | ROR={res_htn['ror']} [{res_htn['lo']}-{res_htn['hi']}] p={res_htn['p']:.2e}")


def run_module_3_gate6_acromegaly(lines: list[str]):
    lines.append("\n" + "=" * 88)
    lines.append("[MODULE 3] GATE 6 ACROMEGALY: SSA-ROLE-1 COMPLEMENT, CANADA-EXCLUDED & SYMMETRIC FORENSICS")
    lines.append("=" * 88)

    pegv_only = load_jsonl("Acro_Pegv_Only")
    pegv_ssa = load_jsonl("Acro_Pegv_Plus_SSA")
    ssa_only = load_jsonl("Acro_SSA_Only")

    # 3A. SSA-Role-1 Complement & Canada-Excluded Sensitivity
    lines.append("\n--- 3A. SSA-Role-1 Complement & Canada-Excluded Sensitivity (Pegv+SSA vs. SSA-Only) ---")
    tests = [
        ("ALL_dedup (Full)", dedup_strict(pegv_ssa), dedup_strict(ssa_only)),
        ("SSA_Role1_Complement (SSA=Role1 in BOTH arms)",
         dedup_strict([r for r in pegv_ssa if r["group_role1"].get("ssa")]),
         dedup_strict([r for r in ssa_only if r["role1"]])),
        ("SSA_Role1_Complement_HCP",
         dedup_strict([r for r in pegv_ssa if r["group_role1"].get("ssa") and r["is_hcp"]]),
         dedup_strict([r for r in ssa_only if r["role1"] and r["is_hcp"]])),
        ("Pegv_Role1_vs_SSA_Role1 (Original Gate 6)",
         dedup_strict([r for r in pegv_ssa if r["role1"]]),
         dedup_strict([r for r in ssa_only if r["role1"]])),
        ("EXCLUDE_CANADA_ALL_dedup",
         dedup_strict([r for r in pegv_ssa if r["country"] != "CA"]),
         dedup_strict([r for r in ssa_only if r["country"] != "CA"])),
        ("EXCLUDE_CANADA_HCP_dedup",
         dedup_strict([r for r in pegv_ssa if r["country"] != "CA" and r["is_hcp"]]),
         dedup_strict([r for r in ssa_only if r["country"] != "CA" and r["is_hcp"]])),
        ("EXCLUDE_CANADA_SSA_Role1_Complement",
         dedup_strict([r for r in pegv_ssa if r["country"] != "CA" and r["group_role1"].get("ssa")]),
         dedup_strict([r for r in ssa_only if r["country"] != "CA" and r["role1"]])),
        ("CANADA_ONLY_ALL_dedup",
         dedup_strict([r for r in pegv_ssa if r["country"] == "CA"]),
         dedup_strict([r for r in ssa_only if r["country"] == "CA"])),
    ]
    for lbl, t_sub, c_sub in tests:
        res = compute_ror(sum(r["afib"] for r in t_sub), len(t_sub), sum(r["afib"] for r in c_sub), len(c_sub))
        lines.append(
            f"  {lbl:48s} | {res['a']:2d}/{res['n1']:4d} ({res['r1']:5.1f}) vs {res['c']:2d}/{res['n0']:4d} ({res['r0']:5.1f}) | "
            f"ROR={res['ror']:5.2f} [{res['lo']:.2f}-{res['hi']:.2f}] p={res['p']:.2e}"
        )

    # 3B. Symmetric Case-Level Forensics (companynumb, sender, reporttype, lit) on Acro Pegv+SSA (48) & SSA-Only (36)
    lines.append("\n--- 3B. Symmetric Case-Level Forensics on Acromegaly AFib Cases (Pegv+SSA vs. SSA-Only) ---")
    for lbl, arm in [("Acro_PegvPlusSSA_AFib", pegv_ssa), ("Acro_SSAOnly_AFib", ssa_only), ("Acro_PegvOnly_AFib", pegv_only)]:
        ids = [r["id"] for r in dedup_strict(arm) if r["afib"]]
        full = fetch_cases_by_ids(ids)
        senders = Counter((rec.get("sender") or {}).get("senderorganization", "NA") for rec in full)
        comps = Counter(str(rec.get("companynumb") or "")[:12] for rec in full)
        rtypes = Counter(str(rec.get("reporttype") or "NA") for rec in full)  # 1=Spont, 2=Study, 3=Other
        lits = sum(1 for rec in full if ((rec.get("primarysource") or {}).get("literaturereference") or "").strip())
        ctrys = Counter((rec.get("occurcountry") or (rec.get("primarysource") or {}).get("reportercountry") or "") for rec in full)
        ssa_drugs = Counter()
        for rec in full:
            for d in (rec.get("patient") or {}).get("drug") or []:
                txt = " ".join([str(d.get("medicinalproduct") or "")] + list((d.get("openfda") or {}).get("generic_name") or [])).upper()
                for sd in ("OCTREOTIDE", "LANREOTIDE", "PASIREOTIDE"):
                    if sd in txt:
                        ssa_drugs[sd] += 1
        lines.append(f"  [{lbl}] fetched={len(full)} | lit={lits} | reporttype(1=Spont,2=Study)={dict(rtypes)}")
        lines.append(f"    countries={ctrys.most_common(5)} | senders={senders.most_common(4)} | comp_prefixes={comps.most_common(4)}")
        lines.append(f"    SSA_drug_mentions={dict(ssa_drugs)}")

    # 3C. Pegv-Only vs SSA-Only Negative-Control Geometric Mean Calibration
    lines.append("\n--- 3C. Pegv-Only vs. SSA-Only Negative-Control Baseline Check (Addressing Dilution Consistency) ---")
    p_hcp = dedup_strict([r for r in pegv_only if r["is_hcp"]])
    s_hcp = dedup_strict([r for r in ssa_only if r["is_hcp"]])
    nc_rors = []
    for fld in ["afib", "nc_oa", "nc_cat", "nc_bp", "nc_hypo"]:
        res = compute_ror(sum(r[fld] for r in p_hcp), len(p_hcp), sum(r[fld] for r in s_hcp), len(s_hcp))
        lines.append(f"  HCP_dedup | {fld:8s} | {res['a']:2d}/{res['n1']:4d} vs {res['c']:3d}/{res['n0']:4d} | ROR={res['ror']:.2f} [{res['lo']:.2f}-{res['hi']:.2f}] p={res['p']:.2e}")
        if fld.startswith("nc_"):
            nc_rors.append(res["ror"])
    gmean = math.exp(sum(math.log(max(x, 1e-6)) for x in nc_rors) / len(nc_rors))
    lines.append(f"  Geometric mean of 4 HCP negative-control RORs = {gmean:.3f} (AFib ROR 0.65 / NC_gmean = {0.65/gmean:.1f}x relative to depressed NC baseline)")


def run_module_4_coloc_upgrades(lines: list[str]):
    lines.append("\n" + "=" * 88)
    lines.append("[MODULE 4] UNTRUNCATED R coloc.abf ADDITIONS (MME & IGF1R ATRIAL), FULL PP.H0-H4, min_p12 & p2 SENSITIVITY")
    lines.append("=" * 88)

    con = duckdb.connect()
    genes_df = con.execute(
        f"SELECT gene_symbol, ensembl_gene_id, chrom, cis_start_500kb, cis_end_500kb "
        f"FROM read_parquet('{DATA_DIR / 'druggable_cis_genes.parquet'}')"
    ).df().set_index("gene_symbol")

    meta_df = v12.resolve_gtex_datasets()
    new_records = []

    for label, gene, fg_code, n_cases, n_ctrl, t_pats in NEW_COLOC_LOCI:
        g = genes_df.loc[gene]
        ensg = str(g["ensembl_gene_id"]).split(".")[0]
        chrom = str(g["chrom"]).replace("chr", "")
        region = f"{chrom}:{int(g['cis_start_500kb'])}-{int(g['cis_end_500kb'])}"

        hit = v12c.find_exact_gtex_dataset(meta_df, t_pats)
        if not hit:
            new_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "status": "NO_META_MATCH"})
            continue
        qtd, tname, n_eqtl, eqtl_url = hit
        fg_url = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{fg_code}.gz"
        print(f"  Running coloc: {label} ({gene} | {fg_code} x {qtd} [{tname}])...")
        try:
            fg_hdr, fg_rows = v12.tabix_query(fg_url, region)
            eq_hdr, eq_rows = v12.tabix_query(eqtl_url, region)
        except Exception as e:
            new_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "qtd": qtd, "tissue": tname, "status": f"FETCH_ERROR: {e}"})
            continue

        fg_idx = {c: i for i, c in enumerate(fg_hdr)}
        eq_idx = {c: i for i, c in enumerate(eq_hdr)}

        fg_map = {}
        for r in fg_rows:
            try:
                pos = int(r[fg_idx["pos"]])
                ref, alt = r[fg_idx["ref"]].upper(), r[fg_idx["alt"]].upper()
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                beta, se = float(r[fg_idx["beta"]]), float(r[fg_idx["sebeta"]])
                pval, af = float(r[fg_idx["pval"]]), float(r[fg_idx["af_alt"]])
                if not (se > 0 and math.isfinite(beta) and math.isfinite(se) and 0.005 < af < 0.995):
                    continue
                if v12.is_palindrome(ref, alt) and 0.42 <= af <= 0.58:
                    continue
                key = (pos, ref, alt)
                if key not in fg_map or pval < fg_map[key][3]:
                    rs_col = fg_idx.get("rsids", 4)
                    fg_map[key] = (beta, se, af, pval, r[rs_col] if rs_col < len(r) else "")
            except (ValueError, IndexError, KeyError):
                continue

        gene_col = "gene_id" if "gene_id" in eq_idx else "molecular_trait_id"
        harmonized = {}
        for r in eq_rows:
            try:
                if r[eq_idx[gene_col]].split(".")[0] != ensg:
                    continue
                pos = int(r[eq_idx["position"]])
                ref, alt = r[eq_idx["ref"]].upper(), r[eq_idx["alt"]].upper()
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                b_eq, s_eq = float(r[eq_idx["beta"]]), float(r[eq_idx["se"]])
                p_eq, maf = float(r[eq_idx["pvalue"]]), float(r[eq_idx["maf"]])
                if not (s_eq > 0 and math.isfinite(b_eq) and math.isfinite(s_eq) and 0.005 < maf < 0.501):
                    continue
                if v12.is_palindrome(ref, alt) and 0.42 <= maf <= 0.58:
                    continue
                if (pos, ref, alt) in fg_map:
                    b_gw, s_gw, _, p_gw, rsid = fg_map[(pos, ref, alt)]
                    b_eq_aligned = b_eq
                elif (pos, alt, ref) in fg_map:
                    b_gw, s_gw, _, p_gw, rsid = fg_map[(pos, alt, ref)]
                    b_eq_aligned = -b_eq
                else:
                    continue
                snp_id = f"{chrom}_{pos}_{ref}_{alt}"
                if snp_id not in harmonized or p_eq < harmonized[snp_id]["p_eqtl"]:
                    harmonized[snp_id] = {
                        "snp": snp_id, "rsid": rsid, "beta_gwas": b_gw, "se_gwas": s_gw,
                        "p_gwas": p_gw, "beta_eqtl": b_eq_aligned, "se_eqtl": s_eq,
                        "p_eqtl": p_eq, "maf": min(max(maf, 0.006), 0.499),
                    }
            except (ValueError, IndexError, KeyError):
                continue

        hdf = pd.DataFrame(list(harmonized.values()))
        if len(hdf) < 50:
            new_records.append({"locus": label, "gene": gene, "fg_code": fg_code, "qtd": qtd, "tissue": tname, "n_snps": len(hdf), "status": "INSUFFICIENT_SNPS"})
            continue

        with tempfile.TemporaryDirectory() as td:
            in_tsv, out_tsv = Path(td) / "harm.tsv", Path(td) / "coloc_grid.tsv"
            hdf.to_csv(in_tsv, sep="\t", index=False)
            case_prop = n_cases / float(n_cases + n_ctrl)
            subprocess.check_call([
                "Rscript", str(v12.R_SCRIPT), str(in_tsv), str(out_tsv),
                str(n_eqtl), f"{case_prop:.6f}", str(n_cases + n_ctrl),
            ])
            grid = pd.read_csv(out_tsv, sep="\t")

        iv = hdf.sort_values("p_eqtl").iloc[0]
        f_stat = (iv["beta_eqtl"] / iv["se_eqtl"]) ** 2
        wald_b = iv["beta_gwas"] / iv["beta_eqtl"]
        se2 = math.sqrt(
            (iv["se_gwas"] ** 2) / (iv["beta_eqtl"] ** 2)
            + ((iv["beta_gwas"] ** 2) * (iv["se_eqtl"] ** 2)) / (iv["beta_eqtl"] ** 4)
        )
        new_records.append({
            "locus": label, "gene": gene, "ensembl_id": ensg, "fg_code": fg_code,
            "qtd": qtd, "tissue": tname, "n_eqtl": n_eqtl, "n_snps": int(len(hdf)),
            "min_p_gwas_region": float(hdf["p_gwas"].min()),
            "min_p_eqtl_region": float(hdf["p_eqtl"].min()),
            "status": "OK", "prior_grid": grid.to_dict(orient="records"),
            "lead_iv": {
                "snp": iv["snp"], "rsid": str(iv["rsid"]), "f_stat": round(float(f_stat), 2),
                "p_eqtl": float(iv["p_eqtl"]), "p_gwas": float(iv["p_gwas"]),
                "wald_or": round(float(math.exp(wald_b)), 4),
                "wald_ci2_lo": round(float(math.exp(wald_b - 1.96 * se2)), 4),
                "wald_ci2_hi": round(float(math.exp(wald_b + 1.96 * se2)), 4),
            },
        })

    # Merge with all 15 existing loci -> 20 total loci
    base = json.loads((AUDIT_DIR / "v1_12_untruncated_coloc_grid_combined.json").read_text())
    all_loci = base["loci"] + new_records
    out_comb = AUDIT_DIR / "v1_15_untruncated_coloc_all20.json"
    out_comb.write_text(json.dumps({"loci": all_loci}, indent=2))

    # Print complete PP.H0-H4, exact min_p12 (for PP.H4>=0.80), and exact p2=1e-3 sensitivity
    lines.append(f"\n  Complete 20-Locus Summary (Default p1=p2=1e-4, p12=1e-5; plus exact min_p12 & p2=1e-3 sensitivity):")
    for loc in all_loci:
        if loc.get("status") != "OK":
            lines.append(f"  {loc['locus']:26s} | status={loc.get('status')} | nSNPs={loc.get('n_snps', 0)}")
            continue
        g0 = loc["prior_grid"][0]  # p12 = 1e-5
        h0, h1, h2, h3, h4 = g0["PP_H0"], g0["PP_H1"], g0["PP_H2"], g0["PP_H3"], g0["PP_H4"]
        # Exact min_p12 for PP.H4 >= 0.80 (fixing p1=p2=1e-4)
        min_p12 = 1e-5 * 4.0 * ((1.0 - h4) / h4) if h4 > 0 else float("inf")
        # Exact analytical PP.H4 if cis-eQTL prior p2 is raised 10x to 1e-3 (with p1=1e-4, p12=1e-5)
        # H2 and H3 scale by 10x; H0, H1, H4 unscaled
        denom_p2 = h0 + h1 + 10.0 * h2 + 10.0 * h3 + h4
        h4_p2_1e3 = h4 / denom_p2 if denom_p2 > 0 else 0.0
        iv = loc["lead_iv"]
        lines.append(
            f"  {loc['locus']:26s} | SNPs={loc['n_snps']:4d} | H0={h0:.3f} H1={h1:.3f} H2={h2:.3f} H3={h3:.3f} H4={h4:.4f} | "
            f"min_p12(0.8)={min_p12:.2e} | H4(p2=1e-3)={h4_p2_1e3:.4f} | BF={g0['BF_H4_H3']:6.2f} | "
            f"IV_pGW={iv['p_gwas']:.2e} IV_pEQ={iv['p_eqtl']:.2e} OR={iv['wald_or']:.3f}[{iv['wald_ci2_lo']:.3f}-{iv['wald_ci2_hi']:.3f}]"
        )


def main():
    t0 = time.time()
    lines = [
        "=" * 88,
        "PAN-DRUG ATLAS V1.1 PEER-REVIEW REMEDIATION BUNDLE (v1_15)",
        "=" * 88,
    ]
    run_module_1_genetics_audit(lines)
    run_module_2_gate7_and_hf(lines)
    run_module_3_gate6_acromegaly(lines)
    run_module_4_coloc_upgrades(lines)

    lines.append(f"\nElapsed: {time.time() - t0:.1f}s")
    out_txt = AUDIT_DIR / "v1_15_remediation_bundle.txt"
    out_txt.write_text("\n".join(lines) + "\n")
    print(f"\nSaved complete remediation bundle to {out_txt} ({out_txt.stat().st_size / 1024:.1f} KB, {time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
