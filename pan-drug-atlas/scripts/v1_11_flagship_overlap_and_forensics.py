#!/usr/bin/env python3
"""
Phase 4B (v1_11):
  1. Full GWAS Cohort-Overlap & Non-FinnGen Independence Audit across all 7 Flagship Axes
     (local Open Targets 26.12 Parquet tables -> Supplemental Table S5 equivalent).
  2. Case-level literature/batch forensics on the 39 HF CNS-ACEi strict dementia reports
     (identifying exact literaturereference / sender / country clusters behind the 202112 PL spike).
  3. Live connectivity probe for tabix, FinnGen R12 GCS, and eQTL Catalogue API v2
     to configure untruncated ±500 kb official R coloc::coloc.abf 5-point prior grids.
"""

import json
import os
import shutil
import time
from collections import Counter
from pathlib import Path
import duckdb
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
DATA_DIR = ROOT / "data"
CACHE_DIR = DATA_DIR / "faers_stream_cache"
AUDIT_DIR = ROOT / "results" / "v1_audit"
OPENFDA_URL = "https://api.fda.gov/drug/event.json"
OPENFDA_API_KEY = os.environ.get("OPENFDA_API_KEY", "").strip()

FLAGSHIP_AXES = [
    ("ACE", "MONDO_0004975", "Alzheimer disease"),
    ("MME", "MONDO_0004975", "Alzheimer disease"),
    ("EGFR", "MONDO_0004975", "Alzheimer disease"),
    ("GHR", "MONDO_0004981", "Atrial fibrillation"),
    ("IGF1R", "MONDO_0004981", "Atrial fibrillation"),
    ("PCSK9", "MONDO_0005350", "Abdominal aortic aneurysm"),
    ("TNFSF11", "MONDO_0005420", "Hypothyroidism"),
]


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


def fetch_cases_by_ids(report_ids: list[str]) -> list[dict]:
    out = []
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


def probe_url(label: str, url: str) -> dict:
    try:
        r = requests.head(url, timeout=12, allow_redirects=True)
        if r.status_code in (405, 400):
            r = requests.get(url, timeout=12, stream=True)
            r.close()
        return {"label": label, "status": r.status_code, "ok": 200 <= r.status_code < 400}
    except Exception as e:
        return {"label": label, "status": None, "ok": False, "error": str(e)[:120]}


def main():
    t0 = time.time()
    con = duckdb.connect()
    cis_pq = str(DATA_DIR / "atlas_coloc_hits_strict_cis.parquet")
    study_glob = str(RAW_OT / "study" / "*.parquet")

    print("=== 1. FLAGSHIP GWAS COHORT-OVERLAP & NON-FINNGEN INDEPENDENCE AUDIT ===")
    overlap_csv = AUDIT_DIR / "v1_11_flagship_cohort_overlap_audit.csv"
    axis_vals = ", ".join(f"('{g}','{d}')" for g, d, _ in FLAGSHIP_AXES)

    con.execute(f"""
        COPY (
            WITH axes(gene_symbol, disease_id) AS (VALUES {axis_vals}),
            joined AS (
                SELECT
                    c.gene_symbol,
                    c.disease_id,
                    c.disease_name,
                    c.gwas_study_id,
                    s.projectId AS gwas_project,
                    COALESCE(s.publicationFirstAuthor, s.projectId, 'NA') AS first_author,
                    COALESCE(CAST(s.publicationDate AS VARCHAR), '') AS pub_date,
                    COALESCE(s.pubmedId, '') AS pmid,
                    COALESCE(s.nCases, 0) AS n_cases,
                    COALESCE(s.nSamples, 0) AS n_samples,
                    COALESCE(CAST(s.cohorts AS VARCHAR), '[]') AS cohorts,
                    c.has_finngen,
                    c.has_mvp,
                    c.has_ukb,
                    c.has_bbj,
                    CASE
                        WHEN s.projectId = 'FINNGEN_R12' THEN 'PRIMARY_FINNGEN_R12'
                        WHEN c.has_finngen THEN 'OVERLAPS_FINNGEN'
                        ELSE 'STRICTLY_NON_FINNGEN'
                    END AS independence_status,
                    COALESCE(s.hasSumstats, FALSE) AS has_sumstats,
                    COALESCE(s.summarystatsLocation, '') AS sumstats_url,
                    c.qtl_type,
                    c.tissue_name,
                    c.h4,
                    c.h3,
                    c.beta_sign,
                    c.gwas_lead_variant,
                    c.qtl_study_id
                FROM read_parquet('{cis_pq}') c
                JOIN axes a ON c.gene_symbol = a.gene_symbol AND c.disease_id = a.disease_id
                LEFT JOIN read_parquet('{study_glob}') s ON c.gwas_study_id = s.studyId
                WHERE c.h4 >= 0.80 AND c.qtl_type IN ('pqtl', 'eqtl', 'sceqtl')
            )
            SELECT
                gene_symbol,
                disease_id,
                disease_name,
                gwas_study_id,
                gwas_project,
                first_author,
                pub_date,
                pmid,
                n_cases,
                n_samples,
                independence_status,
                cohorts,
                has_sumstats,
                ROUND(MAX(h4), 4) AS max_h4,
                ROUND(MIN(h3), 4) AS min_h3,
                ROUND(AVG(beta_sign), 2) AS mean_sign,
                STRING_AGG(DISTINCT qtl_type, ',') AS qtl_modalities,
                ANY_VALUE(gwas_lead_variant) AS lead_variant,
                ANY_VALUE(sumstats_url) AS sumstats_url
            FROM joined
            GROUP BY 1,2,3,4,5,6,7,8,9,10,11,12,13
            ORDER BY gene_symbol,
                     CASE independence_status
                         WHEN 'PRIMARY_FINNGEN_R12' THEN 1
                         WHEN 'STRICTLY_NON_FINNGEN' THEN 2
                         ELSE 3 END,
                     n_cases DESC
        ) TO '{overlap_csv}' (HEADER, DELIMITER ',')
    """)

    for gene, dis_id, label in FLAGSHIP_AXES:
        rows = con.execute(f"""
            SELECT gwas_study_id, first_author, pub_date, n_cases, independence_status,
                   max_h4, mean_sign, qtl_modalities, cohorts
            FROM read_csv_auto('{overlap_csv}')
            WHERE gene_symbol = '{gene}' AND disease_id = '{dis_id}'
            LIMIT 10
        """).fetchall()
        n_tot = con.execute(
            f"SELECT COUNT(*) FROM read_csv_auto('{overlap_csv}') WHERE gene_symbol='{gene}' AND disease_id='{dis_id}'"
        ).fetchone()[0]
        n_nonfg = con.execute(
            f"SELECT COUNT(*) FROM read_csv_auto('{overlap_csv}') WHERE gene_symbol='{gene}' AND disease_id='{dis_id}' AND independence_status='STRICTLY_NON_FINNGEN'"
        ).fetchone()[0]
        print(f"\n  >>> {gene} -> {label} ({n_tot} studies total | {n_nonfg} STRICTLY_NON_FINNGEN) <<<")
        for r in rows:
            print(
                f"      {str(r[0]):24s} | {str(r[1])[:14]:14s} ({str(r[2])[:4]:4s}) | cases={int(r[3]):7,} | "
                f"{r[4]:20s} | H4={r[5]:.3f} | sign={str(r[6]):5s} | {str(r[7]):12s} | {str(r[8])[:28]}"
            )

    print("\n=== 2. GATE-7 FORENSICS: EXACT LITERATURE & BATCH DETAILS ON HF CNS-ACEi DEMENTIA CASES ===")
    hf_acei = [json.loads(line) for line in (CACHE_DIR / "HF_ACEi_Only.jsonl").read_text().splitlines() if line.strip()]
    cns = [r for r in hf_acei if r["groups"].get("acei_cns") and not r["groups"].get("acei_noncns")]
    cns_dem_ids = [r["id"] for r in dedup_strict(cns) if r["dem_strict"]]
    cns_full = fetch_cases_by_ids(cns_dem_ids)

    lit_refs = Counter()
    batch_rows = []
    for rec in cns_full:
        ps = rec.get("primarysource") or {}
        lit = str(ps.get("literaturereference") or "").strip()
        if lit:
            lit_refs[lit[:140]] += 1
        batch_rows.append({
            "safetyreportid": rec.get("safetyreportid"),
            "receivedate": rec.get("receivedate"),
            "country": rec.get("occurcountry") or ps.get("reportercountry"),
            "sender": (rec.get("sender") or {}).get("senderorganization"),
            "companynumb": rec.get("companynumb"),
            "qualification": ps.get("qualification"),
            "literaturereference": lit,
        })

    print(f"  Inspected {len(cns_full)} deduplicated HF CNS-ACEi strict dementia records.")
    print("  Top literature references:")
    for ref, cnt in lit_refs.most_common(10):
        print(f"    [{cnt:2d}x] {ref}")

    pl_rows = [b for b in batch_rows if b["country"] in ("PL", "EU")]
    print(f"  PL/EU subset ({len(pl_rows)}/{len(batch_rows)} cases) — sample companynumb prefixes & dates:")
    prefix_counts = Counter(str(b["companynumb"] or "")[:12] for b in pl_rows)
    print("    Top companynumb prefixes:", prefix_counts.most_common(8))
    print("    PL/EU with literature ref:", sum(1 for b in pl_rows if b["literaturereference"]), "/", len(pl_rows))

    forensics_json = AUDIT_DIR / "v1_11_ramipril_cluster_forensics.json"
    forensics_json.write_text(json.dumps({
        "n_cases": len(batch_rows),
        "literature_ref_counts": lit_refs.most_common(20),
        "cases": batch_rows,
    }, indent=2))

    print("\n=== 3. LIVE PROBE FOR UNTRUNCATED R coloc::coloc.abf ENDPOINTS ===")
    print("  tabix path:", shutil.which("tabix"))
    print("  bgzip path:", shutil.which("bgzip"))
    probes = [
        probe_url("FinnGen_R12_I9_AF_tbi", "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_AF.gz.tbi"),
        probe_url("FinnGen_R12_G6_ALZHEIMER_tbi", "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_G6_ALZHEIMER.gz.tbi"),
        probe_url("FinnGen_R12_I9_ABAORTANEUR_tbi", "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_ABAORTANEUR.gz.tbi"),
        probe_url("eQTL_Catalogue_API_v2", "https://www.ebi.ac.uk/eqtl/api/v2/datasets/?size=1"),
        probe_url("eQTL_Catalogue_FTP_HTTPS", "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000256/QTD000256.all.tsv.gz.tbi"),
        probe_url("GTEx_Portal_API_v2", "https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v8"),
    ]
    for pr in probes:
        print(f"  {pr['label']:32s} | ok={str(pr['ok']):5s} | status={pr['status']} | {pr.get('error', '')}")

    print(f"\nSaved overlap audit ({overlap_csv.name}) and forensics ({forensics_json.name}) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
