#!/usr/bin/env python3
"""
Phase 2A-patch (v1_04b):
  1. Fix 'LoF' label matching on local v1_04_rare_variant_burden_screen.parquet and print
     the Top 30 strictly NOVEL Rare-Variant LoF Repurposing & Safety hits.
  2. Resolve exact Open Targets diseaseIds for cirrhosis, pancreatic/lung cancer, sepsis, CAD, etc.
  3. Benchmark fast parallel download-filter-delete on 4 colocalisation S3 parts (~230 MB transient)
     and calibrate betaRatioSignAverage directionality.
"""

import json
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import duckdb
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
DATA_DIR = ROOT / "data"
CONFIG_DIR = ROOT / "config"
AUDIT_DIR = ROOT / "results" / "v1_audit"
S3_BASE = "https://open-targets-public-data-releases.s3.eu-west-1.amazonaws.com"


def main():
    t0 = time.time()
    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    burden_pq = str(AUDIT_DIR / "v1_04_rare_variant_burden_screen.parquet")
    dis_glob = str(RAW_OT / "disease" / "*.parquet")
    study_glob = str(RAW_OT / "study" / "*.parquet")
    cs_glob = str(RAW_OT / "credible_set" / "*.parquet")
    ev_gwas_glob = str(RAW_OT / "evidence_gwas_credible_sets" / "*.parquet")
    genes_pq = str(DATA_DIR / "druggable_cis_genes.parquet")
    atlas_pq = str(CONFIG_DIR / "tier1_clinical_atlas_200.parquet")

    print("=== 1. Re-classifying Rare-Variant LoF Polarity ('LoF' exact match) ===")
    fixed_pq = str(AUDIT_DIR / "v1_04_rare_variant_burden_screen_fixed.parquet")
    con.execute(f"""
        COPY (
            SELECT
                ensembl_gene_id, gene_symbol, disease_id, disease_name,
                drug_chembl_id, drug_name, drug_type, action_type, moa_polarity,
                CASE
                    WHEN LOWER(COALESCE(directionOnTarget, '')) IN ('lof', 'loss_of_function', 'loss of function')
                         OR LOWER(COALESCE(directionOnTarget, '')) LIKE '%loss%' THEN
                        CASE
                            WHEN (LOWER(COALESCE(directionOnTrait, '')) LIKE '%protect%' OR odds_ratio < 1.0 OR beta < 0) THEN
                                CASE WHEN moa_polarity = -1 THEN 'REPURPOSING_CANDIDATE'
                                     WHEN moa_polarity = 1 THEN 'ON_TARGET_SAFETY_RISK'
                                     ELSE 'AMBIGUOUS_MOA' END
                            WHEN (LOWER(COALESCE(directionOnTrait, '')) LIKE '%risk%' OR odds_ratio > 1.0 OR beta > 0) THEN
                                CASE WHEN moa_polarity = 1 THEN 'REPURPOSING_CANDIDATE'
                                     WHEN moa_polarity = -1 THEN 'ON_TARGET_SAFETY_RISK'
                                     ELSE 'AMBIGUOUS_MOA' END
                            ELSE 'AMBIGUOUS_TRAIT_DIR'
                        END
                    ELSE 'NON_LOF_BURDEN'
                END AS predicted_clinical_role,
                known_clinical_status, drug_withdrawn,
                burden_project, burden_cohort, ancestry, n_cases, odds_ratio, beta, p_value,
                directionOnTarget, directionOnTrait
            FROM read_parquet('{burden_pq}')
        ) TO '{fixed_pq}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)
    Path(fixed_pq).replace(burden_pq)

    role_counts = con.execute(f"""
        SELECT predicted_clinical_role, known_clinical_status = 'NOVEL' AS is_novel, COUNT(*)
        FROM read_parquet('{burden_pq}')
        GROUP BY 1, 2 ORDER BY 3 DESC
    """).fetchall()
    print("  Role breakdown:", role_counts)

    print("\n--- TOP 20 STRICTLY NOVEL RARE-VARIANT LoF REPURPOSING CANDIDATES (p < 1e-5) ---")
    rep_rows = con.execute(f"""
        SELECT
            gene_symbol,
            disease_id,
            disease_name,
            MIN(p_value) AS min_p,
            ANY_VALUE(ROUND(COALESCE(odds_ratio, EXP(beta)), 3)) AS approx_or,
            MAX(n_cases) AS max_cases,
            COUNT(DISTINCT drug_name) AS n_drugs,
            STRING_AGG(DISTINCT drug_name, ', ' ORDER BY drug_name) AS drugs,
            STRING_AGG(DISTINCT burden_cohort, ',') AS cohorts
        FROM read_parquet('{burden_pq}')
        WHERE known_clinical_status = 'NOVEL'
          AND drug_withdrawn = FALSE
          AND predicted_clinical_role = 'REPURPOSING_CANDIDATE'
          AND p_value < 1e-5
        GROUP BY 1, 2, 3
        ORDER BY min_p ASC
        LIMIT 20
    """).fetchall()
    for r in rep_rows:
        print(
            f"  {r[0]:10s} | {r[2][:34]:34s} | p={r[3]:.2e} | LoF_OR={str(r[4]):6s} | "
            f"cases={str(r[5]):6s} | nDrugs={r[6]:2d} | {r[7][:42]}"
        )

    print("\n--- TOP 15 STRICTLY NOVEL RARE-VARIANT LoF ON-TARGET SAFETY RISKS (p < 1e-5) ---")
    safe_rows = con.execute(f"""
        SELECT
            gene_symbol,
            disease_id,
            disease_name,
            MIN(p_value) AS min_p,
            ANY_VALUE(ROUND(COALESCE(odds_ratio, EXP(beta)), 3)) AS approx_or,
            MAX(n_cases) AS max_cases,
            COUNT(DISTINCT drug_name) AS n_drugs,
            STRING_AGG(DISTINCT drug_name, ', ' ORDER BY drug_name) AS drugs,
            STRING_AGG(DISTINCT burden_cohort, ',') AS cohorts
        FROM read_parquet('{burden_pq}')
        WHERE known_clinical_status = 'NOVEL'
          AND drug_withdrawn = FALSE
          AND predicted_clinical_role = 'ON_TARGET_SAFETY_RISK'
          AND p_value < 1e-5
        GROUP BY 1, 2, 3
        ORDER BY min_p ASC
        LIMIT 15
    """).fetchall()
    for r in safe_rows:
        print(
            f"  {r[0]:10s} | {r[2][:34]:34s} | p={r[3]:.2e} | LoF_OR={str(r[4]):6s} | "
            f"cases={str(r[5]):6s} | nDrugs={r[6]:2d} | {r[7][:42]}"
        )

    con.execute(f"""
        COPY (
            SELECT
                gene_symbol, disease_id, disease_name, predicted_clinical_role,
                MIN(p_value) AS min_p,
                ANY_VALUE(ROUND(COALESCE(odds_ratio, EXP(beta)), 3)) AS approx_or,
                MAX(n_cases) AS max_cases,
                COUNT(DISTINCT drug_name) AS n_drugs,
                STRING_AGG(DISTINCT drug_name, '; ' ORDER BY drug_name) AS drugs,
                STRING_AGG(DISTINCT burden_cohort, '; ') AS cohorts
            FROM read_parquet('{burden_pq}')
            WHERE known_clinical_status = 'NOVEL'
              AND drug_withdrawn = FALSE
              AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE', 'ON_TARGET_SAFETY_RISK')
              AND p_value < 1e-4
            GROUP BY 1, 2, 3, 4
            ORDER BY min_p ASC
        ) TO '{AUDIT_DIR / "v1_04_top_novel_burden_hits.csv"}' (HEADER, DELIMITER ',')
    """)

    print("\n=== 2. Resolving Missing Silent-Killer Disease IDs (Cirrhosis, Pancreatic, Lung, Sepsis) ===")
    patterns = [
        ("cirrhosis", "%cirrhosis%"),
        ("pancreatic_cancer", "%pancrea%"),
        ("lung_cancer", "%lung%"),
        ("sepsis_pneumonia", "%sepsis%"),
        ("pneumonia", "%pneumonia%"),
        ("coronary", "%coronary%"),
    ]
    for label, pat in patterns:
        rows = con.execute(f"""
            SELECT
                e.diseaseId,
                d.name,
                COUNT(DISTINCT e.targetId) AS n_drug_genes,
                COUNT(*) AS n_rows
            FROM read_parquet('{ev_gwas_glob}') e
            JOIN read_parquet('{genes_pq}') g ON e.targetId = g.ensembl_gene_id
            JOIN read_parquet('{dis_glob}') d ON e.diseaseId = d.id
            WHERE LOWER(d.name) LIKE '{pat}'
              AND NOT list_contains(COALESCE(d.therapeuticAreas, []), 'EFO_0001444')
            GROUP BY 1, 2
            ORDER BY n_drug_genes DESC
            LIMIT 4
        """).fetchall()
        print(f"  [{label}]")
        for r in rows:
            print(f"    {r[0]:18s} | {r[1][:48]:48s} | drugGenes={r[2]:3d} | rows={r[3]:5d}")

    print("\n=== 3. Benchmarking Fast Parallel Download -> Filter -> Delete (4 Coloc Parts) ===")
    # Pre-index local QTL CS (1,042 druggable genes) and Clinical GWAS CS (200 atlas diseases)
    con.execute(f"""
        CREATE TEMP TABLE druggable_qtl_cs AS
        SELECT cs.id AS qtl_cs_id, s.geneId AS ensembl_gene_id, g.gene_symbol,
               s.studyType AS qtl_type, s.projectId AS qtl_project, s.biosampleFromSourceId AS tissue
        FROM read_parquet('{cs_glob}') cs
        JOIN read_parquet('{study_glob}') s ON cs.studyId = s.studyId
        JOIN read_parquet('{genes_pq}') g ON s.geneId = g.ensembl_gene_id
        WHERE s.studyType IN ('pqtl', 'eqtl', 'sceqtl', 'sqtl')
    """)
    con.execute(f"""
        CREATE TEMP TABLE atlas_gwas_cs AS
        SELECT DISTINCT
            cs.id AS gwas_cs_id,
            s.studyId AS gwas_study_id,
            s.projectId AS gwas_project,
            s.traitFromSource,
            a.disease_id,
            a.disease_name
        FROM read_parquet('{cs_glob}') cs
        JOIN read_parquet('{study_glob}') s ON cs.studyId = s.studyId
        CROSS JOIN UNNEST(s.diseaseIds) AS u(did)
        JOIN read_parquet('{atlas_pq}') a ON u.did = a.disease_id
        WHERE s.studyType = 'gwas'
    """)
    n_qtl = con.execute("SELECT COUNT(*) FROM druggable_qtl_cs").fetchone()[0]
    n_gwas = con.execute("SELECT COUNT(*) FROM atlas_gwas_cs").fetchone()[0]
    print(f"  Indexed local filter sets: {n_qtl:,} druggable QTL CS x {n_gwas:,} clinical Atlas GWAS CS")

    # Fetch list of first 4 coloc keys via S3 XML
    import xml.etree.ElementTree as ET
    r = requests.get(S3_BASE, params={"list-type": "2", "prefix": "platform/26.12/output/colocalisation/", "max-keys": "10"}, timeout=30)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    keys = [
        child.text
        for elem in root if elem.tag.split("}")[-1] == "Contents"
        for child in elem if child.tag.split("}")[-1] == "Key" and child.text.endswith(".parquet")
    ][:4]

    t_bench = time.time()
    with tempfile.TemporaryDirectory() as td:
        td_path = Path(td)

        def dl(k):
            p = td_path / Path(k).name
            with requests.get(f"{S3_BASE}/{k}", stream=True, timeout=180) as resp:
                resp.raise_for_status()
                with open(p, "wb") as f:
                    for ch in resp.iter_content(chunk_size=1024 * 1024):
                        if ch:
                            f.write(ch)
            return p

        with ThreadPoolExecutor(max_workers=4) as pool:
            local_files = [fut.result() for fut in as_completed([pool.submit(dl, k) for k in keys])]

        t_dl = time.time() - t_bench
        glob_tmp = str(td_path / "*.parquet")
        matched = con.execute(f"""
            SELECT
                q.gene_symbol, q.qtl_type, q.tissue, g.disease_name,
                c.h4, c.h3, c.betaRatioSignAverage
            FROM read_parquet('{glob_tmp}') c
            JOIN druggable_qtl_cs q ON c.rightLocusId = q.qtl_cs_id
            JOIN atlas_gwas_cs g ON c.leftLocusId = g.gwas_cs_id
            WHERE c.h4 >= 0.70
        """).fetchall()
        t_tot = time.time() - t_bench

    print(f"  4 parts downloaded in {t_dl:.1f}s | total download+filter={t_tot:.1f}s | matched H4>=0.70 clinical rows={len(matched):,}")
    print(f"  Estimated full 200-file Atlas sweep runtime: {(t_tot / 4) * 200 / 60:.1f} minutes (zero permanent disk bloat)")
    for row in matched[:12]:
        print(f"    {row[0]:10s} | {row[1]:6s} | {str(row[2])[:20]:20s} | {str(row[3])[:34]:34s} | H4={row[4]:.3f} | sign={row[6]}")

    print(f"\nDone in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
