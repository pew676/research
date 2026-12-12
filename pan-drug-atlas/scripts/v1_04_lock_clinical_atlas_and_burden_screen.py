#!/usr/bin/env python3
"""
Phase 2A (v1_04):
  1. Filter Open Targets disease ontology to pure clinical diseases (excluding lab measurements).
  2. Resolve exact diseaseIds & FinnGen vs non-FinnGen (MVP/UKB/BBJ) GWAS coverage for:
       - Tier 2: 15 Pre-Registered Silent Killers
       - Tier 1: Top ~150 well-powered Clinical Atlas diseases
  3. Run First Live Pan-Drug Discovery Screen on local Rare-Variant Gene Burden
     (evidence_gene_burden) x 1,042 druggable genes with ontology-aware novelty subtraction.
  4. Benchmark DuckDB httpfs speed on 1 remote colocalisation file & verify sign convention.
"""

import json
import time
from pathlib import Path
import duckdb

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
DATA_DIR = ROOT / "data"
CONFIG_DIR = ROOT / "config"
AUDIT_DIR = ROOT / "results" / "v1_audit"
CONFIG_DIR.mkdir(parents=True, exist_ok=True)
AUDIT_DIR.mkdir(parents=True, exist_ok=True)

S3_BASE = "https://open-targets-public-data-releases.s3.eu-west-1.amazonaws.com"

# 15 Pre-registered Silent-Killer search patterns (exact/primary clinical disease names)
SILENT_KILLER_QUERIES = [
    ("coronary_artery_disease", ["coronary artery disease", "myocardial infarction"]),
    ("heart_failure", ["heart failure"]),
    ("atrial_fibrillation", ["atrial fibrillation"]),
    ("ischemic_stroke", ["ischemic stroke"]),
    ("venous_thromboembolism", ["venous thromboembolism", "pulmonary embolism"]),
    ("abdominal_aortic_aneurysm", ["abdominal aortic aneurysm", "aortic aneurysm"]),
    ("alzheimers_disease", ["alzheimer disease"]),
    ("parkinsons_disease", ["parkinson disease"]),
    ("chronic_kidney_disease", ["chronic kidney disease", "diabetic kidney disease"]),
    ("liver_cirrhosis_mash", ["liver cirrhosis", "metabolic dysfunction-associated steatotic liver disease", "nonalcoholic fatty liver disease"]),
    ("pulmonary_fibrosis", ["idiopathic pulmonary fibrosis", "pulmonary fibrosis"]),
    ("lung_cancer", ["lung carcinoma", "non-small cell lung carcinoma"]),
    ("pancreatic_cancer", ["pancreatic carcinoma", "pancreatic ductal adenocarcinoma"]),
    ("colorectal_cancer", ["colorectal carcinoma", "colorectal cancer"]),
    ("sepsis_or_sle", ["sepsis", "systemic lupus erythematosus"]),
]


def main():
    t0 = time.time()
    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    dis_glob = str(RAW_OT / "disease" / "*.parquet")
    study_glob = str(RAW_OT / "study" / "*.parquet")
    cs_glob = str(RAW_OT / "credible_set" / "*.parquet")
    ev_gwas_glob = str(RAW_OT / "evidence_gwas_credible_sets" / "*.parquet")
    burden_glob = str(RAW_OT / "evidence_gene_burden" / "*.parquet")
    warn_glob = str(RAW_OT / "drug_warning" / "*.parquet")
    pv_glob = str(RAW_OT / "pharmacovigilance" / "*.parquet")

    drugs_pq = str(DATA_DIR / "approved_drug_targets.parquet")
    genes_pq = str(DATA_DIR / "druggable_cis_genes.parquet")
    ind_pq = str(DATA_DIR / "known_indications.parquet")

    print("=== 1. Building Pure Clinical Disease Catalog (Excluding Lab Measurements) ===")
    # Exclude EFO_0001444 (measurement), GO_0008150 (biological process), and OBA_/HP_ trait codes
    con.execute(f"""
        CREATE TEMP TABLE clinical_diseases AS
        SELECT
            id AS disease_id,
            name AS disease_name,
            COALESCE(therapeuticAreas, []) AS therapeutic_areas,
            COALESCE(parents, []) AS parents,
            COALESCE(descendants, []) AS descendants
        FROM read_parquet('{dis_glob}')
        WHERE NOT list_contains(COALESCE(therapeuticAreas, []), 'EFO_0001444')
          AND NOT list_contains(COALESCE(therapeuticAreas, []), 'GO_0008150')
          AND id NOT LIKE 'OBA_%'
          AND id NOT LIKE 'HP_%'
          AND LOWER(name) NOT LIKE '%measurement%'
          AND LOWER(name) NOT LIKE '% count'
          AND LOWER(name) NOT LIKE '% level'
          AND LOWER(name) NOT LIKE '% concentration'
          AND LOWER(name) NOT LIKE '% ratio'
          AND LOWER(name) NOT LIKE '% volume'
          AND LOWER(name) NOT LIKE '% mass'
          AND LOWER(name) NOT LIKE '% height'
          AND LOWER(name) NOT LIKE '% weight'
    """)
    n_clin = con.execute("SELECT COUNT(*) FROM clinical_diseases").fetchone()[0]
    print(f"  Retained {n_clin:,} pure clinical disease ontology nodes.")

    print("\n=== 2. Auditing GWAS Cohort Independence (FinnGen vs Non-FinnGen MVP/UKB/BBJ) per Disease ===")
    con.execute(f"""
        CREATE TEMP TABLE gwas_study_cohorts AS
        SELECT
            s.studyId,
            s.projectId,
            UNNEST(s.diseaseIds) AS disease_id,
            COALESCE(s.nCases, 0) AS n_cases,
            COALESCE(s.nSamples, 0) AS n_samples,
            (s.projectId = 'FINNGEN_R12' OR LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%finngen%') AS has_finngen,
            (LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%mvp%') AS has_mvp,
            (LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%ukb%') AS has_ukb,
            (LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%bbj%') AS has_bbj
        FROM read_parquet('{study_glob}') s
        WHERE s.studyType = 'gwas' AND s.diseaseIds IS NOT NULL
    """)

    con.execute(f"""
        CREATE TEMP TABLE disease_power_summary AS
        WITH cs_counts AS (
            SELECT
                e.diseaseId AS disease_id,
                COUNT(DISTINCT e.targetId) AS n_druggable_genes,
                COUNT(DISTINCT e.studyLocusId) AS n_druggable_cs
            FROM read_parquet('{ev_gwas_glob}') e
            JOIN read_parquet('{genes_pq}') g ON e.targetId = g.ensembl_gene_id
            GROUP BY 1
        ),
        study_agg AS (
            SELECT
                disease_id,
                COUNT(DISTINCT studyId) AS n_gwas_studies,
                COUNT(DISTINCT CASE WHEN has_finngen THEN studyId END) AS n_finngen_studies,
                COUNT(DISTINCT CASE WHEN NOT has_finngen THEN studyId END) AS n_non_finngen_studies,
                COUNT(DISTINCT CASE WHEN has_mvp AND NOT has_finngen THEN studyId END) AS n_mvp_indep,
                COUNT(DISTINCT CASE WHEN has_ukb AND NOT has_finngen THEN studyId END) AS n_ukb_indep,
                COUNT(DISTINCT CASE WHEN has_bbj AND NOT has_finngen THEN studyId END) AS n_bbj_indep,
                MAX(n_cases) AS max_cases,
                MAX(CASE WHEN NOT has_finngen THEN n_cases ELSE 0 END) AS max_non_finngen_cases
            FROM gwas_study_cohorts
            GROUP BY 1
        )
        SELECT
            d.disease_id,
            d.disease_name,
            COALESCE(c.n_druggable_genes, 0) AS n_druggable_genes,
            COALESCE(c.n_druggable_cs, 0) AS n_druggable_cs,
            s.n_gwas_studies,
            s.n_finngen_studies,
            s.n_non_finngen_studies,
            s.n_mvp_indep,
            s.n_ukb_indep,
            s.n_bbj_indep,
            s.max_cases,
            s.max_non_finngen_cases
        FROM clinical_diseases d
        JOIN study_agg s ON d.disease_id = s.disease_id
        LEFT JOIN cs_counts c ON d.disease_id = c.disease_id
    """)

    print("\n--- Tier 2 Candidates: Resolving 15 Pre-Registered Silent Killers ---")
    tier2_resolved = []
    for slot, names in SILENT_KILLER_QUERIES:
        name_sql = ", ".join(f"'{n.lower()}'" for n in names)
        rows = con.execute(f"""
            SELECT disease_id, disease_name, n_druggable_genes, n_finngen_studies,
                   n_non_finngen_studies, n_mvp_indep, n_ukb_indep, n_bbj_indep, max_cases
            FROM disease_power_summary
            WHERE LOWER(disease_name) IN ({name_sql})
            ORDER BY n_druggable_genes DESC, max_cases DESC
        """).fetchall()
        print(f"  [{slot:26s}]")
        for r in rows[:3]:
            print(
                f"     {r[0]:16s} | {r[1][:38]:38s} | drugGenes={r[2]:3d} | "
                f"FG={r[3]:2d} | nonFG={r[4]:3d} (MVP={r[5]},UKB={r[6]},BBJ={r[7]}) | maxCases={r[8]:,}"
            )
            tier2_resolved.append({
                "slot": slot, "disease_id": r[0], "disease_name": r[1],
                "n_druggable_genes": r[2], "n_finngen": r[3], "n_non_finngen": r[4],
                "max_cases": r[8],
            })

    # Export Tier 1 Atlas candidate list: Top 200 clinical diseases with >= 1,000 max cases and >= 1 non-FinnGen study
    con.execute(f"""
        COPY (
            SELECT *
            FROM disease_power_summary
            WHERE max_cases >= 1000
              AND n_druggable_genes >= 5
              AND (n_finngen_studies >= 1 OR n_non_finngen_studies >= 2)
            ORDER BY n_druggable_genes DESC, max_cases DESC
            LIMIT 200
        ) TO '{CONFIG_DIR / "tier1_clinical_atlas_200.parquet"}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)
    top_atlas = con.execute(f"""
        SELECT disease_id, disease_name, n_druggable_genes, n_finngen_studies, n_non_finngen_studies, max_cases
        FROM read_parquet('{CONFIG_DIR / "tier1_clinical_atlas_200.parquet"}')
        LIMIT 30
    """).fetchall()
    print("\n--- Top 30 Clinical Diseases in Tier 1 Open Atlas (Pure Clinical, No Lab Measures) ---")
    for r in top_atlas:
        print(f"  {r[0]:16s} | {r[1][:42]:42s} | drugGenes={r[2]:3d} | FG={r[3]:2d} | nonFG={r[4]:3d} | maxCases={r[5]:,}")

    print("\n=== 3. LIVE DISCOVERY #1: Rare-Variant Gene Burden x 1,042 Druggable Genes ===")
    dir_combos = con.execute(f"""
        SELECT directionOnTarget, directionOnTrait, COUNT(*)
        FROM read_parquet('{burden_glob}')
        GROUP BY 1, 2 ORDER BY 3 DESC LIMIT 12
    """).fetchall()
    print("  Burden directionOnTarget x directionOnTrait values:", dir_combos)

    # Ontology-aware known indication map + drug warnings
    con.execute(f"""
        CREATE TEMP TABLE burden_screen AS
        WITH burden_clean AS (
            SELECT
                b.targetId AS ensembl_gene_id,
                b.diseaseId AS disease_id,
                cd.disease_name,
                b.projectId AS burden_project,
                b.cohortId AS burden_cohort,
                b.ancestry,
                b.studyCases AS n_cases,
                b.studySampleSize AS n_samples,
                b.oddsRatio AS odds_ratio,
                b.beta,
                (b.pValueMantissa * POWER(10.0, b.pValueExponent)) AS p_value,
                b.directionOnTarget,
                b.directionOnTrait,
                b.score AS ot_score,
                cd.parents AS dis_parents,
                cd.descendants AS dis_descendants
            FROM read_parquet('{burden_glob}') b
            JOIN clinical_diseases cd ON b.diseaseId = cd.disease_id
            JOIN read_parquet('{genes_pq}') g ON b.targetId = g.ensembl_gene_id
            WHERE b.pValueMantissa IS NOT NULL AND b.pValueExponent IS NOT NULL
              AND (b.pValueMantissa * POWER(10.0, b.pValueExponent)) < 1e-4
        ),
        drug_hits AS (
            SELECT
                bc.*,
                dt.drug_chembl_id,
                dt.drug_name,
                dt.drug_type,
                dt.gene_symbol,
                dt.action_type,
                dt.moa_polarity,
                -- Polarity logic for Loss-of-Function rare variants:
                -- If LoF protects against disease (directionOnTrait = 'protect' or OR < 1 / beta < 0):
                --   Antagonist/Inhibitor (-1) = REPURPOSING; Agonist/Activator (+1) = SAFETY_RISK
                -- If LoF increases risk (directionOnTrait = 'risk' or OR > 1 / beta > 0):
                --   Agonist/Activator (+1) = REPURPOSING; Antagonist/Inhibitor (-1) = SAFETY_RISK
                CASE
                    WHEN LOWER(COALESCE(bc.directionOnTarget, '')) LIKE '%loss%' THEN
                        CASE
                            WHEN (LOWER(COALESCE(bc.directionOnTrait, '')) LIKE '%protect%' OR bc.odds_ratio < 1.0 OR bc.beta < 0) THEN
                                CASE WHEN dt.moa_polarity = -1 THEN 'REPURPOSING_CANDIDATE'
                                     WHEN dt.moa_polarity = 1 THEN 'ON_TARGET_SAFETY_RISK'
                                     ELSE 'AMBIGUOUS_MOA' END
                            WHEN (LOWER(COALESCE(bc.directionOnTrait, '')) LIKE '%risk%' OR bc.odds_ratio > 1.0 OR bc.beta > 0) THEN
                                CASE WHEN dt.moa_polarity = 1 THEN 'REPURPOSING_CANDIDATE'
                                     WHEN dt.moa_polarity = -1 THEN 'ON_TARGET_SAFETY_RISK'
                                     ELSE 'AMBIGUOUS_MOA' END
                            ELSE 'AMBIGUOUS_TRAIT_DIR'
                        END
                    ELSE 'NON_LOF_BURDEN'
                END AS predicted_clinical_role
            FROM burden_clean bc
            JOIN read_parquet('{drugs_pq}') dt ON bc.ensembl_gene_id = dt.ensembl_gene_id
        ),
        novelty_checked AS (
            SELECT
                dh.*,
                COALESCE((
                    SELECT STRING_AGG(DISTINCT ki.max_clinical_stage, ',')
                    FROM read_parquet('{ind_pq}') ki
                    WHERE ki.drug_chembl_id = dh.drug_chembl_id
                      AND (
                          ki.disease_id = dh.disease_id
                          OR list_contains(dh.dis_descendants, ki.disease_id)
                          OR list_contains(dh.dis_parents, ki.disease_id)
                      )
                ), 'NOVEL') AS known_clinical_status,
                EXISTS (
                    SELECT 1
                    FROM read_parquet('{warn_glob}') w
                    WHERE list_contains(COALESCE(w.chemblIds, []), dh.drug_chembl_id)
                      AND UPPER(COALESCE(w.warningType, '')) = 'WITHDRAWN'
                ) AS drug_withdrawn
            FROM drug_hits dh
        )
        SELECT
            ensembl_gene_id, gene_symbol, disease_id, disease_name,
            drug_chembl_id, drug_name, drug_type, action_type, moa_polarity,
            predicted_clinical_role, known_clinical_status, drug_withdrawn,
            burden_project, burden_cohort, ancestry, n_cases, odds_ratio, beta, p_value,
            directionOnTarget, directionOnTrait
        FROM novelty_checked
    """)

    con.execute(f"""
        COPY burden_screen
        TO '{AUDIT_DIR / "v1_04_rare_variant_burden_screen.parquet"}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    n_total_b = con.execute("SELECT COUNT(*) FROM burden_screen").fetchone()[0]
    n_novel_b = con.execute("SELECT COUNT(*) FROM burden_screen WHERE known_clinical_status = 'NOVEL'").fetchone()[0]
    print(f"  Total burden drug-disease hits (p < 1e-4): {n_total_b:,} | Strictly NOVEL (ontology-checked): {n_novel_b:,}")

    print("\n--- Top 25 NOVEL Rare-Variant LoF Repurposing & Safety Hits (Grouped by Gene x Disease) ---")
    top_novel_burden = con.execute("""
        SELECT
            gene_symbol,
            disease_name,
            predicted_clinical_role,
            MIN(p_value) AS min_p,
            ANY_VALUE(ROUND(COALESCE(odds_ratio, EXP(beta)), 3)) AS approx_or,
            MAX(n_cases) AS max_cases,
            COUNT(DISTINCT drug_name) AS n_drugs,
            STRING_AGG(DISTINCT drug_name, ', ' ORDER BY drug_name) AS sample_drugs,
            STRING_AGG(DISTINCT burden_cohort, ',') AS cohorts
        FROM burden_screen
        WHERE known_clinical_status = 'NOVEL'
          AND drug_withdrawn = FALSE
          AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE', 'ON_TARGET_SAFETY_RISK')
          AND p_value < 1e-5
        GROUP BY 1, 2, 3
        ORDER BY min_p ASC
        LIMIT 25
    """).fetchall()
    for r in top_novel_burden:
        print(
            f"  {r[0]:10s} | {r[1][:34]:34s} | {r[2]:21s} | p={r[3]:.2e} | OR={str(r[4]):5s} | "
            f"cases={str(r[5]):6s} | nDrugs={r[6]:2d} ({r[7][:40]})"
        )

    print("\n=== 4. Benchmarking Remote Colocalisation (1 S3 File) & Calibrating betaRatioSignAverage ===")
    inv = json.loads((AUDIT_DIR / "v1_02_s3_genetics_inventory.json").read_text())
    coloc_sample_url = f"{S3_BASE}/{inv['measured_folders']['colocalisation']['sample_key']}"

    con.execute("INSTALL httpfs; LOAD httpfs;")
    t_s3 = time.time()
    # Build lookup of our 1,042 druggable genes' QTL credible sets
    con.execute(f"""
        CREATE TEMP TABLE druggable_qtl_cs AS
        SELECT
            cs.id AS qtl_cs_id,
            s.geneId AS ensembl_gene_id,
            g.gene_symbol,
            s.studyType AS qtl_type,
            s.projectId AS qtl_project,
            s.biosampleFromSourceId AS tissue
        FROM read_parquet('{cs_glob}') cs
        JOIN read_parquet('{study_glob}') s ON cs.studyId = s.studyId
        JOIN read_parquet('{genes_pq}') g ON s.geneId = g.ensembl_gene_id
        WHERE s.studyType IN ('pqtl', 'eqtl', 'sceqtl', 'sqtl')
    """)
    n_qtl_cs = con.execute("SELECT COUNT(*) FROM druggable_qtl_cs").fetchone()[0]
    print(f"  Local druggable QTL credible sets indexed: {n_qtl_cs:,}")

    # Test 1 remote file scan speed + pull known control pairs (PCSK9, HMGCR, IL6R, NR3C2, TYK2)
    sample_hits = con.execute(f"""
        SELECT
            q.gene_symbol,
            q.qtl_type,
            q.tissue,
            s_gwas.traitFromSource,
            s_gwas.projectId,
            c.h4,
            c.h3,
            c.betaRatioSignAverage
        FROM read_parquet('{coloc_sample_url}') c
        JOIN druggable_qtl_cs q ON c.rightLocusId = q.qtl_cs_id
        JOIN read_parquet('{cs_glob}') cs_g ON c.leftLocusId = cs_g.id
        JOIN read_parquet('{study_glob}') s_gwas ON cs_g.studyId = s_gwas.studyId
        WHERE c.rightStudyType IN ('pqtl', 'eqtl', 'sceqtl', 'sqtl')
          AND c.h4 >= 0.80
          AND s_gwas.studyType = 'gwas'
        LIMIT 15
    """).fetchall()
    dt_s3 = time.time() - t_s3
    print(f"  1 remote colocalisation file scanned in {dt_s3:.1f}s (est. 200 files ~ {dt_s3*200/60:.1f} min sequential / ~{dt_s3*200/240:.1f} min 4-parallel)")
    print("  Sample high-H4 coloc rows from part 0 (checking betaRatioSignAverage):")
    for row in sample_hits[:10]:
        print(f"    {row[0]:10s} | {row[1]:6s} | {str(row[2])[:22]:22s} | {str(row[3])[:36]:36s} | H4={row[5]:.3f} | sign={row[7]}")

    out = {
        "n_clinical_diseases": n_clin,
        "tier2_resolved": tier2_resolved,
        "n_burden_hits_total": n_total_b,
        "n_burden_hits_novel": n_novel_b,
        "n_druggable_qtl_cs": n_qtl_cs,
        "remote_coloc_1file_sec": round(dt_s3, 2),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (AUDIT_DIR / "v1_04_clinical_atlas_summary.json").write_text(json.dumps(out, indent=2))
    print(f"\nSaved v1_04 summary ({out['elapsed_sec']}s)")


if __name__ == "__main__":
    main()
