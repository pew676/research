#!/usr/bin/env python3
"""
Phase 2B-finish (v1_05b):
  1. Reads cached data/atlas_coloc_hits_raw.parquet (345,658 rows — zero S3 re-download).
  2. Enforces STRICT CIS-WINDOW GATE (±500 kb around target gene) to purge trans-pQTL/trans-eQTL
     pleiotropy hubs (e.g., HLA/ABO/SH2B3), logging exact purge statistics.
  3. Re-verifies positive controls in strict cis.
  4. Deduplicates drug salt forms via parentId (from raw_ot/molecule), applies exact/subtype/parent
     novelty subtraction, and exports Tier 2 (Silent Killers) + Tier 1 (Pan-Atlas) leaderboards.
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


def main():
    t0 = time.time()
    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    raw_coloc_pq = str(DATA_DIR / "atlas_coloc_hits_raw.parquet")
    cis_coloc_pq = str(DATA_DIR / "atlas_coloc_hits_strict_cis.parquet")
    genes_pq = str(DATA_DIR / "druggable_cis_genes.parquet")
    drugs_pq = str(DATA_DIR / "approved_drug_targets.parquet")
    ind_pq = str(DATA_DIR / "known_indications.parquet")
    atlas_pq = str(CONFIG_DIR / "tier1_clinical_atlas_200.parquet")

    dis_glob = str(RAW_OT / "disease" / "*.parquet")
    mol_glob = str(RAW_OT / "molecule" / "*.parquet")
    warn_glob = str(RAW_OT / "drug_warning" / "*.parquet")

    tier2_map_dict = json.loads((CONFIG_DIR / "tier2_silent_killers.json").read_text())
    tier2_rows = [(slot, d) for slot, dids in tier2_map_dict.items() for d in dids]
    con.execute("CREATE TEMP TABLE tier2_map (tier2_slot VARCHAR, disease_id VARCHAR)")
    con.executemany("INSERT INTO tier2_map VALUES (?, ?)", tier2_rows)

    print("=== 1. Enforcing Strict ±500 kb Cis-Window Gate (Purging Trans-QTL Pleiotropy) ===")
    sample_vars = con.execute(
        f"SELECT DISTINCT qtl_lead_variant FROM read_parquet('{raw_coloc_pq}') WHERE qtl_lead_variant IS NOT NULL LIMIT 5"
    ).fetchall()
    print("  Sample qtl_lead_variant format:", [x[0] for x in sample_vars])

    con.execute(f"""
        COPY (
            SELECT
                r.*,
                g.chrom AS gene_chrom,
                g.gene_start,
                g.gene_end,
                REPLACE(split_part(r.qtl_lead_variant, '_', 1), 'chr', '') AS qtl_chrom,
                TRY_CAST(split_part(r.qtl_lead_variant, '_', 2) AS BIGINT) AS qtl_pos
            FROM read_parquet('{raw_coloc_pq}') r
            JOIN read_parquet('{genes_pq}') g ON r.ensembl_gene_id = g.ensembl_gene_id
            WHERE REPLACE(split_part(r.qtl_lead_variant, '_', 1), 'chr', '') = g.chrom
              AND TRY_CAST(split_part(r.qtl_lead_variant, '_', 2) AS BIGINT)
                  BETWEEN g.cis_start_500kb AND g.cis_end_500kb
        ) TO '{cis_coloc_pq}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    cis_audit = con.execute(f"""
        WITH raw_c AS (
            SELECT qtl_type, COUNT(*) AS n_raw FROM read_parquet('{raw_coloc_pq}') GROUP BY 1
        ),
        cis_c AS (
            SELECT qtl_type, COUNT(*) AS n_cis FROM read_parquet('{cis_coloc_pq}') GROUP BY 1
        )
        SELECT
            r.qtl_type,
            r.n_raw,
            COALESCE(c.n_cis, 0) AS n_cis,
            r.n_raw - COALESCE(c.n_cis, 0) AS n_trans_purged,
            ROUND(100.0 * (r.n_raw - COALESCE(c.n_cis, 0)) / r.n_raw, 1) AS pct_purged
        FROM raw_c r
        LEFT JOIN cis_c c ON r.qtl_type = c.qtl_type
        ORDER BY r.n_raw DESC
    """).fetchall()
    print("  Cis-Gate Audit by Modality:")
    for row in cis_audit:
        print(f"    {row[0]:8s} | raw={row[1]:7,} | strict_cis={row[2]:7,} | trans_purged={row[3]:7,} ({row[4]:5.1f}%)")

    print("\n=== 2. Re-Checking Positive Controls in STRICT CIS ===")
    ctrl_rows = con.execute(f"""
        SELECT
            gene_symbol, qtl_type, tissue_name, disease_name,
            ROUND(MAX(h4), 3) AS max_h4,
            ROUND(MEDIAN(beta_sign), 2) AS med_sign,
            COUNT(*) AS n_rows
        FROM read_parquet('{cis_coloc_pq}')
        WHERE gene_symbol IN ('PCSK9', 'HMGCR', 'IL6R', 'NR3C2', 'PDE8B', 'TYK2', 'IGF1R')
          AND qtl_type IN ('pqtl', 'eqtl')
          AND beta_sign IS NOT NULL
        GROUP BY 1, 2, 3, 4
        ORDER BY gene_symbol, max_h4 DESC
    """).fetchall()
    seen = set()
    for r in ctrl_rows:
        key = (r[0], r[1], r[3])
        if key not in seen and r[3].lower() in (
            'coronary artery disorder', 'myocardial infarction', 'hyperlipidemia',
            'type 2 diabetes mellitus', 'hypothyroidism', 'atrial fibrillation',
            'rheumatoid arthritis', 'psoriasis', 'ulcerative colitis', 'abdominal aortic aneurysm'
        ):
            seen.add(key)
            print(f"    {r[0]:8s} | {r[1]:5s} | {str(r[2])[:22]:22s} | {str(r[3])[:30]:30s} | H4={r[4]:.3f} | sign={r[5]:+.2f} (n={r[6]})")

    print("\n=== 3. Building Parent-Drug Deduplicated, Overlap-Audited, Ontology-Novel Cis Atlas ===")
    con.execute(f"""
        CREATE TEMP TABLE combined_diseases AS
        SELECT DISTINCT
            d.id AS disease_id,
            d.name AS disease_name,
            t2.tier2_slot,
            (t2.tier2_slot IS NOT NULL) AS is_tier2,
            COALESCE(d.parents, []) AS parents,
            COALESCE(d.descendants, []) AS descendants
        FROM read_parquet('{dis_glob}') d
        LEFT JOIN tier2_map t2 ON d.id = t2.disease_id
        WHERE t2.tier2_slot IS NOT NULL
           OR d.id IN (SELECT disease_id FROM read_parquet('{atlas_pq}'))
    """)

    con.execute(f"""
        CREATE TEMP TABLE parent_drugs AS
        WITH mol_parent AS (
            SELECT id AS drug_chembl_id, COALESCE(parentId, id) AS parent_chembl_id
            FROM read_parquet('{mol_glob}')
        ),
        parent_names AS (
            SELECT id AS parent_chembl_id, UPPER(TRIM(name)) AS parent_drug_name, drugType AS parent_drug_type
            FROM read_parquet('{mol_glob}')
        ),
        withdrawn_flags AS (
            SELECT DISTINCT UNNEST(chemblIds) AS chembl_id
            FROM read_parquet('{warn_glob}')
            WHERE UPPER(COALESCE(warningType, '')) = 'WITHDRAWN'
        ),
        bbw_flags AS (
            SELECT DISTINCT UNNEST(chemblIds) AS chembl_id
            FROM read_parquet('{warn_glob}')
            WHERE UPPER(COALESCE(warningType, '')) LIKE '%BLACK BOX%'
        )
        SELECT DISTINCT
            mp.parent_chembl_id,
            COALESCE(pn.parent_drug_name, dt.drug_name) AS parent_drug_name,
            COALESCE(pn.parent_drug_type, dt.drug_type) AS drug_type,
            dt.ensembl_gene_id,
            dt.gene_symbol,
            dt.action_type,
            dt.moa_polarity,
            (wf.chembl_id IS NOT NULL) AS is_withdrawn,
            (bf.chembl_id IS NOT NULL) AS has_black_box
        FROM read_parquet('{drugs_pq}') dt
        JOIN mol_parent mp ON dt.drug_chembl_id = mp.drug_chembl_id
        LEFT JOIN parent_names pn ON mp.parent_chembl_id = pn.parent_chembl_id
        LEFT JOIN withdrawn_flags wf ON mp.parent_chembl_id = wf.chembl_id
        LEFT JOIN bbw_flags bf ON mp.parent_chembl_id = bf.chembl_id
    """)

    # Fast pre-expanded ontology map (exact disease, subtypes/descendants, or direct parent)
    con.execute(f"""
        CREATE TEMP TABLE known_drug_disease_status AS
        WITH mol_parent AS (
            SELECT id AS drug_chembl_id, COALESCE(parentId, id) AS parent_chembl_id
            FROM read_parquet('{mol_glob}')
        ),
        parent_ind AS (
            SELECT DISTINCT mp.parent_chembl_id, ki.disease_id, ki.max_clinical_stage
            FROM read_parquet('{ind_pq}') ki
            JOIN mol_parent mp ON ki.drug_chembl_id = mp.drug_chembl_id
        ),
        dis_rel AS (
            SELECT disease_id, disease_id AS rel_id FROM combined_diseases
            UNION
            SELECT disease_id, UNNEST(descendants) AS rel_id FROM combined_diseases WHERE len(descendants) > 0
            UNION
            SELECT disease_id, UNNEST(parents) AS rel_id FROM combined_diseases WHERE len(parents) > 0
        )
        SELECT
            pi.parent_chembl_id,
            dr.disease_id,
            STRING_AGG(DISTINCT pi.max_clinical_stage, ',' ORDER BY pi.max_clinical_stage) AS known_clinical_status
        FROM parent_ind pi
        JOIN dis_rel dr ON pi.disease_id = dr.rel_id
        GROUP BY 1, 2
    """)

    con.execute(f"""
        CREATE TEMP TABLE gene_disease_coloc AS
        SELECT
            ensembl_gene_id,
            gene_symbol,
            disease_id,
            disease_name,
            ANY_VALUE(tier2_slot) AS tier2_slot,
            BOOL_OR(is_tier2) AS is_tier2,
            MAX(h4) AS max_h4_any,
            MAX(CASE WHEN qtl_type = 'pqtl' THEN h4 ELSE 0 END) AS max_h4_pqtl,
            MAX(CASE WHEN qtl_type = 'eqtl' THEN h4 ELSE 0 END) AS max_h4_eqtl,
            MAX(CASE WHEN qtl_type = 'sceqtl' THEN h4 ELSE 0 END) AS max_h4_sceqtl,
            MAX(CASE WHEN qtl_type = 'sqtl' THEN h4 ELSE 0 END) AS max_h4_sqtl,
            COUNT(DISTINCT CASE WHEN h4 >= 0.80 THEN qtl_type END) AS n_modalities_h4_80,
            COUNT(DISTINCT CASE WHEN h4 >= 0.80 AND has_finngen THEN gwas_study_id END) AS n_fg_studies_h4_80,
            COUNT(DISTINCT CASE WHEN h4 >= 0.80 AND NOT has_finngen THEN gwas_study_id END) AS n_nonfg_studies_h4_80,
            COUNT(DISTINCT CASE WHEN h4 >= 0.80 AND has_mvp AND NOT has_finngen THEN gwas_study_id END) AS n_mvp_indep_h4_80,
            COUNT(DISTINCT CASE WHEN h4 >= 0.80 AND has_ukb AND NOT has_finngen THEN gwas_study_id END) AS n_ukb_indep_h4_80,
            COUNT(DISTINCT CASE WHEN h4 >= 0.80 AND has_bbj AND NOT has_finngen THEN gwas_study_id END) AS n_bbj_indep_h4_80,
            MAX(n_cases) AS max_gwas_cases,
            AVG(CASE WHEN qtl_type = 'pqtl' AND h4 >= 0.80 AND beta_sign IS NOT NULL THEN beta_sign END) AS pqtl_mean_sign,
            AVG(CASE WHEN qtl_type IN ('eqtl', 'sceqtl') AND h4 >= 0.80 AND beta_sign IS NOT NULL THEN beta_sign END) AS eqtl_mean_sign,
            COUNT(DISTINCT CASE WHEN qtl_type IN ('pqtl', 'eqtl', 'sceqtl') AND h4 >= 0.80 AND beta_sign IS NOT NULL THEN tissue_name END) AS n_dir_tissues_h4_80,
            STRING_AGG(DISTINCT CASE WHEN h4 >= 0.80 THEN qtl_type || ':' || tissue_name END, '; ') AS top_tissues_h4_80
        FROM read_parquet('{cis_coloc_pq}')
        GROUP BY 1, 2, 3, 4
    """)

    summary_pq = AUDIT_DIR / "v1_05_atlas_gene_disease_summary.parquet"
    con.execute(f"""
        COPY (
            WITH scored AS (
                SELECT
                    gd.*,
                    COALESCE(gd.pqtl_mean_sign, gd.eqtl_mean_sign) AS primary_expr_sign,
                    CASE
                        WHEN gd.pqtl_mean_sign IS NOT NULL AND gd.eqtl_mean_sign IS NOT NULL
                             AND SIGN(gd.pqtl_mean_sign) != SIGN(gd.eqtl_mean_sign)
                             AND ABS(gd.pqtl_mean_sign) >= 0.5 AND ABS(gd.eqtl_mean_sign) >= 0.5
                        THEN 'DISCORDANT_PQTL_EQTL'
                        WHEN COALESCE(gd.pqtl_mean_sign, gd.eqtl_mean_sign) >= 0.6 THEN 'HIGHER_EXPR_INCREASES_RISK'
                        WHEN COALESCE(gd.pqtl_mean_sign, gd.eqtl_mean_sign) <= -0.6 THEN 'HIGHER_EXPR_PROTECTS'
                        WHEN gd.max_h4_sqtl >= 0.80 AND COALESCE(gd.pqtl_mean_sign, gd.eqtl_mean_sign) IS NULL THEN 'SQTL_ONLY_UNDIRECTIONAL'
                        ELSE 'MIXED_OR_AMBIGUOUS_SIGN'
                    END AS genetic_direction,
                    CASE
                        WHEN gd.n_fg_studies_h4_80 >= 1 AND gd.n_nonfg_studies_h4_80 >= 1 THEN 'REPLICATED_FG_PLUS_NONFG'
                        WHEN (gd.n_mvp_indep_h4_80 >= 1 AND gd.n_ukb_indep_h4_80 >= 1)
                          OR gd.n_nonfg_studies_h4_80 >= 2 THEN 'REPLICATED_MULTI_NONFG'
                        WHEN gd.n_nonfg_studies_h4_80 = 1 THEN 'SINGLE_NONFG_COHORT'
                        WHEN gd.n_fg_studies_h4_80 >= 1 THEN 'FINNGEN_ONLY'
                        ELSE 'SUBTHRESHOLD_H4_70_80'
                    END AS replication_tier
                FROM gene_disease_coloc gd
            )
            SELECT
                s.*,
                pd.parent_chembl_id,
                pd.parent_drug_name,
                pd.drug_type,
                pd.action_type,
                pd.moa_polarity,
                pd.is_withdrawn,
                pd.has_black_box,
                CASE
                    WHEN s.genetic_direction = 'HIGHER_EXPR_INCREASES_RISK' AND pd.moa_polarity = -1 THEN 'REPURPOSING_CANDIDATE'
                    WHEN s.genetic_direction = 'HIGHER_EXPR_PROTECTS' AND pd.moa_polarity = 1 THEN 'REPURPOSING_CANDIDATE'
                    WHEN s.genetic_direction = 'HIGHER_EXPR_INCREASES_RISK' AND pd.moa_polarity = 1 THEN 'ON_TARGET_SAFETY_RISK'
                    WHEN s.genetic_direction = 'HIGHER_EXPR_PROTECTS' AND pd.moa_polarity = -1 THEN 'ON_TARGET_SAFETY_RISK'
                    ELSE 'NON_DIRECTIONAL_OR_AMBIGUOUS'
                END AS predicted_clinical_role,
                COALESCE(kd.known_clinical_status, 'NOVEL') AS known_clinical_status
            FROM scored s
            JOIN parent_drugs pd ON s.ensembl_gene_id = pd.ensembl_gene_id
            LEFT JOIN known_drug_disease_status kd
              ON kd.parent_chembl_id = pd.parent_chembl_id AND kd.disease_id = s.disease_id
        ) TO '{summary_pq}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    t2_csv = AUDIT_DIR / "v1_05_tier2_silent_killers_novel.csv"
    t1_csv = AUDIT_DIR / "v1_05_tier1_atlas_top_novel.csv"

    con.execute(f"""
        COPY (
            SELECT
                tier2_slot, gene_symbol, disease_id, disease_name,
                predicted_clinical_role, replication_tier, genetic_direction,
                ROUND(max_h4_any, 3) AS max_h4,
                ROUND(max_h4_pqtl, 3) AS h4_pqtl,
                ROUND(max_h4_eqtl, 3) AS h4_eqtl,
                ROUND(max_h4_sceqtl, 3) AS h4_sceqtl,
                ROUND(max_h4_sqtl, 3) AS h4_sqtl,
                n_fg_studies_h4_80 AS n_fg,
                n_nonfg_studies_h4_80 AS n_nonfg,
                n_mvp_indep_h4_80 AS n_mvp,
                n_ukb_indep_h4_80 AS n_ukb,
                n_bbj_indep_h4_80 AS n_bbj,
                max_gwas_cases,
                COUNT(DISTINCT parent_chembl_id) AS n_novel_drugs,
                STRING_AGG(DISTINCT parent_drug_name, '; ' ORDER BY parent_drug_name) AS novel_approved_drugs,
                ANY_VALUE(action_type) AS sample_action,
                ANY_VALUE(SUBSTRING(top_tissues_h4_80, 1, 180)) AS top_tissues
            FROM read_parquet('{summary_pq}')
            WHERE is_tier2 = TRUE
              AND known_clinical_status = 'NOVEL'
              AND is_withdrawn = FALSE
              AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE', 'ON_TARGET_SAFETY_RISK')
              AND max_h4_any >= 0.80
              AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG', 'REPLICATED_MULTI_NONFG')
            GROUP BY 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18
            ORDER BY (CASE WHEN MAX(max_h4_pqtl) >= 0.80 THEN 1 ELSE 0 END) DESC,
                     (CASE WHEN MAX(n_fg_studies_h4_80) > 0 AND MAX(n_nonfg_studies_h4_80) > 0 THEN 1 ELSE 0 END) DESC,
                     max_h4 DESC
        ) TO '{t2_csv}' (HEADER, DELIMITER ',')
    """)

    con.execute(f"""
        COPY (
            SELECT
                gene_symbol, disease_id, disease_name, is_tier2,
                predicted_clinical_role, replication_tier, genetic_direction,
                ROUND(max_h4_any, 3) AS max_h4,
                ROUND(max_h4_pqtl, 3) AS h4_pqtl,
                ROUND(max_h4_eqtl, 3) AS h4_eqtl,
                ROUND(max_h4_sceqtl, 3) AS h4_sceqtl,
                n_fg_studies_h4_80 AS n_fg,
                n_nonfg_studies_h4_80 AS n_nonfg,
                max_gwas_cases,
                COUNT(DISTINCT parent_chembl_id) AS n_novel_drugs,
                STRING_AGG(DISTINCT parent_drug_name, '; ' ORDER BY parent_drug_name) AS novel_approved_drugs,
                ANY_VALUE(SUBSTRING(top_tissues_h4_80, 1, 140)) AS top_tissues
            FROM read_parquet('{summary_pq}')
            WHERE known_clinical_status = 'NOVEL'
              AND is_withdrawn = FALSE
              AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE', 'ON_TARGET_SAFETY_RISK')
              AND max_h4_any >= 0.85
              AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG', 'REPLICATED_MULTI_NONFG')
            GROUP BY 1,2,3,4,5,6,7,8,9,10,11,12,13,14
            ORDER BY (CASE WHEN MAX(max_h4_pqtl) >= 0.80 THEN 1 ELSE 0 END) DESC,
                     max_h4 DESC
        ) TO '{t1_csv}' (HEADER, DELIMITER ',')
    """)

    print("\n=== 4. TIER 2 (SILENT KILLERS) TOP 25 REPLICATED CIS NOVEL REPURPOSING CANDIDATES ===")
    for r in con.execute(f"""
        SELECT tier2_slot, gene_symbol, max_h4, h4_pqtl, h4_eqtl, h4_sceqtl,
               n_fg, n_nonfg, n_novel_drugs, novel_approved_drugs
        FROM read_csv_auto('{t2_csv}')
        WHERE predicted_clinical_role = 'REPURPOSING_CANDIDATE'
        LIMIT 25
    """).fetchall():
        print(
            f"  {r[0]:22s} | {r[1]:8s} | H4={r[2]:.3f} (p={r[3]:.2f},e={r[4]:.2f},sc={r[5]:.2f}) | "
            f"FG={r[6]:2d},nonFG={r[7]:2d} | [{r[8]:2d}] {str(r[9])[:42]}"
        )

    print("\n=== 5. TIER 2 (SILENT KILLERS) TOP 20 REPLICATED CIS NOVEL ON-TARGET SAFETY RISKS ===")
    for r in con.execute(f"""
        SELECT tier2_slot, gene_symbol, max_h4, h4_pqtl, h4_eqtl, h4_sceqtl,
               n_fg, n_nonfg, n_novel_drugs, novel_approved_drugs
        FROM read_csv_auto('{t2_csv}')
        WHERE predicted_clinical_role = 'ON_TARGET_SAFETY_RISK'
        LIMIT 20
    """).fetchall():
        print(
            f"  {r[0]:22s} | {r[1]:8s} | H4={r[2]:.3f} (p={r[3]:.2f},e={r[4]:.2f},sc={r[5]:.2f}) | "
            f"FG={r[6]:2d},nonFG={r[7]:2d} | [{r[8]:2d}] {str(r[9])[:42]}"
        )

    print("\n=== 6. TIER 1 PAN-ATLAS (NON-TIER2) TOP 20 pQTL-SUPPORTED NOVEL SURPRISES ===")
    for r in con.execute(f"""
        SELECT disease_name, gene_symbol, predicted_clinical_role, max_h4, h4_pqtl, h4_eqtl,
               n_fg, n_nonfg, novel_approved_drugs
        FROM read_csv_auto('{t1_csv}')
        WHERE is_tier2 = FALSE AND h4_pqtl >= 0.80
        LIMIT 20
    """).fetchall():
        tag = "REPURP" if r[2] == "REPURPOSING_CANDIDATE" else "SAFETY"
        print(
            f"  {str(r[0])[:28]:28s} | {r[1]:8s} | {tag:6s} | pH4={r[4]:.3f},eH4={r[5]:.2f} | "
            f"FG={r[6]:2d},nonFG={r[7]:2d} | {str(r[8])[:36]}"
        )

    manifest = {
        "n_raw_coloc_rows": con.execute(f"SELECT COUNT(*) FROM read_parquet('{raw_coloc_pq}')").fetchone()[0],
        "n_strict_cis_coloc_rows": con.execute(f"SELECT COUNT(*) FROM read_parquet('{cis_coloc_pq}')").fetchone()[0],
        "cis_gate_by_modality": [
            {"qtl_type": x[0], "raw": x[1], "cis": x[2], "trans_purged": x[3], "pct_purged": x[4]}
            for x in cis_audit
        ],
        "n_unique_cis_gene_disease_pairs": con.execute(
            f"SELECT COUNT(DISTINCT ensembl_gene_id || '_' || disease_id) FROM read_parquet('{summary_pq}')"
        ).fetchone()[0],
        "n_unique_cis_genes_hit": con.execute(
            f"SELECT COUNT(DISTINCT ensembl_gene_id) FROM read_parquet('{summary_pq}')"
        ).fetchone()[0],
        "n_unique_cis_diseases_hit": con.execute(
            f"SELECT COUNT(DISTINCT disease_id) FROM read_parquet('{summary_pq}')"
        ).fetchone()[0],
        "n_tier2_replicated_novel_pairs": con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{t2_csv}')").fetchone()[0],
        "n_tier1_replicated_novel_pairs": con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{t1_csv}')").fetchone()[0],
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (AUDIT_DIR / "v1_05_atlas_manifest.json").write_text(json.dumps(manifest, indent=2))
    print("\n=== STRICT CIS ATLAS MANIFEST ===")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
