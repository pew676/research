#!/usr/bin/env python3
"""
Phase 3A (v1_06): Local Forensic Triage & L2G Causal-Dominance Audit
Zero downloads — runs entirely on cached Open Targets 26.12 Parquet tables.

Applies four automated audit gates on top of v1_05b strict-cis colocalizations:
  1. Open Targets L2G Dominance Gate: attaches each target's L2G score and the #1 competing
     gene at the exact GWAS credible set (catches chr15q25 smoking/PSMA4 and crowded loci).
  2. pQTL vs. eQTL / sc-eQTL Polarity Discordance Audit: flags soluble-receptor shedding
     inversions (e.g., IL6R) and tissue-sign conflicts (e.g., PDE5A, GHR).
  3. Cross-Specialty Novelty Classification & Tier-2 Slot Deduplication: distinguishes
     CROSS_SPECIALTY_NOVEL from SAME_THERAPEUTIC_AREA (e.g., PCSK9->CAD, F2->VTE).
  4. Non-Pathological Trait Purge (removes hair color, etc.) & Local OpenTargets FAERS LLR
     pre-check for surviving hits.

Outputs:
  - results/v1_audit/v1_06_audited_atlas.parquet         (clean Tier 1 + Tier 2 master table)
  - results/v1_audit/v1_06_tier2_gold_shortlist.csv      (deduplicated L2G-verified Tier 2)
  - results/v1_audit/v1_06_tier1_clean_atlas.csv         (clean Tier 1 for GitHub Pages portal)
  - results/v1_audit/v1_06_triage_manifest.json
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

# Non-pathological physical/behavioral traits to purge from clinical Atlas
NON_DISEASE_PATTERNS = [
    "%hair color%", "%eye color%", "%skin pigmentation%", "%tanning%",
    "%sunburn%", "%chronotype%", "%handedness%", "%balding%", "%baldness%",
    "%freckl%", "%facial morphology%", "%body shape%", "%educational%",
    "%intelligence%", "%risk-taking%", "%smoking initiation%", "%cigarettes%",
    "%coffee consumption%", "%tea consumption%", "%sleep duration%", "%morning person%",
]

# Key standout genes from v1_05b to print a dedicated forensic diagnostic table for
SPOTLIGHT_GENES = [
    "ACE", "MME", "AGTR1", "GHR", "IGF1R", "PDE5A", "GUCY1A1",
    "IL6R", "EDNRA", "TGFB1", "EGFR", "ERBB2", "PCSK9",
    "PSMA4", "CHRNA3", "NR3C1", "ESR2", "FGFR4", "FLT3", "PKLR", "FYN", "BLK",
]


def main():
    t0 = time.time()
    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    cis_pq = str(DATA_DIR / "atlas_coloc_hits_strict_cis.parquet")
    sum_pq = str(AUDIT_DIR / "v1_05_atlas_gene_disease_summary.parquet")
    ind_pq = str(DATA_DIR / "known_indications.parquet")
    cs_glob = str(RAW_OT / "credible_set" / "*.parquet")
    ev_gwas_glob = str(RAW_OT / "evidence_gwas_credible_sets" / "*.parquet")
    dis_glob = str(RAW_OT / "disease" / "*.parquet")
    mol_glob = str(RAW_OT / "molecule" / "*.parquet")
    tgt_glob = str(RAW_OT / "target" / "*.parquet")
    pv_glob = str(RAW_OT / "pharmacovigilance" / "*.parquet")

    print("=== 1. Computing Exact Open Targets L2G Dominance & Locus Crowding per (Gene x Disease) ===")
    # Map each strict-cis coloc row back to its GWAS studyLocusId (credible_set.id)
    con.execute(f"""
        CREATE TEMP TABLE cis_with_cs AS
        SELECT DISTINCT
            c.ensembl_gene_id,
            c.gene_symbol,
            c.disease_id,
            c.gwas_study_id,
            c.gwas_lead_variant,
            cs.id AS gwas_cs_id,
            c.qtl_type,
            c.tissue_name,
            c.h4,
            c.beta_sign
        FROM read_parquet('{cis_pq}') c
        JOIN read_parquet('{cs_glob}') cs
          ON c.gwas_study_id = cs.studyId
         AND c.gwas_lead_variant = cs.leadVariantId
        WHERE c.h4 >= 0.80
    """)

    # Pull all L2G predictions for ONLY the GWAS credible sets hit by our cis-coloc atlas
    con.execute(f"""
        CREATE TEMP TABLE cs_l2g_all AS
        WITH hit_cs AS (SELECT DISTINCT gwas_cs_id FROM cis_with_cs),
        raw_l2g AS (
            SELECT
                e.studyLocusId AS gwas_cs_id,
                e.targetId AS l2g_gene_id,
                MAX(COALESCE(e.resourceScore, e.score, 0.0)) AS l2g_score
            FROM read_parquet('{ev_gwas_glob}') e
            JOIN hit_cs h ON e.studyLocusId = h.gwas_cs_id
            GROUP BY 1, 2
        )
        SELECT
            r.gwas_cs_id,
            r.l2g_gene_id,
            COALESCE(t.approvedSymbol, r.l2g_gene_id) AS l2g_gene_symbol,
            r.l2g_score
        FROM raw_l2g r
        LEFT JOIN read_parquet('{tgt_glob}') t ON r.l2g_gene_id = t.id
    """)

    # For each GWAS credible set, find #1 L2G gene and how many druggable genes cis-colocalized there
    con.execute("""
        CREATE TEMP TABLE cs_top_l2g AS
        SELECT
            gwas_cs_id,
            ARG_MAX(l2g_gene_id, l2g_score) AS top_l2g_gene_id,
            ARG_MAX(l2g_gene_symbol, l2g_score) AS top_l2g_symbol,
            MAX(l2g_score) AS top_l2g_score,
            COUNT(DISTINCT CASE WHEN l2g_score >= 0.20 THEN l2g_gene_id END) AS n_l2g_candidates_gt20
        FROM cs_l2g_all
        GROUP BY 1
    """)

    con.execute("""
        CREATE TEMP TABLE cs_cis_crowding AS
        SELECT gwas_cs_id, COUNT(DISTINCT ensembl_gene_id) AS n_druggable_genes_same_cs
        FROM cis_with_cs
        GROUP BY 1
    """)

    # Aggregate L2G & modality polarity per (ensembl_gene_id, disease_id)
    con.execute("""
        CREATE TEMP TABLE gene_disease_l2g_audit AS
        WITH per_cs AS (
            SELECT DISTINCT
                c.ensembl_gene_id,
                c.gene_symbol,
                c.disease_id,
                c.gwas_cs_id,
                COALESCE(my_l2g.l2g_score, 0.0) AS target_l2g_score,
                top_l2g.top_l2g_gene_id,
                top_l2g.top_l2g_symbol,
                COALESCE(top_l2g.top_l2g_score, 0.0) AS top_l2g_score,
                COALESCE(top_l2g.n_l2g_candidates_gt20, 0) AS n_l2g_candidates_gt20,
                crowd.n_druggable_genes_same_cs,
                (top_l2g.top_l2g_gene_id = c.ensembl_gene_id) AS is_top_l2g_gene
            FROM cis_with_cs c
            LEFT JOIN cs_l2g_all my_l2g
              ON c.gwas_cs_id = my_l2g.gwas_cs_id AND c.ensembl_gene_id = my_l2g.l2g_gene_id
            LEFT JOIN cs_top_l2g top_l2g
              ON c.gwas_cs_id = top_l2g.gwas_cs_id
            LEFT JOIN cs_cis_crowding crowd
              ON c.gwas_cs_id = crowd.gwas_cs_id
        ),
        sign_detail AS (
            SELECT
                ensembl_gene_id,
                disease_id,
                ROUND(AVG(CASE WHEN qtl_type = 'pqtl' AND beta_sign IS NOT NULL THEN beta_sign END), 2) AS pqtl_sign,
                COUNT(CASE WHEN qtl_type = 'pqtl' AND beta_sign IS NOT NULL THEN 1 END) AS n_pqtl_signed,
                ROUND(AVG(CASE WHEN qtl_type = 'eqtl' AND beta_sign IS NOT NULL THEN beta_sign END), 2) AS eqtl_sign,
                COUNT(CASE WHEN qtl_type = 'eqtl' AND beta_sign IS NOT NULL THEN 1 END) AS n_eqtl_signed,
                ROUND(AVG(CASE WHEN qtl_type = 'sceqtl' AND beta_sign IS NOT NULL THEN beta_sign END), 2) AS sceqtl_sign,
                COUNT(CASE WHEN qtl_type = 'sceqtl' AND beta_sign IS NOT NULL THEN 1 END) AS n_sceqtl_signed
            FROM cis_with_cs
            GROUP BY 1, 2
        )
        SELECT
            p.ensembl_gene_id,
            p.disease_id,
            ROUND(MAX(p.target_l2g_score), 3) AS max_target_l2g,
            BOOL_OR(p.is_top_l2g_gene) AS ever_top_l2g_gene,
            ROUND(AVG(CASE WHEN p.is_top_l2g_gene THEN 1.0 ELSE 0.0 END), 2) AS frac_cs_top_l2g,
            ARG_MAX(p.top_l2g_symbol, p.top_l2g_score) AS dominant_locus_gene,
            ROUND(MAX(p.top_l2g_score), 3) AS dominant_locus_l2g,
            MIN(p.n_druggable_genes_same_cs) AS min_druggable_genes_at_cs,
            MAX(p.n_druggable_genes_same_cs) AS max_druggable_genes_at_cs,
            s.pqtl_sign,
            s.n_pqtl_signed,
            s.eqtl_sign,
            s.n_eqtl_signed,
            s.sceqtl_sign,
            s.n_sceqtl_signed,
            CASE
                WHEN s.pqtl_sign IS NOT NULL AND s.eqtl_sign IS NOT NULL
                     AND SIGN(s.pqtl_sign) != SIGN(s.eqtl_sign)
                     AND ABS(s.pqtl_sign) >= 0.4 AND ABS(s.eqtl_sign) >= 0.4
                THEN 'PQTL_EQTL_SIGN_CONFLICT'
                WHEN s.pqtl_sign IS NOT NULL AND s.eqtl_sign IS NOT NULL
                     AND SIGN(s.pqtl_sign) = SIGN(s.eqtl_sign)
                     AND ABS(s.pqtl_sign) >= 0.6 AND ABS(s.eqtl_sign) >= 0.6
                THEN 'CONCORDANT_PQTL_AND_EQTL'
                WHEN s.pqtl_sign IS NOT NULL AND s.eqtl_sign IS NULL THEN 'PQTL_ONLY_CHECK_SHEDDING'
                WHEN s.eqtl_sign IS NOT NULL AND s.pqtl_sign IS NULL THEN 'EQTL_ONLY'
                ELSE 'WEAK_OR_MIXED_SIGN'
            END AS polarity_audit_flag
        FROM per_cs p
        LEFT JOIN sign_detail s
          ON p.ensembl_gene_id = s.ensembl_gene_id AND p.disease_id = s.disease_id
        GROUP BY p.ensembl_gene_id, p.disease_id, s.pqtl_sign, s.n_pqtl_signed,
                 s.eqtl_sign, s.n_eqtl_signed, s.sceqtl_sign, s.n_sceqtl_signed
    """)

    print("=== 2. Computing Cross-Specialty Therapeutic-Area Novelty & Local OpenTargets FAERS LLR ===")
    # Map each drug to all therapeuticAreas of its APPROVED indications
    con.execute(f"""
        CREATE TEMP TABLE drug_approved_tas AS
        WITH mol_parent AS (
            SELECT id AS drug_chembl_id, COALESCE(parentId, id) AS parent_chembl_id
            FROM read_parquet('{mol_glob}')
        )
        SELECT DISTINCT
            mp.parent_chembl_id,
            UNNEST(COALESCE(d.therapeuticAreas, [])) AS ta_id
        FROM read_parquet('{ind_pq}') ki
        JOIN mol_parent mp ON ki.drug_chembl_id = mp.drug_chembl_id
        JOIN read_parquet('{dis_glob}') d ON ki.disease_id = d.id
        WHERE ki.max_clinical_stage = 'APPROVAL'
    """)

    con.execute(f"""
        CREATE TEMP TABLE disease_tas AS
        SELECT id AS disease_id, COALESCE(therapeuticAreas, []) AS dis_tas
        FROM read_parquet('{dis_glob}')
    """)

    # Pre-aggregate top significant OpenTargets FAERS events per parent drug (llr > critval)
    con.execute(f"""
        CREATE TEMP TABLE drug_faers_top AS
        WITH mol_parent AS (
            SELECT id AS drug_chembl_id, COALESCE(parentId, id) AS parent_chembl_id
            FROM read_parquet('{mol_glob}')
        ),
        sig_pv AS (
            SELECT
                mp.parent_chembl_id,
                pv.event,
                MAX(pv.count) AS max_cnt,
                MAX(pv.llr) AS max_llr
            FROM read_parquet('{pv_glob}') pv
            JOIN mol_parent mp ON pv.chembl_id = mp.drug_chembl_id
            WHERE pv.llr > pv.critval AND pv.count >= 10
            GROUP BY 1, 2
        ),
        ranked AS (
            SELECT *, ROW_NUMBER() OVER (PARTITION BY parent_chembl_id ORDER BY max_llr DESC) AS rn
            FROM sig_pv
        )
        SELECT
            parent_chembl_id,
            COUNT(*) AS n_sig_faers_events,
            STRING_AGG(event || '(' || CAST(max_cnt AS VARCHAR) || ')', '; ' ORDER BY max_llr DESC)
                FILTER (WHERE rn <= 5) AS top5_faers_events
        FROM ranked
        GROUP BY 1
    """)

    non_dis_cond = " AND ".join(f"LOWER(s.disease_name) NOT LIKE '{pat}'" for pat in NON_DISEASE_PATTERNS)

    audited_pq = AUDIT_DIR / "v1_06_audited_atlas.parquet"
    con.execute(f"""
        COPY (
            SELECT
                s.*,
                COALESCE(l.max_target_l2g, 0.0) AS max_target_l2g,
                COALESCE(l.ever_top_l2g_gene, FALSE) AS ever_top_l2g_gene,
                COALESCE(l.frac_cs_top_l2g, 0.0) AS frac_cs_top_l2g,
                l.dominant_locus_gene,
                COALESCE(l.dominant_locus_l2g, 0.0) AS dominant_locus_l2g,
                COALESCE(l.min_druggable_genes_at_cs, 99) AS min_druggable_genes_at_cs,
                l.pqtl_sign,
                l.n_pqtl_signed,
                l.eqtl_sign,
                l.n_eqtl_signed,
                l.sceqtl_sign,
                l.n_sceqtl_signed,
                COALESCE(l.polarity_audit_flag, 'NO_H4_80_SIGN') AS polarity_audit_flag,
                -- L2G Causal Verdict
                CASE
                    WHEN COALESCE(l.ever_top_l2g_gene, FALSE) = TRUE AND COALESCE(l.max_target_l2g, 0.0) >= 0.50
                    THEN 'L2G_DOMINANT_STRONG'
                    WHEN COALESCE(l.ever_top_l2g_gene, FALSE) = TRUE AND COALESCE(l.max_target_l2g, 0.0) >= 0.25
                    THEN 'L2G_DOMINANT_MODERATE'
                    WHEN COALESCE(l.max_target_l2g, 0.0) >= 0.25
                    THEN 'L2G_SECONDARY_CANDIDATE'
                    ELSE 'L2G_LIKELY_BYSTANDER'
                END AS l2g_verdict,
                -- Cross-specialty novelty vs same-therapeutic-area sibling
                CASE
                    WHEN s.known_clinical_status != 'NOVEL' THEN 'KNOWN_' || s.known_clinical_status
                    WHEN EXISTS (
                        SELECT 1
                        FROM drug_approved_tas dat
                        JOIN disease_tas dt ON dt.disease_id = s.disease_id
                        WHERE dat.parent_chembl_id = s.parent_chembl_id
                          AND list_contains(dt.dis_tas, dat.ta_id)
                    ) THEN 'NOVEL_SAME_SPECIALTY'
                    ELSE 'CROSS_SPECIALTY_NOVEL'
                END AS specialty_novelty_tier,
                COALESCE(pv.n_sig_faers_events, 0) AS n_sig_faers_events,
                pv.top5_faers_events
            FROM read_parquet('{sum_pq}') s
            LEFT JOIN gene_disease_l2g_audit l
              ON s.ensembl_gene_id = l.ensembl_gene_id AND s.disease_id = l.disease_id
            LEFT JOIN drug_faers_top pv
              ON s.parent_chembl_id = pv.parent_chembl_id
            WHERE {non_dis_cond}
        ) TO '{audited_pq}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    print("\n=== 3. FORENSIC SPOTLIGHT AUDIT (L2G Dominance & pQTL-vs-eQTL Polarity on Key Leads) ===")
    spot_sql = ", ".join(f"'{g}'" for g in SPOTLIGHT_GENES)
    spot_rows = con.execute(f"""
        SELECT
            gene_symbol,
            COALESCE(tier2_slot, disease_name) AS pheno,
            predicted_clinical_role,
            l2g_verdict,
            MAX(max_target_l2g) AS tgt_l2g,
            ANY_VALUE(dominant_locus_gene) AS top_gene,
            MAX(dominant_locus_l2g) AS top_l2g,
            ANY_VALUE(pqtl_sign) AS p_sgn,
            ANY_VALUE(eqtl_sign) AS e_sgn,
            ANY_VALUE(sceqtl_sign) AS sc_sgn,
            ANY_VALUE(polarity_audit_flag) AS pol_flag,
            ANY_VALUE(specialty_novelty_tier) AS nov_tier,
            MAX(n_fg_studies_h4_80) AS fg,
            MAX(n_nonfg_studies_h4_80) AS nonfg
        FROM read_parquet('{audited_pq}')
        WHERE gene_symbol IN ({spot_sql})
          AND max_h4_any >= 0.85
          AND (is_tier2 = TRUE OR disease_name IN ('type 2 diabetes mellitus', 'myxedema', 'hypothyroidism', 'gout', 'breast carcinoma'))
          AND is_withdrawn = FALSE
          AND known_clinical_status = 'NOVEL'
        GROUP BY 1, 2, 3, 4
        ORDER BY gene_symbol, tgt_l2g DESC
    """).fetchall()
    for r in spot_rows:
        role_s = "REPURP" if r[2] == "REPURPOSING_CANDIDATE" else ("SAFETY" if r[2] == "ON_TARGET_SAFETY_RISK" else "OTHER")
        print(
            f"  {r[0]:8s} | {str(r[1])[:22]:22s} | {role_s:6s} | L2G={r[4]:.2f} (top={str(r[5]):7s}:{r[6]:.2f}) | "
            f"p={str(r[7]):5s} e={str(r[8]):5s} sc={str(r[9]):5s} | {r[10][:22]:22s} | {r[11][:15]:15s} | FG={r[12]},nFG={r[13]}"
        )

    # Export clean deduplicated Tier 2 Gold Shortlist (collapsed by tier2_slot x gene_symbol x role)
    t2_gold_csv = AUDIT_DIR / "v1_06_tier2_gold_shortlist.csv"
    con.execute(f"""
        COPY (
            SELECT
                tier2_slot,
                gene_symbol,
                predicted_clinical_role,
                MAX(l2g_verdict) AS best_l2g_verdict,
                MAX(max_target_l2g) AS target_l2g,
                ANY_VALUE(dominant_locus_gene) AS top_l2g_gene,
                MAX(dominant_locus_l2g) AS top_l2g_score,
                ANY_VALUE(polarity_audit_flag) AS polarity_audit,
                ANY_VALUE(pqtl_sign) AS pqtl_sign,
                ANY_VALUE(eqtl_sign) AS eqtl_sign,
                ANY_VALUE(sceqtl_sign) AS sceqtl_sign,
                ROUND(MAX(max_h4_any), 3) AS max_h4,
                ROUND(MAX(max_h4_pqtl), 3) AS h4_pqtl,
                ROUND(MAX(max_h4_eqtl), 3) AS h4_eqtl,
                ROUND(MAX(max_h4_sceqtl), 3) AS h4_sceqtl,
                MAX(n_fg_studies_h4_80) AS n_fg,
                MAX(n_nonfg_studies_h4_80) AS n_nonfg,
                MAX(max_gwas_cases) AS max_cases,
                MIN(specialty_novelty_tier) AS best_novelty_tier,
                COUNT(DISTINCT parent_chembl_id) AS n_drugs,
                STRING_AGG(DISTINCT parent_drug_name, '; ' ORDER BY parent_drug_name) AS drugs,
                ANY_VALUE(action_type) AS action_type
            FROM read_parquet('{audited_pq}')
            WHERE is_tier2 = TRUE
              AND known_clinical_status = 'NOVEL'
              AND is_withdrawn = FALSE
              AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE', 'ON_TARGET_SAFETY_RISK')
              AND max_h4_any >= 0.80
              AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG', 'REPLICATED_MULTI_NONFG')
              AND l2g_verdict IN ('L2G_DOMINANT_STRONG', 'L2G_DOMINANT_MODERATE')
            GROUP BY 1, 2, 3
            ORDER BY
                (CASE WHEN MIN(specialty_novelty_tier) = 'CROSS_SPECIALTY_NOVEL' THEN 1 ELSE 0 END) DESC,
                (CASE WHEN ANY_VALUE(polarity_audit_flag) = 'CONCORDANT_PQTL_AND_EQTL' THEN 2
                      WHEN MAX(max_h4_pqtl) >= 0.80 THEN 1 ELSE 0 END) DESC,
                MAX(max_target_l2g) DESC,
                MAX(max_h4_any) DESC
        ) TO '{t2_gold_csv}' (HEADER, DELIMITER ',')
    """)

    # Export clean Tier 1 Atlas CSV for GitHub Pages Portal (all L2G-verified replicated hits)
    t1_clean_csv = AUDIT_DIR / "v1_06_tier1_clean_atlas.csv"
    con.execute(f"""
        COPY (
            SELECT
                disease_id, disease_name, is_tier2, tier2_slot,
                gene_symbol, predicted_clinical_role, specialty_novelty_tier,
                l2g_verdict, max_target_l2g, dominant_locus_gene,
                polarity_audit_flag, pqtl_sign, eqtl_sign, sceqtl_sign,
                replication_tier,
                ROUND(max_h4_any, 3) AS max_h4,
                ROUND(max_h4_pqtl, 3) AS h4_pqtl,
                ROUND(max_h4_eqtl, 3) AS h4_eqtl,
                ROUND(max_h4_sceqtl, 3) AS h4_sceqtl,
                n_fg_studies_h4_80 AS n_fg,
                n_nonfg_studies_h4_80 AS n_nonfg,
                max_gwas_cases,
                COUNT(DISTINCT parent_chembl_id) AS n_drugs,
                STRING_AGG(DISTINCT parent_drug_name, '; ' ORDER BY parent_drug_name) AS drugs,
                ANY_VALUE(action_type) AS action_type
            FROM read_parquet('{audited_pq}')
            WHERE known_clinical_status = 'NOVEL'
              AND is_withdrawn = FALSE
              AND predicted_clinical_role IN ('REPURPOSING_CANDIDATE', 'ON_TARGET_SAFETY_RISK')
              AND max_h4_any >= 0.80
              AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG', 'REPLICATED_MULTI_NONFG')
              AND l2g_verdict IN ('L2G_DOMINANT_STRONG', 'L2G_DOMINANT_MODERATE')
            GROUP BY 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22
            ORDER BY (CASE WHEN specialty_novelty_tier = 'CROSS_SPECIALTY_NOVEL' THEN 1 ELSE 0 END) DESC,
                     max_target_l2g DESC, max_h4 DESC
        ) TO '{t1_clean_csv}' (HEADER, DELIMITER ',')
    """)

    print("\n=== 4. TIER 2 GOLD SHORTLIST — TOP 20 L2G-VERIFIED REPURPOSING CANDIDATES ===")
    for r in con.execute(f"""
        SELECT tier2_slot, gene_symbol, target_l2g, max_h4, h4_pqtl, h4_eqtl,
               polarity_audit, best_novelty_tier, n_fg, n_nonfg, drugs
        FROM read_csv_auto('{t2_gold_csv}')
        WHERE predicted_clinical_role = 'REPURPOSING_CANDIDATE'
        LIMIT 20
    """).fetchall():
        nov = "X-SPEC" if r[7] == "CROSS_SPECIALTY_NOVEL" else "SAME-TA"
        print(
            f"  {r[0]:22s} | {r[1]:8s} | L2G={r[2]:.2f} | H4={r[3]:.3f}(p={r[4]:.2f},e={r[5]:.2f}) | "
            f"{nov:7s} | FG={r[8]:2d},nFG={r[9]:2d} | {str(r[10])[:38]}"
        )

    print("\n=== 5. TIER 2 GOLD SHORTLIST — TOP 20 L2G-VERIFIED ON-TARGET SAFETY RISKS ===")
    for r in con.execute(f"""
        SELECT tier2_slot, gene_symbol, target_l2g, max_h4, h4_pqtl, h4_eqtl,
               polarity_audit, best_novelty_tier, n_fg, n_nonfg, drugs
        FROM read_csv_auto('{t2_gold_csv}')
        WHERE predicted_clinical_role = 'ON_TARGET_SAFETY_RISK'
        LIMIT 20
    """).fetchall():
        nov = "X-SPEC" if r[7] == "CROSS_SPECIALTY_NOVEL" else "SAME-TA"
        print(
            f"  {r[0]:22s} | {r[1]:8s} | L2G={r[2]:.2f} | H4={r[3]:.3f}(p={r[4]:.2f},e={r[5]:.2f}) | "
            f"{nov:7s} | FG={r[8]:2d},nFG={r[9]:2d} | {str(r[10])[:38]}"
        )

    print("\n=== 6. TIER 1 PAN-ATLAS — TOP 15 CROSS-SPECIALTY L2G-VERIFIED SURPRISES (NON-TIER2) ===")
    for r in con.execute(f"""
        SELECT disease_name, gene_symbol, predicted_clinical_role, max_target_l2g,
               h4_pqtl, h4_eqtl, polarity_audit_flag, n_fg, n_nonfg, drugs
        FROM read_csv_auto('{t1_clean_csv}')
        WHERE is_tier2 = FALSE
          AND specialty_novelty_tier = 'CROSS_SPECIALTY_NOVEL'
          AND polarity_audit_flag != 'PQTL_EQTL_SIGN_CONFLICT'
        ORDER BY (CASE WHEN h4_pqtl >= 0.80 THEN 1 ELSE 0 END) DESC, max_target_l2g DESC, max_h4 DESC
        LIMIT 15
    """).fetchall():
        tag = "REPURP" if r[2] == "REPURPOSING_CANDIDATE" else "SAFETY"
        print(
            f"  {str(r[0])[:26]:26s} | {r[1]:8s} | {tag:6s} | L2G={r[3]:.2f} | p={r[4]:.2f},e={r[5]:.2f} | "
            f"FG={r[7]:2d},nFG={r[8]:2d} | {str(r[9])[:36]}"
        )

    # Audit funnel attrition counts (great for Figure 1 / CONSORT-style flow diagram!)
    l2g_attrition = con.execute(f"""
        SELECT l2g_verdict, COUNT(DISTINCT ensembl_gene_id || '_' || disease_id) AS n_pairs
        FROM read_parquet('{audited_pq}')
        WHERE is_tier2 = TRUE AND known_clinical_status = 'NOVEL'
          AND max_h4_any >= 0.80
          AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG', 'REPLICATED_MULTI_NONFG')
        GROUP BY 1 ORDER BY 2 DESC
    """).fetchall()

    pol_attrition = con.execute(f"""
        SELECT polarity_audit_flag, COUNT(DISTINCT ensembl_gene_id || '_' || disease_id) AS n_pairs
        FROM read_parquet('{audited_pq}')
        WHERE known_clinical_status = 'NOVEL' AND max_h4_any >= 0.80
          AND replication_tier IN ('REPLICATED_FG_PLUS_NONFG', 'REPLICATED_MULTI_NONFG')
        GROUP BY 1 ORDER BY 2 DESC
    """).fetchall()

    manifest = {
        "tier2_l2g_attrition": dict(l2g_attrition),
        "atlas_polarity_audit": dict(pol_attrition),
        "n_tier2_gold_pairs": con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{t2_gold_csv}')").fetchone()[0],
        "n_tier1_clean_atlas_pairs": con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{t1_clean_csv}')").fetchone()[0],
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (AUDIT_DIR / "v1_06_triage_manifest.json").write_text(json.dumps(manifest, indent=2))
    print("\n=== TRIAGE & ATTRITION MANIFEST ===")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
