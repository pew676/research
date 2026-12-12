#!/usr/bin/env python3
"""
Phase 2B (v1_05): Full 200-File Multi-Modal Pan-Drug x Pan-Disease Colocalization Atlas
(Tier 1: ~200 Clinical Diseases + Tier 2: 16 Pre-Registered Silent Killers)

Streams all 200 Open Targets 26.12 colocalisation Parquet parts in batches of 8,
filtering locally in DuckDB to our 1,042 druggable human targets (pQTL, eQTL, sc-eQTL, sQTL)
x Clinical Atlas GWAS credible sets (H4 >= 0.70), deleting temp files after each batch.

Outputs:
  - config/tier2_silent_killers.json
  - data/atlas_coloc_hits_raw.parquet
  - results/v1_audit/v1_05_atlas_gene_disease_summary.parquet
  - results/v1_audit/v1_05_tier2_silent_killers_novel.csv
  - results/v1_audit/v1_05_tier1_atlas_top_novel.csv
  - results/v1_audit/v1_05_atlas_manifest.json
"""

import json
import tempfile
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import duckdb
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
DATA_DIR = ROOT / "data"
CONFIG_DIR = ROOT / "config"
AUDIT_DIR = ROOT / "results" / "v1_audit"
BATCH_DIR = DATA_DIR / "coloc_batches"
BATCH_DIR.mkdir(parents=True, exist_ok=True)
CONFIG_DIR.mkdir(parents=True, exist_ok=True)
AUDIT_DIR.mkdir(parents=True, exist_ok=True)

S3_BASE = "https://open-targets-public-data-releases.s3.eu-west-1.amazonaws.com"
COLOC_PREFIX = "platform/26.12/output/colocalisation/"
BATCH_SIZE = 8
H4_THRESHOLD = 0.70

# Pre-registered Primary Family: 16 High-Mortality Clinical Syndromes (Tier 2 Deep-Dive Panel)
TIER2_SILENT_KILLERS = {
    "coronary_artery_disease": ["MONDO_0005010", "MONDO_0005068", "MONDO_0021661"],
    "heart_failure": ["MONDO_0005252"],
    "atrial_fibrillation": ["MONDO_0004981"],
    "ischemic_stroke": ["MONDO_1060198", "MONDO_0005098"],
    "venous_thromboembolism": ["MONDO_0005399", "MONDO_0005279"],
    "aortic_aneurysm": ["MONDO_0005350", "MONDO_0005160"],
    "alzheimers_disease": ["MONDO_0004975"],
    "parkinsons_disease": ["MONDO_0005180"],
    "chronic_kidney_disease": ["MONDO_0005300", "MONDO_0005016"],
    "liver_cirrhosis_mash": ["MONDO_0005155", "MONDO_0013209"],
    "pulmonary_fibrosis": ["EFO_0000768", "MONDO_0002771"],
    "lung_cancer": ["MONDO_0008903", "MONDO_0005138", "MONDO_0005061", "MONDO_0005097"],
    "pancreatic_cancer": ["MONDO_0005192", "MONDO_0005184"],
    "colorectal_cancer": ["MONDO_0005575", "MONDO_0024331"],
    "pneumonia_sepsis": ["MONDO_0005249", "MONDO_0005229", "MONDO_0004652", "HP_0100806"],
    "systemic_lupus": ["MONDO_0007915"],
}


def list_all_coloc_keys() -> list[str]:
    keys = []
    token = None
    while True:
        params = {"list-type": "2", "prefix": COLOC_PREFIX}
        if token:
            params["continuation-token"] = token
        r = requests.get(S3_BASE, params=params, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        for elem in root:
            tag = elem.tag.split("}")[-1]
            if tag == "Contents":
                for child in elem:
                    if child.tag.split("}")[-1] == "Key" and child.text and child.text.endswith(".parquet"):
                        keys.append(child.text)
            elif tag == "NextContinuationToken":
                token = elem.text
        truncated = any(
            elem.tag.split("}")[-1] == "IsTruncated" and elem.text == "true"
            for elem in root
        )
        if not truncated:
            break
    return sorted(keys)


def download_file_with_retry(key: str, dest_dir: Path, retries: int = 3) -> Path:
    out_path = dest_dir / Path(key).name
    url = f"{S3_BASE}/{key}"
    for attempt in range(1, retries + 1):
        try:
            with requests.get(url, stream=True, timeout=180) as resp:
                resp.raise_for_status()
                with open(out_path, "wb") as f:
                    for chunk in resp.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            f.write(chunk)
            return out_path
        except Exception as e:
            if attempt == retries:
                raise
            time.sleep(2 * attempt)
    return out_path


def main():
    t0 = time.time()
    (CONFIG_DIR / "tier2_silent_killers.json").write_text(json.dumps(TIER2_SILENT_KILLERS, indent=2))

    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    dis_glob = str(RAW_OT / "disease" / "*.parquet")
    study_glob = str(RAW_OT / "study" / "*.parquet")
    cs_glob = str(RAW_OT / "credible_set" / "*.parquet")
    bio_glob = str(RAW_OT / "biosample" / "*.parquet")
    mol_glob = str(RAW_OT / "drug_molecule" / "*.parquet")
    warn_glob = str(RAW_OT / "drug_warning" / "*.parquet")
    burden_glob = str(RAW_OT / "evidence_gene_burden" / "*.parquet")
    pv_glob = str(RAW_OT / "pharmacovigilance" / "*.parquet")

    drugs_pq = str(DATA_DIR / "approved_drug_targets.parquet")
    genes_pq = str(DATA_DIR / "druggable_cis_genes.parquet")
    ind_pq = str(DATA_DIR / "known_indications.parquet")
    atlas_pq = str(CONFIG_DIR / "tier1_clinical_atlas_200.parquet")

    print("=== 0. Quick Forensic Diagnostic: APOC3 / small intestine neoplasm burden artifact ===")
    apoc_diag = con.execute(f"""
        SELECT targetFromSourceId, diseaseId, diseaseFromSource, projectId, cohortId, studyCases, oddsRatio
        FROM read_parquet('{burden_glob}')
        WHERE targetId IN (
            SELECT ensembl_gene_id FROM read_parquet('{genes_pq}') WHERE gene_symbol IN ('APOC3', 'APOB', 'ANGPTL3')
        )
        AND LOWER(COALESCE(diseaseFromSource, '')) NOT LIKE '%lipid%'
        LIMIT 8
    """).fetchall()
    for row in apoc_diag:
        print("  BURDEN_DIAG:", row)

    print("\n=== 1. Indexing Druggable QTL Credible Sets & Combined Tier 1 + Tier 2 Clinical GWAS Sets ===")
    tier2_rows = []
    for slot, dids in TIER2_SILENT_KILLERS.items():
        for d in dids:
            tier2_rows.append((slot, d))

    con.execute("CREATE TEMP TABLE tier2_map (tier2_slot VARCHAR, disease_id VARCHAR)")
    con.executemany("INSERT INTO tier2_map VALUES (?, ?)", tier2_rows)

    con.execute(f"""
        CREATE TEMP TABLE combined_diseases AS
        SELECT DISTINCT
            d.id AS disease_id,
            d.name AS disease_name,
            t2.tier2_slot,
            (t2.tier2_slot IS NOT NULL) AS is_tier2,
            COALESCE(d.ancestors, []) AS ancestors,
            COALESCE(d.descendants, []) AS descendants
        FROM read_parquet('{dis_glob}') d
        LEFT JOIN tier2_map t2 ON d.id = t2.disease_id
        WHERE t2.tier2_slot IS NOT NULL
           OR d.id IN (SELECT disease_id FROM read_parquet('{atlas_pq}'))
    """)
    n_comb_dis = con.execute("SELECT COUNT(*) FROM combined_diseases").fetchone()[0]
    n_t2_dis = con.execute("SELECT COUNT(*) FROM combined_diseases WHERE is_tier2").fetchone()[0]
    print(f"  Combined Clinical Disease Panel: {n_comb_dis} diseases ({n_t2_dis} mapped to 16 Tier-2 Silent Killer slots)")

    con.execute(f"""
        CREATE TEMP TABLE druggable_qtl_cs AS
        SELECT
            cs.id AS qtl_cs_id,
            s.studyId AS qtl_study_id,
            s.geneId AS ensembl_gene_id,
            g.gene_symbol,
            s.studyType AS qtl_type,
            s.projectId AS qtl_project,
            COALESCE(b.biosampleName, s.biosampleFromSourceId, s.biosampleId, 'UNKNOWN') AS tissue_name,
            cs.leadVariantId AS qtl_lead_variant,
            cs.confidence AS qtl_confidence
        FROM read_parquet('{cs_glob}') cs
        JOIN read_parquet('{study_glob}') s ON cs.studyId = s.studyId
        JOIN read_parquet('{genes_pq}') g ON s.geneId = g.ensembl_gene_id
        LEFT JOIN read_parquet('{bio_glob}') b ON s.biosampleId = b.biosampleId
        WHERE s.studyType IN ('pqtl', 'eqtl', 'sceqtl', 'sqtl')
    """)

    con.execute(f"""
        CREATE TEMP TABLE clinical_gwas_cs AS
        SELECT DISTINCT
            cs.id AS gwas_cs_id,
            s.studyId AS gwas_study_id,
            s.projectId AS gwas_project,
            s.traitFromSource,
            COALESCE(s.nCases, 0) AS n_cases,
            COALESCE(s.nSamples, 0) AS n_samples,
            COALESCE(CAST(s.cohorts AS VARCHAR), '') AS cohorts_str,
            (s.projectId = 'FINNGEN_R12' OR LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%finngen%') AS has_finngen,
            (LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%mvp%') AS has_mvp,
            (LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%ukb%') AS has_ukb,
            (LOWER(COALESCE(CAST(s.cohorts AS VARCHAR), '')) LIKE '%bbj%') AS has_bbj,
            cs.leadVariantId AS gwas_lead_variant,
            cd.disease_id,
            cd.disease_name,
            cd.tier2_slot,
            cd.is_tier2
        FROM read_parquet('{cs_glob}') cs
        JOIN read_parquet('{study_glob}') s ON cs.studyId = s.studyId
        CROSS JOIN UNNEST(s.diseaseIds) AS u(did)
        JOIN combined_diseases cd ON u.did = cd.disease_id
        WHERE s.studyType = 'gwas'
    """)

    n_qtl_cs = con.execute("SELECT COUNT(*) FROM druggable_qtl_cs").fetchone()[0]
    n_gwas_cs = con.execute("SELECT COUNT(*) FROM clinical_gwas_cs").fetchone()[0]
    print(f"  Indexed filters: {n_qtl_cs:,} druggable QTL CS x {n_gwas_cs:,} clinical GWAS CS")

    print("\n=== 2. Streaming All 200 S3 Colocalisation Parts (Checkpointed Batches of 8) ===")
    all_keys = list_all_coloc_keys()
    n_files = len(all_keys)
    n_batches = (n_files + BATCH_SIZE - 1) // BATCH_SIZE
    print(f"  Found {n_files} S3 colocalisation parts -> {n_batches} batches.")

    raw_coloc_pq = DATA_DIR / "atlas_coloc_hits_raw.parquet"
    t_sweep = time.time()

    for b_idx in range(n_batches):
        batch_out = BATCH_DIR / f"batch_{b_idx:03d}.parquet"
        if batch_out.exists() and batch_out.stat().st_size > 0:
            if b_idx % 5 == 0 or b_idx == n_batches - 1:
                print(f"  [Batch {b_idx+1:2d}/{n_batches}] Cached ({batch_out.name})")
            continue

        batch_keys = all_keys[b_idx * BATCH_SIZE : (b_idx + 1) * BATCH_SIZE]
        bt0 = time.time()
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            with ThreadPoolExecutor(max_workers=BATCH_SIZE) as pool:
                futs = [pool.submit(download_file_with_retry, k, td_path) for k in batch_keys]
                for fut in as_completed(futs):
                    fut.result()

            tmp_glob = str(td_path / "*.parquet")
            tmp_out = batch_out.with_suffix(".tmp.parquet")
            con.execute(f"""
                COPY (
                    SELECT
                        q.ensembl_gene_id,
                        q.gene_symbol,
                        q.qtl_type,
                        q.qtl_project,
                        q.qtl_study_id,
                        q.tissue_name,
                        q.qtl_lead_variant,
                        g.disease_id,
                        g.disease_name,
                        g.tier2_slot,
                        g.is_tier2,
                        g.gwas_study_id,
                        g.gwas_project,
                        g.traitFromSource,
                        g.n_cases,
                        g.cohorts_str,
                        g.has_finngen,
                        g.has_mvp,
                        g.has_ukb,
                        g.has_bbj,
                        g.gwas_lead_variant,
                        c.colocalisationMethod AS coloc_method,
                        c.numberColocalisingVariants AS n_coloc_snps,
                        c.h4,
                        c.h3,
                        c.clpp,
                        c.betaRatioSignAverage AS beta_sign
                    FROM read_parquet('{tmp_glob}') c
                    JOIN druggable_qtl_cs q ON c.rightLocusId = q.qtl_cs_id
                    JOIN clinical_gwas_cs g ON c.leftLocusId = g.gwas_cs_id
                    WHERE c.rightStudyType IN ('pqtl', 'eqtl', 'sceqtl', 'sqtl')
                      AND c.h4 >= {H4_THRESHOLD}
                ) TO '{tmp_out}' (FORMAT PARQUET, COMPRESSION ZSTD)
            """)
            tmp_out.rename(batch_out)

        b_rows = con.execute(f"SELECT COUNT(*) FROM read_parquet('{batch_out}')").fetchone()[0]
        elapsed = time.time() - t_sweep
        eta = (elapsed / (b_idx + 1)) * (n_batches - b_idx - 1)
        print(
            f"  [Batch {b_idx+1:2d}/{n_batches}] {time.time()-bt0:4.1f}s | +{b_rows:6,} hits | "
            f"elapsed={elapsed/60:4.1f}m | ETA={eta/60:4.1f}m"
        )

    print("\n=== 3. Merging Checkpointed Batches & Cleaning Up Batch Folder ===")
    batch_glob = str(BATCH_DIR / "batch_*.parquet")
    con.execute(f"""
        COPY (SELECT * FROM read_parquet('{batch_glob}'))
        TO '{raw_coloc_pq}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)
    total_raw_rows = con.execute(f"SELECT COUNT(*) FROM read_parquet('{raw_coloc_pq}')").fetchone()[0]
    raw_mb = raw_coloc_pq.stat().st_size / (1024 * 1024)
    print(f"  Merged {total_raw_rows:,} H4>={H4_THRESHOLD} clinical coloc rows into {raw_coloc_pq.name} ({raw_mb:.1f} MB)")

    print("\n=== 4. Empirical Polarity Calibration on Positive Controls ===")
    ctrl_rows = con.execute(f"""
        SELECT
            gene_symbol, qtl_type, tissue_name, disease_name,
            ROUND(MAX(h4), 3) AS max_h4,
            ROUND(MEDIAN(beta_sign), 2) AS med_sign,
            COUNT(*) AS n_rows
        FROM read_parquet('{raw_coloc_pq}')
        WHERE gene_symbol IN ('PCSK9', 'HMGCR', 'IL6R', 'NR3C2', 'PDE8B', 'TYK2', 'IGF1R')
          AND qtl_type IN ('pqtl', 'eqtl')
          AND beta_sign IS NOT NULL
        GROUP BY 1, 2, 3, 4
        ORDER BY gene_symbol, max_h4 DESC
    """).fetchall()
    print("  Positive-control check (expected: PCSK9/CAD +, HMGCR/CAD +, NR3C2/Hypothyroid -, PDE8B/Hypothyroid +, IGF1R/AFib -):")
    seen_ctrl = set()
    for r in ctrl_rows:
        key = (r[0], r[1], r[3])
        if key not in seen_ctrl and len(seen_ctrl) < 22:
            seen_ctrl.add(key)
            print(f"    {r[0]:8s} | {r[1]:5s} | {str(r[2])[:22]:22s} | {str(r[3])[:32]:32s} | H4={r[4]:.3f} | sign={r[5]:+.2f} (n={r[6]})")

    print("\n=== 5. Building Parent-Drug Deduplicated, Overlap-Audited, Ontology-Novel Atlas ===")
    # Deduplicate salt forms via parentId from drug_molecule and compute full ancestor/descendant novelty
    con.execute(f"""
        CREATE TEMP TABLE parent_drugs AS
        WITH mol_parent AS (
            SELECT
                id AS drug_chembl_id,
                COALESCE(parentId, id) AS parent_chembl_id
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

    con.execute(f"""
        CREATE TEMP TABLE parent_indications AS
        WITH mol_parent AS (
            SELECT id AS drug_chembl_id, COALESCE(parentId, id) AS parent_chembl_id
            FROM read_parquet('{mol_glob}')
        )
        SELECT DISTINCT
            mp.parent_chembl_id,
            ki.disease_id,
            ki.max_clinical_stage
        FROM read_parquet('{ind_pq}') ki
        JOIN mol_parent mp ON ki.drug_chembl_id = mp.drug_chembl_id
    """)

    # Aggregate raw colocalisation at (ensembl_gene_id, disease_id) level with strict cohort-overlap auditing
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
            -- Directional consensus strictly from directional protein/expression QTLs (pQTL > eQTL > sc-eQTL), NOT sQTL
            AVG(CASE WHEN qtl_type = 'pqtl' AND h4 >= 0.80 AND beta_sign IS NOT NULL THEN beta_sign END) AS pqtl_mean_sign,
            AVG(CASE WHEN qtl_type IN ('eqtl', 'sceqtl') AND h4 >= 0.80 AND beta_sign IS NOT NULL THEN beta_sign END) AS eqtl_mean_sign,
            COUNT(DISTINCT CASE WHEN qtl_type IN ('pqtl', 'eqtl', 'sceqtl') AND h4 >= 0.80 AND beta_sign IS NOT NULL THEN tissue_name END) AS n_dir_tissues_h4_80,
            STRING_AGG(DISTINCT CASE WHEN h4 >= 0.80 THEN qtl_type || ':' || tissue_name END, '; ') AS top_tissues_h4_80
        FROM read_parquet('{raw_coloc_pq}')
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
                    -- Cohort independence tier
                    CASE
                        WHEN gd.n_fg_studies_h4_80 >= 1 AND gd.n_nonfg_studies_h4_80 >= 1 THEN 'REPLICATED_FG_PLUS_NONFG'
                        WHEN (gd.n_mvp_indep_h4_80 >= 1 AND gd.n_ukb_indep_h4_80 >= 1)
                          OR gd.n_nonfg_studies_h4_80 >= 2 THEN 'REPLICATED_MULTI_NONFG'
                        WHEN gd.n_nonfg_studies_h4_80 = 1 THEN 'SINGLE_NONFG_COHORT'
                        WHEN gd.n_fg_studies_h4_80 >= 1 THEN 'FINNGEN_ONLY'
                        ELSE 'SUBTHRESHOLD_H4_70_80'
                    END AS replication_tier
                FROM gene_disease_coloc gd
            ),
            drug_joined AS (
                SELECT
                    s.*,
                    pd.parent_chembl_id,
                    pd.parent_drug_name,
                    pd.drug_type,
                    pd.action_type,
                    pd.moa_polarity,
                    pd.is_withdrawn,
                    pd.has_black_box,
                    -- Assuming beta_sign > 0 means higher expression/protein => higher disease risk
                    CASE
                        WHEN s.genetic_direction = 'HIGHER_EXPR_INCREASES_RISK' AND pd.moa_polarity = -1 THEN 'REPURPOSING_CANDIDATE'
                        WHEN s.genetic_direction = 'HIGHER_EXPR_PROTECTS' AND pd.moa_polarity = 1 THEN 'REPURPOSING_CANDIDATE'
                        WHEN s.genetic_direction = 'HIGHER_EXPR_INCREASES_RISK' AND pd.moa_polarity = 1 THEN 'ON_TARGET_SAFETY_RISK'
                        WHEN s.genetic_direction = 'HIGHER_EXPR_PROTECTS' AND pd.moa_polarity = -1 THEN 'ON_TARGET_SAFETY_RISK'
                        ELSE 'NON_DIRECTIONAL_OR_AMBIGUOUS'
                    END AS predicted_clinical_role,
                    COALESCE((
                        SELECT STRING_AGG(DISTINCT pi.max_clinical_stage, ',')
                        FROM parent_indications pi
                        JOIN combined_diseases cd2 ON cd2.disease_id = s.disease_id
                        WHERE pi.parent_chembl_id = pd.parent_chembl_id
                          AND (
                              pi.disease_id = s.disease_id
                              OR list_contains(cd2.descendants, pi.disease_id)
                              OR list_contains(cd2.ancestors, pi.disease_id)
                          )
                    ), 'NOVEL') AS known_clinical_status
                FROM scored s
                JOIN parent_drugs pd ON s.ensembl_gene_id = pd.ensembl_gene_id
            )
            SELECT * FROM drug_joined
        ) TO '{summary_pq}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    # Export Tier 2 & Tier 1 novel leaderboards (grouped cleanly by Gene x Disease x Role)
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
            ORDER BY (CASE WHEN max_h4_pqtl >= 0.80 THEN 1 ELSE 0 END) DESC,
                     (n_fg_studies_h4_80 > 0 AND n_nonfg_studies_h4_80 > 0) DESC,
                     max_h4 DESC
        ) TO '{AUDIT_DIR / "v1_05_tier2_silent_killers_novel.csv"}' (HEADER, DELIMITER ',')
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
            ORDER BY (CASE WHEN max_h4_pqtl >= 0.80 THEN 1 ELSE 0 END) DESC,
                     max_h4 DESC
        ) TO '{AUDIT_DIR / "v1_05_tier1_atlas_top_novel.csv"}' (HEADER, DELIMITER ',')
    """)

    # Print executive leaderboards
    print("\n=== 6. TIER 2 (SILENT KILLERS) TOP 20 REPLICATED NOVEL REPURPOSING CANDIDATES ===")
    t2_rep = con.execute(f"""
        SELECT tier2_slot, gene_symbol, disease_name, max_h4, h4_pqtl, h4_eqtl, h4_sceqtl,
               n_fg, n_nonfg, n_novel_drugs, novel_approved_drugs
        FROM read_csv_auto('{AUDIT_DIR / "v1_05_tier2_silent_killers_novel.csv"}')
        WHERE predicted_clinical_role = 'REPURPOSING_CANDIDATE'
        LIMIT 20
    """).fetchall()
    for r in t2_rep:
        print(
            f"  {r[0]:22s} | {r[1]:8s} | H4={r[3]:.3f} (p={r[4]:.2f},e={r[5]:.2f},sc={r[6]:.2f}) | "
            f"FG={r[7]:2d},nonFG={r[8]:2d} | {str(r[10])[:42]}"
        )

    print("\n=== 7. TIER 2 (SILENT KILLERS) TOP 15 REPLICATED NOVEL ON-TARGET SAFETY RISKS ===")
    t2_safe = con.execute(f"""
        SELECT tier2_slot, gene_symbol, disease_name, max_h4, h4_pqtl, h4_eqtl, h4_sceqtl,
               n_fg, n_nonfg, n_novel_drugs, novel_approved_drugs
        FROM read_csv_auto('{AUDIT_DIR / "v1_05_tier2_silent_killers_novel.csv"}')
        WHERE predicted_clinical_role = 'ON_TARGET_SAFETY_RISK'
        LIMIT 15
    """).fetchall()
    for r in t2_safe:
        print(
            f"  {r[0]:22s} | {r[1]:8s} | H4={r[3]:.3f} (p={r[4]:.2f},e={r[5]:.2f},sc={r[6]:.2f}) | "
            f"FG={r[7]:2d},nonFG={r[8]:2d} | {str(r[10])[:42]}"
        )

    manifest = {
        "n_s3_coloc_files_scanned": n_files,
        "h4_threshold": H4_THRESHOLD,
        "n_raw_coloc_rows": total_raw_rows,
        "raw_coloc_mb": round(raw_mb, 2),
        "n_unique_gene_disease_pairs_total": con.execute(
            f"SELECT COUNT(DISTINCT ensembl_gene_id || '_' || disease_id) FROM read_parquet('{summary_pq}')"
        ).fetchone()[0],
        "n_unique_genes_hit": con.execute(
            f"SELECT COUNT(DISTINCT ensembl_gene_id) FROM read_parquet('{summary_pq}')"
        ).fetchone()[0],
        "n_unique_diseases_hit": con.execute(
            f"SELECT COUNT(DISTINCT disease_id) FROM read_parquet('{summary_pq}')"
        ).fetchone()[0],
        "n_tier2_replicated_novel_pairs": con.execute(
            f"SELECT COUNT(*) FROM read_csv_auto('{AUDIT_DIR / 'v1_05_tier2_silent_killers_novel.csv'}')"
        ).fetchone()[0],
        "n_tier1_replicated_novel_pairs": con.execute(
            f"SELECT COUNT(*) FROM read_csv_auto('{AUDIT_DIR / 'v1_05_tier1_atlas_top_novel.csv'}')"
        ).fetchone()[0],
        "elapsed_min": round((time.time() - t0) / 60.0, 2),
    }
    (AUDIT_DIR / "v1_05_atlas_manifest.json").write_text(json.dumps(manifest, indent=2))
    print("\n=== ATLAS MANIFEST ===")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
