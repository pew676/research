#!/usr/bin/env python3
"""
Phase 1C (v1_03): Download compact Open Targets 26.12 genetic core tables (~550 MB),
inspect remote colocalisation schema via httpfs, audit GWAS/pQTL/sc-eQTL cohort coverage
across the 1,042 druggable human genes, and list top diseases for Tier-1/Tier-2 selection.
"""

import json
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import duckdb
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
DATA_DIR = ROOT / "data"
AUDIT_DIR = ROOT / "results" / "v1_audit"
S3_BASE = "https://open-targets-public-data-releases.s3.eu-west-1.amazonaws.com"
BASE_PREFIX = "platform/26.12/output/"

DOWNLOAD_TARGETS = {
    "credible_set": 400.0,
    "evidence_gwas_credible_sets": 250.0,
    "pharmacovigilance": 50.0,
    "target_safety_event": 100.0,
    "evidence_gene_burden": 100.0,
    "evidence_uniprot_variants": 50.0,
}


def s3_list_objects(prefix: str):
    objects = []
    token = None
    while True:
        params = {"list-type": "2", "prefix": prefix}
        if token:
            params["continuation-token"] = token
        r = requests.get(S3_BASE, params=params, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        for elem in root:
            tag = elem.tag.split("}")[-1]
            if tag == "Contents":
                k, sz = None, 0
                for child in elem:
                    ctag = child.tag.split("}")[-1]
                    if ctag == "Key":
                        k = child.text
                    elif ctag == "Size" and child.text:
                        sz = int(child.text)
                if k:
                    objects.append((k, sz))
            elif tag == "NextContinuationToken":
                token = elem.text
        truncated = any(
            elem.tag.split("}")[-1] == "IsTruncated" and elem.text == "true"
            for elem in root
        )
        if not truncated:
            break
    return objects


def download_one(key: str, out_path: Path) -> int:
    if out_path.exists() and out_path.stat().st_size > 0:
        return out_path.stat().st_size
    url = f"{S3_BASE}/{key}"
    with requests.get(url, stream=True, timeout=300) as resp:
        resp.raise_for_status()
        tmp = out_path.with_suffix(".tmp")
        size = 0
        with open(tmp, "wb") as f:
            for chunk in resp.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)
                    size += len(chunk)
        tmp.rename(out_path)
    return size


def fetch_folder_if_small(folder: str, max_mb: float) -> Path | None:
    objs = s3_list_objects(f"{BASE_PREFIX}{folder}/")
    pq_objs = sorted([(k, sz) for k, sz in objs if k.endswith(".parquet")])
    if not pq_objs:
        print(f"  [{folder}] No parquet files found — skipping")
        return None
    total_mb = sum(sz for _, sz in pq_objs) / (1024 * 1024)
    if total_mb > max_mb:
        print(f"  [{folder}] {total_mb:.1f} MB exceeds cap ({max_mb} MB) — skipping local download")
        return None

    dest = RAW_OT / folder
    dest.mkdir(parents=True, exist_ok=True)
    print(f"  [{folder}] Downloading {len(pq_objs)} file(s) ({total_mb:.1f} MB)...")
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(download_one, k, dest / Path(k).name) for k, _ in pq_objs]
        for fut in as_completed(futs):
            fut.result()
    print(f"  [{folder}] Ready.")
    return dest


def main():
    t0 = time.time()
    print("=== 1. Downloading compact genetic & safety core tables ===")
    local_paths = {}
    for folder, cap in DOWNLOAD_TARGETS.items():
        p = fetch_folder_if_small(folder, cap)
        if p:
            local_paths[folder] = p

    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    print("\n=== 2. Inspecting local schemas ===")
    schemas = {}
    for name, p in local_paths.items():
        g = str(p / "*.parquet")
        cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{g}')").fetchall()]
        cnt = con.execute(f"SELECT COUNT(*) FROM read_parquet('{g}')").fetchone()[0]
        schemas[name] = cols
        print(f"  [{name}] {cnt:,} rows | cols={cols}")

    print("\n=== 3. Inspecting remote colocalisation schema via httpfs ===")
    inv = json.loads((AUDIT_DIR / "v1_02_s3_genetics_inventory.json").read_text())
    coloc_sample = inv["measured_folders"]["colocalisation"]["sample_key"]
    coloc_url = f"{S3_BASE}/{coloc_sample}"
    con.execute("INSTALL httpfs; LOAD httpfs;")
    coloc_cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{coloc_url}')").fetchall()]
    coloc_sample_rows = con.execute(f"SELECT * FROM read_parquet('{coloc_url}') LIMIT 3").fetchall()
    print(f"  [colocalisation] cols={coloc_cols}")
    print(f"  [colocalisation] sample row 0={coloc_sample_rows[0] if coloc_sample_rows else None}")

    study_glob = str(RAW_OT / "study" / "*.parquet")
    study_cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{study_glob}')").fetchall()]
    print(f"\n=== 4. Full study schema & cohort sources ===")
    print(f"  [study] all cols={study_cols}")

    pqtl_projects = con.execute(f"""
        SELECT projectId, COUNT(*) AS n_studies, COUNT(DISTINCT geneId) AS n_genes
        FROM read_parquet('{study_glob}')
        WHERE studyType = 'pqtl'
        GROUP BY 1 ORDER BY 2 DESC
    """).fetchall()
    print("  pQTL projects:", pqtl_projects)

    gwas_projects = con.execute(f"""
        SELECT projectId, COUNT(*) AS n_studies
        FROM read_parquet('{study_glob}')
        WHERE studyType = 'gwas'
        GROUP BY 1 ORDER BY 2 DESC LIMIT 15
    """).fetchall()
    print("  GWAS projects:", gwas_projects)

    # Check cohort metadata if present
    if "cohorts" in study_cols:
        top_cohorts = con.execute(f"""
            SELECT cohort, COUNT(*) AS n_gwas
            FROM (
                SELECT UNNEST(cohorts) AS cohort
                FROM read_parquet('{study_glob}')
                WHERE studyType = 'gwas' AND cohorts IS NOT NULL
            )
            GROUP BY 1 ORDER BY 2 DESC LIMIT 20
        """).fetchall()
        print("  Top 20 GWAS cohorts:", top_cohorts)

    print("\n=== 5. Coverage of our 1,042 Approved Druggable Human Targets ===")
    genes_pq = str(DATA_DIR / "druggable_cis_genes.parquet")
    cs_glob = str(local_paths["credible_set"] / "*.parquet")
    gwas_ev_glob = str(local_paths["evidence_gwas_credible_sets"] / "*.parquet")
    dis_glob = str(RAW_OT / "disease" / "*.parquet")

    cov = {}
    cov["n_druggable_genes_total"] = con.execute(
        f"SELECT COUNT(*) FROM read_parquet('{genes_pq}')"
    ).fetchone()[0]

    for stype in ["pqtl", "eqtl", "sqtl", "sceqtl"]:
        n_g = con.execute(f"""
            SELECT COUNT(DISTINCT s.geneId)
            FROM read_parquet('{study_glob}') s
            JOIN read_parquet('{genes_pq}') g ON s.geneId = g.ensembl_gene_id
            WHERE s.studyType = '{stype}'
        """).fetchone()[0]
        cov[f"druggable_genes_with_{stype}_study"] = n_g

    # Check GWAS credible-set evidence coverage
    gwas_ev_cols = set(schemas["evidence_gwas_credible_sets"])
    if {"targetId", "diseaseId", "studyLocusId"}.issubset(gwas_ev_cols):
        tid_col, did_col, cs_col = "targetId", "diseaseId", "studyLocusId"
    else:
        tid_col = "targetId" if "targetId" in gwas_ev_cols else "geneId"
        did_col = "diseaseId"
        cs_col = "studyLocusId" if "studyLocusId" in gwas_ev_cols else "credibleSetId"

    cov["druggable_genes_in_gwas_evidence"] = con.execute(f"""
        SELECT COUNT(DISTINCT e.{tid_col})
        FROM read_parquet('{gwas_ev_glob}') e
        JOIN read_parquet('{genes_pq}') g ON e.{tid_col} = g.ensembl_gene_id
    """).fetchone()[0]

    cov["distinct_diseases_hitting_druggable_genes"] = con.execute(f"""
        SELECT COUNT(DISTINCT e.{did_col})
        FROM read_parquet('{gwas_ev_glob}') e
        JOIN read_parquet('{genes_pq}') g ON e.{tid_col} = g.ensembl_gene_id
    """).fetchone()[0]

    if "evidence_gene_burden" in local_paths:
        gb_glob = str(local_paths["evidence_gene_burden"] / "*.parquet")
        gb_cols = set(schemas["evidence_gene_burden"])
        gb_tid = "targetId" if "targetId" in gb_cols else "geneId"
        cov["druggable_genes_in_gene_burden"] = con.execute(f"""
            SELECT COUNT(DISTINCT e.{gb_tid})
            FROM read_parquet('{gb_glob}') e
            JOIN read_parquet('{genes_pq}') g ON e.{gb_tid} = g.ensembl_gene_id
        """).fetchone()[0]

    print(json.dumps(cov, indent=2))

    print("\n=== 6. Top 35 Diseases by Number of Druggable Genes with GWAS Credible Sets ===")
    top_dis = con.execute(f"""
        SELECT
            e.{did_col} AS disease_id,
            d.name AS disease_name,
            COUNT(DISTINCT e.{tid_col}) AS n_druggable_genes,
            COUNT(*) AS n_gwas_cs_rows
        FROM read_parquet('{gwas_ev_glob}') e
        JOIN read_parquet('{genes_pq}') g ON e.{tid_col} = g.ensembl_gene_id
        LEFT JOIN read_parquet('{dis_glob}') d ON e.{did_col} = d.id
        GROUP BY 1, 2
        ORDER BY n_druggable_genes DESC
        LIMIT 35
    """).fetchall()
    for did, dname, ng, nrows in top_dis:
        print(f"  {did:22s} | {str(dname)[:45]:45s} | genes={ng:4d} | rows={nrows:6d}")

    out_summary = {
        "schemas": schemas,
        "colocalisation_cols": coloc_cols,
        "pqtl_projects": pqtl_projects,
        "gwas_projects": gwas_projects,
        "coverage": cov,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    out_file = AUDIT_DIR / "v1_03_genetics_core_summary.json"
    out_file.write_text(json.dumps(out_summary, indent=2, default=str))
    print(f"\nSaved summary to {out_file} ({out_summary['elapsed_sec']}s)")


if __name__ == "__main__":
    main()
