#!/usr/bin/env python3
"""
Phase 1 (v1_01): Build the Master Approved Drug -> Human Protein Target Universe
from Open Targets Platform's official AWS Open Data S3 mirror (eu-west-1).

Supports Open Targets 26.x (clinical_indication + maximumClinicalStage)
as well as legacy 24.x/25.x layouts.

Outputs:
  - data/approved_drug_targets.parquet  (drug x target x MoA polarity x GRCh38 ±500kb cis-window)
  - data/druggable_cis_genes.parquet    (unique human druggable genes + cis-mask coordinates)
  - data/known_indications.parquet      (drug -> disease + maxClinicalStage for novelty subtraction)
  - results/v1_audit/v1_01_universe_manifest.json
"""

import json
import re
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
RAW_OT.mkdir(parents=True, exist_ok=True)
AUDIT_DIR.mkdir(parents=True, exist_ok=True)

S3_BASE = "https://open-targets-public-data-releases.s3.eu-west-1.amazonaws.com"

DATASET_ALIASES = {
    "molecule": ["drug_molecule", "molecule"],
    "moa": ["drug_mechanism_of_action", "mechanism_of_action", "mechanismOfAction"],
    "target": ["target", "targets"],
    "indication": ["clinical_indication", "drug_indication", "indication"],
}

ANTAGONIST_TERMS = {
    "INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR",
    "INVERSE AGONIST", "DEGRADER", "ANTISENSE INHIBITOR", "RNAI INHIBITOR",
    "DISRUPTING AGENT", "SEQUESTERING AGENT", "NEGATIVE MODULATOR",
}
AGONIST_TERMS = {
    "AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "PARTIAL AGONIST",
    "OPENER", "STABILISER", "STABILIZER", "POSITIVE MODULATOR", "SUBSTRATE",
}


def s3_list(prefix: str, delimiter: str | None = None) -> tuple[list[str], list[str]]:
    """List common prefixes (folders) and object keys from a public S3 bucket via HTTPS."""
    prefixes: list[str] = []
    keys: list[str] = []
    token = None

    while True:
        params = {"list-type": "2", "prefix": prefix}
        if delimiter:
            params["delimiter"] = delimiter
        if token:
            params["continuation-token"] = token

        r = requests.get(S3_BASE, params=params, timeout=30)
        r.raise_for_status()
        root = ET.fromstring(r.text)

        for elem in root:
            tag = elem.tag.split("}")[-1]
            if tag == "CommonPrefixes":
                for child in elem:
                    if child.tag.split("}")[-1] == "Prefix" and child.text:
                        prefixes.append(child.text)
            elif tag == "Contents":
                for child in elem:
                    if child.tag.split("}")[-1] == "Key" and child.text:
                        keys.append(child.text)
            elif tag == "NextContinuationToken":
                token = elem.text

        truncated = any(
            elem.tag.split("}")[-1] == "IsTruncated" and elem.text == "true"
            for elem in root
        )
        if not truncated:
            break

    return prefixes, keys


def discover_s3_datasets() -> tuple[str, str, dict[str, str]]:
    top_prefixes, _ = s3_list("platform/", delimiter="/")
    versions = []
    for p in top_prefixes:
        m = re.match(r"^platform/(\d+)\.(\d+)/$", p)
        if m:
            versions.append(((int(m.group(1)), int(m.group(2))), p))

    if not versions:
        raise RuntimeError(f"No Open Targets releases found under {S3_BASE}/platform/: {top_prefixes}")

    versions.sort(key=lambda x: x[0], reverse=True)
    checked_diag = {}
    for (maj, min_), ver_prefix in versions[:3]:
        release_str = f"{maj}.{min_}"
        for sub in ["output/", "output/etl/parquet/"]:
            base_prefix = ver_prefix + sub
            sub_prefixes, _ = s3_list(base_prefix, delimiter="/")
            if not sub_prefixes:
                continue
            folder_map = {p[len(base_prefix):].rstrip("/"): p for p in sub_prefixes}
            checked_diag[base_prefix] = sorted(folder_map.keys())
            found = {}
            for key, aliases in DATASET_ALIASES.items():
                for a in aliases:
                    if a in folder_map:
                        found[key] = folder_map[a]
                        break
            if len(found) == len(DATASET_ALIASES):
                return release_str, base_prefix, found

    raise RuntimeError(
        "Could not find all 4 Parquet datasets in latest releases.\n"
        f"Discovered folders: {json.dumps(checked_diag, indent=2)}"
    )


def download_one(key: str, out_path: Path) -> int:
    if out_path.exists() and out_path.stat().st_size > 0:
        return out_path.stat().st_size
    url = f"{S3_BASE}/{key}"
    with requests.get(url, stream=True, timeout=120) as resp:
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


def download_s3_folder(dataset_key: str, prefix: str) -> Path:
    dest = RAW_OT / dataset_key
    dest.mkdir(parents=True, exist_ok=True)
    _, keys = s3_list(prefix)
    pq_keys = sorted([k for k in keys if k.endswith(".parquet")])
    if not pq_keys:
        raise RuntimeError(f"No .parquet files found at s3://{prefix}")

    print(f"[{dataset_key}] Downloading {len(pq_keys)} parquet part(s) from {prefix} ...")
    total_bytes = 0
    with ThreadPoolExecutor(max_workers=8) as pool:
        futures = {
            pool.submit(download_one, k, dest / Path(k).name): k for k in pq_keys
        }
        for fut in as_completed(futures):
            total_bytes += fut.result()
    print(f"[{dataset_key}] Ready ({total_bytes / (1024 * 1024):.1f} MB)")
    return dest


def get_cols(con: duckdb.DuckDBPyConnection, glob_path: str) -> dict[str, str]:
    rows = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{glob_path}')").fetchall()
    return {r[0]: r[1] for r in rows}


def pick_col(cols: dict[str, str], candidates: list[str], required: bool = True) -> str | None:
    lower_map = {k.lower(): k for k in cols}
    for c in candidates:
        if c in cols:
            return c
        if c.lower() in lower_map:
            return lower_map[c.lower()]
    if required:
        raise KeyError(f"None of {candidates} found in columns: {list(cols.keys())}")
    return None


def main():
    t0 = time.time()
    print("=== 1. Auto-discovering latest Open Targets release on AWS S3 (eu-west-1) ===")
    release_str, base_prefix, prefixes = discover_s3_datasets()
    print(f"Resolved Open Targets release: {release_str} ({base_prefix})")
    print(f"Matched datasets: {prefixes}")

    local_dirs = {}
    for key, prefix in prefixes.items():
        local_dirs[key] = download_s3_folder(key, prefix)

    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    globs = {k: str(v / "*.parquet") for k, v in local_dirs.items()}
    schemas = {k: get_cols(con, g) for k, g in globs.items()}
    for k, cols in schemas.items():
        print(f"Schema [{k}]: {list(cols.keys())[:20]} (total {len(cols)} cols)")

    # Map molecule columns across OT 24.x / 25.x / 26.x
    mol_cols = schemas["molecule"]
    mol_id = pick_col(mol_cols, ["id", "drugId"])
    mol_name = pick_col(mol_cols, ["name", "prefName"])
    drug_type_col = pick_col(mol_cols, ["drugType", "drug_type"], required=False)
    is_app_col = pick_col(mol_cols, ["isApproved", "is_approved"], required=False)
    stage_col = pick_col(
        mol_cols,
        ["maximumClinicalStage", "maximum_clinical_stage", "maxClinicalStage"],
        required=False,
    )
    phase_col = pick_col(
        mol_cols,
        ["maximumClinicalTrialPhase", "maximum_clinical_trial_phase"],
        required=False,
    )
    bbw_col = pick_col(mol_cols, ["blackBoxWarning", "black_box_warning"], required=False)
    wd_col = pick_col(mol_cols, ["hasBeenWithdrawn", "has_been_withdrawn"], required=False)

    if is_app_col:
        approved_expr = f"COALESCE({is_app_col}, FALSE)"
        stage_out_expr = f"CAST({stage_col} AS VARCHAR)" if stage_col else (
            f"CAST({phase_col} AS VARCHAR)" if phase_col else "'APPROVED'"
        )
    elif stage_col:
        approved_expr = f"UPPER(COALESCE(CAST({stage_col} AS VARCHAR), '')) = 'APPROVAL'"
        stage_out_expr = f"CAST({stage_col} AS VARCHAR)"
    elif phase_col:
        approved_expr = f"TRY_CAST({phase_col} AS DOUBLE) >= 4"
        stage_out_expr = f"CAST({phase_col} AS VARCHAR)"
    else:
        raise KeyError(f"Cannot identify approval column in molecule schema: {list(mol_cols.keys())}")

    moa_cols = schemas["moa"]
    chembl_col = pick_col(moa_cols, ["chemblIds", "chembl_ids"])
    targets_col = pick_col(moa_cols, ["targets", "target_ids"])
    moa_text_col = pick_col(moa_cols, ["mechanismOfAction", "mechanism_of_action"])
    action_col = pick_col(moa_cols, ["actionType", "action_type"])

    tgt_cols = schemas["target"]
    tgt_id = pick_col(tgt_cols, ["id"])
    sym_col = pick_col(tgt_cols, ["approvedSymbol", "approved_symbol"])
    biotype_col = pick_col(tgt_cols, ["biotype"])
    gloc_col = pick_col(tgt_cols, ["genomicLocation", "genomic_location"])

    if stage_col:
        mol_glob = globs["molecule"]
        stages = con.execute(
            f"SELECT CAST({stage_col} AS VARCHAR), COUNT(*) FROM read_parquet('{mol_glob}') GROUP BY 1 ORDER BY 2 DESC"
        ).fetchall()
        print("Distinct molecule stages:", stages)

    print("=== 2. Joining Approved Drugs -> Human Targets -> GRCh38 ±500 kb Cis-Windows ===")
    antag_sql = ", ".join(f"'{x}'" for x in sorted(ANTAGONIST_TERMS))
    ag_sql = ", ".join(f"'{x}'" for x in sorted(AGONIST_TERMS))

    con.execute(f"""
        CREATE TEMP TABLE approved_drugs AS
        SELECT
            {mol_id} AS drug_chembl_id,
            UPPER(TRIM({mol_name})) AS drug_name,
            {drug_type_col if drug_type_col else "'UNKNOWN'"} AS drug_type,
            {stage_out_expr} AS max_clinical_stage,
            ({approved_expr}) AS is_approved,
            {f"COALESCE({bbw_col}, FALSE)" if bbw_col else "FALSE"} AS black_box_warning,
            {f"COALESCE({wd_col}, FALSE)" if wd_col else "FALSE"} AS has_been_withdrawn
        FROM read_parquet('{globs["molecule"]}')
        WHERE ({approved_expr})
    """)

    con.execute(f"""
        CREATE TEMP TABLE moa_exploded AS
        WITH step1 AS (
            SELECT
                UNNEST({chembl_col}) AS drug_chembl_id,
                {targets_col} AS target_arr,
                {moa_text_col} AS mechanism_of_action,
                UPPER(TRIM(COALESCE({action_col}, 'UNKNOWN'))) AS action_type
            FROM read_parquet('{globs["moa"]}')
            WHERE {chembl_col} IS NOT NULL AND {targets_col} IS NOT NULL
        )
        SELECT DISTINCT
            drug_chembl_id,
            UNNEST(target_arr) AS ensembl_gene_id,
            mechanism_of_action,
            action_type
        FROM step1
    """)

    con.execute(f"""
        CREATE TEMP TABLE human_targets AS
        SELECT
            {tgt_id} AS ensembl_gene_id,
            {sym_col} AS gene_symbol,
            {biotype_col} AS biotype,
            CAST({gloc_col}.chromosome AS VARCHAR) AS chrom,
            CAST({gloc_col}.start AS BIGINT) AS gene_start,
            CAST({gloc_col}."end" AS BIGINT) AS gene_end,
            GREATEST(1, CAST({gloc_col}.start AS BIGINT) - 500000) AS cis_start_500kb,
            CAST({gloc_col}."end" AS BIGINT) + 500000 AS cis_end_500kb
        FROM read_parquet('{globs["target"]}')
        WHERE {gloc_col}.chromosome IN (
            '1','2','3','4','5','6','7','8','9','10','11','12',
            '13','14','15','16','17','18','19','20','21','22','X'
        )
    """)

    con.execute(f"""
        COPY (
            SELECT
                d.drug_chembl_id,
                d.drug_name,
                d.drug_type,
                d.black_box_warning,
                d.has_been_withdrawn,
                m.ensembl_gene_id,
                t.gene_symbol,
                t.biotype,
                t.chrom,
                t.gene_start,
                t.gene_end,
                t.cis_start_500kb,
                t.cis_end_500kb,
                m.mechanism_of_action,
                m.action_type,
                CASE
                    WHEN m.action_type IN ({antag_sql}) THEN -1
                    WHEN m.action_type IN ({ag_sql}) THEN 1
                    ELSE 0
                END AS moa_polarity
            FROM approved_drugs d
            JOIN moa_exploded m ON d.drug_chembl_id = m.drug_chembl_id
            JOIN human_targets t ON m.ensembl_gene_id = t.ensembl_gene_id
            ORDER BY t.chrom, t.gene_start, d.drug_name
        ) TO '{DATA_DIR / "approved_drug_targets.parquet"}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    con.execute(f"""
        COPY (
            SELECT
                ensembl_gene_id,
                gene_symbol,
                biotype,
                chrom,
                gene_start,
                gene_end,
                cis_start_500kb,
                cis_end_500kb,
                COUNT(DISTINCT drug_chembl_id) AS n_approved_drugs,
                STRING_AGG(DISTINCT drug_name, '; ' ORDER BY drug_name) AS approved_drugs_list,
                MIN(moa_polarity) AS min_polarity,
                MAX(moa_polarity) AS max_polarity
            FROM read_parquet('{DATA_DIR / "approved_drug_targets.parquet"}')
            GROUP BY 1,2,3,4,5,6,7,8
            ORDER BY chrom, gene_start
        ) TO '{DATA_DIR / "druggable_cis_genes.parquet"}' (FORMAT PARQUET, COMPRESSION ZSTD)
    """)

    # Handle both 26.x flat clinical_indication and legacy nested drug_indication
    ind_cols = schemas["indication"]
    ind_drug_col = pick_col(ind_cols, ["drugId", "drug_id", "moleculeId"], required=False)
    ind_dis_col = pick_col(ind_cols, ["diseaseId", "disease_id"], required=False)
    ind_stage_col = pick_col(
        ind_cols,
        ["maxClinicalStage", "max_clinical_stage", "maximumClinicalStage"],
        required=False,
    )
    legacy_app_col = pick_col(ind_cols, ["approvedIndications", "approved_indications"], required=False)

    n_known_ind = 0
    ind_stage_breakdown = {}
    if ind_drug_col and ind_dis_col:
        stage_sel = f"UPPER(COALESCE(CAST(i.{ind_stage_col} AS VARCHAR), 'UNKNOWN'))" if ind_stage_col else "'UNKNOWN'"
        con.execute(f"""
            COPY (
                SELECT DISTINCT
                    i.{ind_drug_col} AS drug_chembl_id,
                    d.drug_name,
                    i.{ind_dis_col} AS disease_id,
                    {stage_sel} AS max_clinical_stage
                FROM read_parquet('{globs["indication"]}') i
                JOIN approved_drugs d ON i.{ind_drug_col} = d.drug_chembl_id
                WHERE i.{ind_dis_col} IS NOT NULL
            ) TO '{DATA_DIR / "known_indications.parquet"}' (FORMAT PARQUET, COMPRESSION ZSTD)
        """)
        n_known_ind = con.execute(
            f"SELECT COUNT(*) FROM read_parquet('{DATA_DIR / 'known_indications.parquet'}')"
        ).fetchone()[0]
        ind_stage_breakdown = dict(con.execute(
            f"SELECT max_clinical_stage, COUNT(*) FROM read_parquet('{DATA_DIR / 'known_indications.parquet'}') GROUP BY 1 ORDER BY 2 DESC"
        ).fetchall())
    elif legacy_app_col:
        ind_id = pick_col(ind_cols, ["id"])
        con.execute(f"""
            COPY (
                SELECT DISTINCT
                    i.{ind_id} AS drug_chembl_id,
                    d.drug_name,
                    UNNEST(i.{legacy_app_col}) AS disease_id,
                    'APPROVAL' AS max_clinical_stage
                FROM read_parquet('{globs["indication"]}') i
                JOIN approved_drugs d ON i.{ind_id} = d.drug_chembl_id
                WHERE i.{legacy_app_col} IS NOT NULL
            ) TO '{DATA_DIR / "known_indications.parquet"}' (FORMAT PARQUET, COMPRESSION ZSTD)
        """)
        n_known_ind = con.execute(
            f"SELECT COUNT(*) FROM read_parquet('{DATA_DIR / 'known_indications.parquet'}')"
        ).fetchone()[0]
        ind_stage_breakdown = {"APPROVAL": n_known_ind}
    else:
        print(f"WARNING: Unrecognized indication schema {list(ind_cols.keys())}; skipping known_indications.parquet")

    stats = {
        "opentargets_release": release_str,
        "s3_source": f"{S3_BASE}/{base_prefix}",
        "dataset_prefixes": prefixes,
        "n_approved_drugs_total": con.execute("SELECT COUNT(*) FROM approved_drugs").fetchone()[0],
        "n_approved_drugs_with_human_target": con.execute(
            f"SELECT COUNT(DISTINCT drug_chembl_id) FROM read_parquet('{DATA_DIR / 'approved_drug_targets.parquet'}')"
        ).fetchone()[0],
        "n_unique_human_drug_targets": con.execute(
            f"SELECT COUNT(*) FROM read_parquet('{DATA_DIR / 'druggable_cis_genes.parquet'}')"
        ).fetchone()[0],
        "n_drug_target_pairs": con.execute(
            f"SELECT COUNT(*) FROM read_parquet('{DATA_DIR / 'approved_drug_targets.parquet'}')"
        ).fetchone()[0],
        "n_known_indication_pairs": n_known_ind,
        "indication_stage_breakdown": ind_stage_breakdown,
        "polarity_breakdown": dict(con.execute(
            f"SELECT CAST(moa_polarity AS VARCHAR), COUNT(*) FROM read_parquet('{DATA_DIR / 'approved_drug_targets.parquet'}') GROUP BY 1 ORDER BY 1"
        ).fetchall()),
        "elapsed_sec": round(time.time() - t0, 1),
    }

    manifest_path = AUDIT_DIR / "v1_01_universe_manifest.json"
    manifest_path.write_text(json.dumps(stats, indent=2))
    print("\n=== AUDIT MANIFEST ===")
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
