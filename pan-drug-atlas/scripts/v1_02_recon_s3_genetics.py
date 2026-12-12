#!/usr/bin/env python3
"""
Phase 1B (v1_02): Inventory Open Targets 26.12 Genetics/QTL/Warning Parquet folders on S3,
download lightweight ontology/warning/study metadata, and test DuckDB remote httpfs access.
"""

import json
import xml.etree.ElementTree as ET
from pathlib import Path
import duckdb
import requests

ROOT = Path("/workspaces/research/pan-drug-atlas")
RAW_OT = ROOT / "data" / "raw_ot"
AUDIT_DIR = ROOT / "results" / "v1_audit"
S3_BASE = "https://open-targets-public-data-releases.s3.eu-west-1.amazonaws.com"
BASE_PREFIX = "platform/26.12/output/"

INSPECT_KEYWORDS = (
    "disease", "warning", "study", "credible", "coloc", "l2g",
    "variant", "pharmaco", "biosample", "known_drug", "drug_",
)


def s3_list_objects(prefix: str, delimiter: str | None = None, max_pages: int = 5):
    prefixes = []
    objects = []
    token = None
    pages = 0
    truncated = False

    while pages < max_pages:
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
        pages += 1
        if not truncated:
            break

    return prefixes, objects, truncated


def download_folder(name: str, obj_list: list[tuple[str, int]]) -> Path:
    dest = RAW_OT / name
    dest.mkdir(parents=True, exist_ok=True)
    pq_objs = [(k, sz) for k, sz in obj_list if k.endswith(".parquet")]
    for key, _ in pq_objs:
        out_path = dest / Path(key).name
        if out_path.exists() and out_path.stat().st_size > 0:
            continue
        url = f"{S3_BASE}/{key}"
        with requests.get(url, stream=True, timeout=120) as resp:
            resp.raise_for_status()
            tmp = out_path.with_suffix(".tmp")
            with open(tmp, "wb") as f:
                for chunk in resp.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        f.write(chunk)
            tmp.rename(out_path)
    return dest


def main():
    print("=== 1. Listing all folders in Open Targets 26.12 ===")
    prefixes, _, _ = s3_list_objects(BASE_PREFIX, delimiter="/", max_pages=3)
    folders = sorted([p[len(BASE_PREFIX):].rstrip("/") for p in prefixes])
    print(f"Found {len(folders)} folders:")
    print(", ".join(folders))

    print("\n=== 2. Measuring key Genetics / QTL / Safety folders ===")
    inventory = {}
    folder_objects = {}
    for folder in folders:
        if any(kw in folder.lower() for kw in INSPECT_KEYWORDS):
            _, objs, trunc = s3_list_objects(f"{BASE_PREFIX}{folder}/", max_pages=5)
            pq_objs = [(k, sz) for k, sz in objs if k.endswith(".parquet")]
            total_mb = sum(sz for _, sz in pq_objs) / (1024 * 1024)
            inventory[folder] = {
                "n_parquet_files": len(pq_objs),
                "total_mb": round(total_mb, 2),
                "truncated_listing": trunc,
                "sample_key": pq_objs[0][0] if pq_objs else None,
            }
            folder_objects[folder] = pq_objs
            flag = "+" if trunc else ""
            print(f"  {folder:35s} | {len(pq_objs):4d}{flag} files | {total_mb:8.1f}{flag} MB")

    con = duckdb.connect()
    con.execute("SET memory_limit='2GB';")
    con.execute("SET threads=4;")

    print("\n=== 3. Downloading lightweight metadata tables (<150 MB) ===")
    wanted_small = ["disease", "drug_warning", "study", "biosample"]
    downloaded = {}
    for name in wanted_small:
        if name in inventory and inventory[name]["n_parquet_files"] > 0:
            if not inventory[name]["truncated_listing"] and inventory[name]["total_mb"] <= 150:
                print(f"Downloading [{name}] ({inventory[name]['total_mb']} MB)...")
                downloaded[name] = download_folder(name, folder_objects[name])
            else:
                print(f"Skipping local download of [{name}] ({inventory[name]['total_mb']} MB — too large)")

    for name, path in downloaded.items():
        glob_str = str(path / "*.parquet")
        cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{glob_str}')").fetchall()]
        cnt = con.execute(f"SELECT COUNT(*) FROM read_parquet('{glob_str}')").fetchone()[0]
        print(f"  Local [{name}]: {cnt:,} rows | cols={cols[:18]}")

    if "study" in downloaded:
        study_glob = str(downloaded["study"] / "*.parquet")
        cols = {r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{study_glob}')").fetchall()}
        print("\n=== 4. Study Catalog Breakdown (GWAS vs pQTL vs eQTL & Projects) ===")
        if "studyType" in cols:
            st = con.execute(
                f"SELECT studyType, COUNT(*) FROM read_parquet('{study_glob}') GROUP BY 1 ORDER BY 2 DESC"
            ).fetchall()
            print("  By studyType:", st)
        if "projectId" in cols:
            pr = con.execute(
                f"SELECT projectId, studyType, COUNT(*) FROM read_parquet('{study_glob}') GROUP BY 1, 2 ORDER BY 3 DESC LIMIT 20"
            ).fetchall()
            print("  Top 20 projectId x studyType:")
            for row in pr:
                print("   ", row)

    print("\n=== 5. Testing DuckDB httpfs Direct Remote Parquet Scan ===")
    httpfs_ok = False
    test_folder = next((k for k in ["colocalisation_coloc", "l2g_prediction", "credible_set", "drug_warning"] if k in inventory and inventory[k]["sample_key"]), None)
    if test_folder:
        sample_url = f"{S3_BASE}/{inventory[test_folder]['sample_key']}"
        try:
            con.execute("INSTALL httpfs; LOAD httpfs;")
            rcols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{sample_url}')").fetchall()]
            rcnt = con.execute(f"SELECT COUNT(*) FROM read_parquet('{sample_url}')").fetchone()[0]
            httpfs_ok = True
            print(f"  SUCCESS on remote [{test_folder}] part 0 ({rcnt:,} rows)")
            print(f"  Remote schema: {rcols}")
        except Exception as e:
            print(f"  httpfs test failed: {e}")

    out_path = AUDIT_DIR / "v1_02_s3_genetics_inventory.json"
    out_path.write_text(json.dumps({
        "all_folders": folders,
        "measured_folders": inventory,
        "downloaded_local": {k: str(v) for k, v in downloaded.items()},
        "duckdb_httpfs_ok": httpfs_ok,
    }, indent=2))
    print(f"\nSaved inventory to {out_path}")


if __name__ == "__main__":
    main()
