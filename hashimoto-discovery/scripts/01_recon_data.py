import gzip
import io
import re
import requests
import pandas as pd

print("==========================================")
print("1. CHECKING 2026 AIHT GWAS (GCST90837324)")
print("==========================================")
gwas_url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90837001-GCST90838000/GCST90837324/"
r = requests.get(gwas_url, timeout=30)
print(f"EBI FTP Status: {r.status_code}")
if r.status_code == 200:
    files = sorted(set(re.findall(r'href="([^"?/][^"]*)"', r.text)))
    print("Available GWAS files:", files)
    harm_r = requests.get(gwas_url + "harmonised/", timeout=30)
    if harm_r.status_code == 200:
        harm_files = sorted(set(re.findall(r'href="([^"?/][^"]*)"', harm_r.text)))
        print("Harmonised files:", harm_files)
else:
    api_r = requests.get("https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90837324", timeout=30)
    print("GWAS API fallback status:", api_r.status_code)
    if api_r.status_code == 200:
        data = api_r.json()
        print("Full sumstats available:", data.get("fullPvalueSet"))

print("\n==========================================")
print("2. INSPECTING THYROID scRNA-SEQ (GSE184362)")
print("==========================================")
geo_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184362/matrix/GSE184362_series_matrix.txt.gz"
gr = requests.get(geo_url, timeout=60)
print(f"NCBI GEO Status: {gr.status_code}")

if gr.status_code == 200:
    with gzip.open(io.BytesIO(gr.content), "rt", encoding="utf-8", errors="ignore") as f:
        lines = [line.strip() for line in f if line.startswith("!Sample_")]

    meta = {}
    char_idx = 0
    for line in lines:
        parts = [p.strip('"') for p in line.split("\t")]
        key = parts[0]
        vals = parts[1:]
        if key in ["!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1"]:
            meta[key.replace("!Sample_", "")] = vals
        elif key == "!Sample_characteristics_ch1":
            meta[f"char_{char_idx}"] = vals
            char_idx += 1

    df = pd.DataFrame(meta)
    df.to_csv("results/tables/GSE184362_samples.csv", index=False)
    print(df.to_string(index=False))
    print("\nSaved sample manifest to results/tables/GSE184362_samples.csv")
