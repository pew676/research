import re
import requests
import pandas as pd

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

print("==========================================")
print("1. VERIFYING 2026 NATURE GENETICS HT GWAS (GCST90627771)")
print("==========================================")
gwas_url = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90627001-GCST90628000/GCST90627771/"
r = requests.get(gwas_url, timeout=30)
print(f"EBI FTP Status: {r.status_code}")
if r.status_code == 200:
    files = sorted(set(re.findall(r'href="([^"?/][^"]*)"', r.text)))
    print("Files:", files)
    for fn in files:
        if fn.endswith((".tsv.gz", ".h.tsv.gz", ".txt.gz")):
            h = requests.head(gwas_url + fn, timeout=20)
            size_mb = int(h.headers.get("Content-Length", 0)) / (1024 * 1024)
            print(f"  -> {fn}: {size_mb:.1f} MB")

print("\n==========================================")
print("2. PULLING GENETICALLY SUPPORTED HT TARGETS (OPEN TARGETS)")
print("==========================================")
q_targets = """
query HTTargets($efoId: String!) {
  disease(efoId: $efoId) {
    id
    name
    associatedTargets(page: {index: 0, size: 500}) {
      count
      rows {
        score
        target {
          id
          approvedSymbol
          approvedName
        }
        datatypeScores {
          id
          score
        }
      }
    }
  }
}
"""
resp = requests.post(OT_URL, json={"query": q_targets, "variables": {"efoId": "MONDO_0007699"}}, timeout=60).json()
if "errors" in resp:
    print("GraphQL Error:", resp["errors"])
    raise SystemExit(1)

disease = resp["data"]["disease"]
rows = disease["associatedTargets"]["rows"]
print(f"Disease: {disease['name']} | Total targets indexed: {disease['associatedTargets']['count']} (fetched {len(rows)})")

target_records = []
for row in rows:
    dt = {d["id"]: d["score"] for d in row["datatypeScores"]}
    gen_score = dt.get("genetic_association", 0.0)
    if gen_score > 0:
        target_records.append({
            "ensembl_id": row["target"]["id"],
            "gene": row["target"]["approvedSymbol"],
            "name": row["target"]["approvedName"],
            "overall_score": round(row["score"], 4),
            "genetic_score": round(gen_score, 4),
            "known_drug_score": round(dt.get("known_drug", 0.0), 4),
            "literature_score": round(dt.get("literature", 0.0), 4),
        })

df_targets = pd.DataFrame(target_records).sort_values("genetic_score", ascending=False)
df_targets.to_csv("results/tables/ht_genetic_targets.csv", index=False)
print(f"Genetically supported targets found: {len(df_targets)}")
print("\nTop 20 Genetically Supported Hashimoto's Targets:")
print(df_targets.head(20)[["gene", "genetic_score", "overall_score", "name"]].to_string(index=False))

print("\n==========================================")
print("3. SCREENING APPROVED DRUGS ON GENETIC HT TARGETS")
print("==========================================")
q_drugs = """
query TargetDrugs($ids: [String!]!) {
  targets(ensemblIds: $ids) {
    id
    approvedSymbol
    knownDrugs(size: 100) {
      rows {
        phase
        mechanismOfAction
        disease {
          name
        }
        drug {
          id
          name
          drugType
          maximumClinicalTrialPhase
          isApproved
          hasBeenWithdrawn
          blackBoxWarning
        }
      }
    }
  }
}
"""

top_ids = df_targets["ensembl_id"].tolist()[:150]
drug_rows = []
for i in range(0, len(top_ids), 25):
    batch = top_ids[i:i+25]
    dr = requests.post(OT_URL, json={"query": q_drugs, "variables": {"ids": batch}}, timeout=60).json()
    if "errors" in dr:
        print("Drug Query Error:", dr["errors"])
        break
    for t in dr["data"]["targets"]:
        kd = t.get("knownDrugs")
        if not kd or not kd.get("rows"):
            continue
        gene = t["approvedSymbol"]
        gen_sc = df_targets.loc[df_targets["gene"] == gene, "genetic_score"].values[0]
        for r_item in kd["rows"]:
            d = r_item["drug"]
            if d.get("isApproved") or (d.get("maximumClinicalTrialPhase") or 0) >= 4:
                drug_rows.append({
                    "gene": gene,
                    "genetic_score": gen_sc,
                    "drug_name": d["name"],
                    "chembl_id": d["id"],
                    "drug_type": d.get("drugType"),
                    "moa": r_item.get("mechanismOfAction"),
                    "black_box": d.get("blackBoxWarning"),
                    "withdrawn": d.get("hasBeenWithdrawn"),
                    "approved_for": r_item["disease"]["name"] if r_item.get("disease") else "",
                })

df_drugs = pd.DataFrame(drug_rows)
if not df_drugs.empty:
    # Deduplicate to one row per (gene, drug) keeping combined indications
    df_dedup = (
        df_drugs.groupby(["gene", "genetic_score", "drug_name", "chembl_id", "drug_type", "moa", "black_box", "withdrawn"], dropna=False)["approved_for"]
        .apply(lambda s: "; ".join(sorted(set(x for x in s if x))[:3]))
        .reset_index()
        .sort_values(["genetic_score", "black_box"], ascending=[False, True])
    )
    df_dedup.to_csv("results/tables/ht_approved_drug_candidates.csv", index=False)

    # Filter specifically for SAFE small-molecule repurposing candidates
    safe = df_dedup[
        (df_dedup["drug_type"] == "Small molecule") &
        (df_dedup["black_box"] == False) &
        (df_dedup["withdrawn"] == False)
    ]
    safe.to_csv("results/tables/ht_safe_small_molecule_candidates.csv", index=False)
    print(f"Total approved drug-target pairs: {len(df_dedup)}")
    print(f"SAFE small-molecule candidates (no black box, not withdrawn): {len(safe)}")
    print("\nTop 25 SAFE Small-Molecule Candidates on Genetic HT Targets:")
    print(safe.head(25)[["gene", "genetic_score", "drug_name", "moa", "approved_for"]].to_string(index=False))
else:
    print("No approved drug rows returned.")

print("\n==========================================")
print("4. CHECKING GSE184362 PARATUMOR FILE SIZES")
print("==========================================")
geo_suppl = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184362/suppl/"
gs = requests.get(geo_suppl, timeout=30)
print(f"GSE184362 suppl status: {gs.status_code}")
if gs.status_code == 200:
    sfiles = sorted(set(re.findall(r'href="([^"?/][^"]*)"', gs.text)))
    for fn in sfiles:
        h = requests.head(geo_suppl + fn, timeout=20)
        size_mb = int(h.headers.get("Content-Length", 0)) / (1024 * 1024)
        print(f"  -> {fn}: {size_mb:.1f} MB")

paratumors = ["GSM5585103", "GSM5585105", "GSM5585108", "GSM5585113", "GSM5585118", "GSM5585120"]
print("\nChecking individual GSM supplementary folders (first sample test):")
gsm_url = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5585nnn/GSM5585103/suppl/"
g1 = requests.get(gsm_url, timeout=30)
print(f"GSM5585103 suppl status: {g1.status_code}")
if g1.status_code == 200:
    gfiles = sorted(set(re.findall(r'href="([^"?/][^"]*)"', g1.text)))
    for fn in gfiles:
        h = requests.head(gsm_url + fn, timeout=20)
        size_mb = int(h.headers.get("Content-Length", 0)) / (1024 * 1024)
        print(f"  -> {fn}: {size_mb:.1f} MB")
