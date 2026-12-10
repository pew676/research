import time
import requests
import pandas as pd

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

def gql(query, variables=None):
    r = requests.post(OT_URL, json={"query": query, "variables": variables or {}}, timeout=60)
    data = r.json()
    if "errors" in data:
        raise RuntimeError(f"GraphQL Error: {data['errors']}")
    return data["data"]

def unwrap_type(t):
    while t and t.get("ofType"):
        t = t["ofType"]
    return t["name"] if t else None

def get_type_fields(type_name):
    q = """
    query TypeFields($name: String!) {
      __type(name: $name) {
        fields {
          name
          args { name }
          type { kind name ofType { kind name ofType { kind name ofType { kind name } } } }
        }
      }
    }
    """
    res = gql(q, {"name": type_name})["__type"]
    if not res or not res.get("fields"):
        return {}
    return {f["name"]: f for f in res["fields"]}

print("==========================================")
print("1. AUTO-DETECTING LIVE OPEN TARGETS SCHEMA")
print("==========================================")
target_fields = get_type_fields("Target")
cand_field = "drugAndClinicalCandidates" if "drugAndClinicalCandidates" in target_fields else "knownDrugs"
cand_type = unwrap_type(target_fields[cand_field]["type"])
cand_args = [a["name"] for a in target_fields[cand_field].get("args", [])]
print(f"Using Target.{cand_field} (type={cand_type}, args={cand_args})")

page_fields = get_type_fields(cand_type)
row_type = unwrap_type(page_fields["rows"]["type"])
row_fields = get_type_fields(row_type)
print(f"Row type={row_type} | fields={list(row_fields.keys())}")

drug_type_name = unwrap_type(row_fields["drug"]["type"])
drug_fields = get_type_fields(drug_type_name)

# Pick only fields confirmed to exist on Drug and Row
want_drug = [f for f in ["id", "name", "drugType", "isApproved", "hasBeenWithdrawn", "blackBoxWarning", "maximumClinicalTrialPhase", "yearOfFirstApproval"] if f in drug_fields]
has_moa = "mechanismsOfAction" in drug_fields
row_scalars = [f for f in ["maxClinicalStage", "phase", "status", "mechanismOfAction"] if f in row_fields]
has_diseases = "diseases" in row_fields
has_disease = "disease" in row_fields

# Build exact valid GraphQL query dynamically
arg_str = ""
if "page" in cand_args:
    arg_str = "(page: {index: 0, size: 100})"
elif "size" in cand_args:
    arg_str = "(size: 100)"

disease_block = ""
if has_diseases:
    dis_elem = unwrap_type(row_fields["diseases"]["type"])
    dis_f = get_type_fields(dis_elem)
    if "disease" in dis_f:
        disease_block = "diseases { disease { name } }"
    elif "name" in dis_f:
        disease_block = "diseases { name }"
elif has_disease:
    disease_block = "disease { name }"

moa_block = ""
if has_moa:
    moa_block = "mechanismsOfAction { rows { mechanismOfAction actionType targets { approvedSymbol } } }"

query = f"""
query TargetDrugs($ids: [String!]!) {{
  targets(ensemblIds: $ids) {{
    id
    approvedSymbol
    {cand_field}{arg_str} {{
      count
      rows {{
        {" ".join(row_scalars)}
        {disease_block}
        drug {{
          {" ".join(want_drug)}
          {moa_block}
        }}
      }}
    }}
  }}
}}
"""

print("\n==========================================")
print("2. SCREENING ALL 450 GENETIC HT TARGETS")
print("==========================================")
df_targets = pd.read_csv("results/tables/ht_genetic_targets.csv")
score_map = dict(zip(df_targets["gene"], df_targets["genetic_score"]))
all_ids = df_targets["ensembl_id"].tolist()

records = []
for i in range(0, len(all_ids), 25):
    batch = all_ids[i:i+25]
    data = gql(query, {"ids": batch})
    for t in data["targets"]:
        gene = t["approvedSymbol"]
        block = t.get(cand_field)
        if not block or not block.get("rows"):
            continue
        for row in block["rows"]:
            d = row.get("drug") or {}
            is_app = d.get("isApproved")
            max_phase = d.get("maximumClinicalTrialPhase")
            stage = str(row.get("maxClinicalStage", "")).upper()
            approved_flag = (is_app is True) or (max_phase is not None and max_phase >= 4) or ("APPROVAL" in stage)
            if not approved_flag:
                continue

            # Extract mechanism & action type specifically for this gene if possible
            moa_list, act_list = [], []
            if d.get("mechanismsOfAction") and d["mechanismsOfAction"].get("rows"):
                for m in d["mechanismsOfAction"]["rows"]:
                    t_syms = [x["approvedSymbol"] for x in (m.get("targets") or [])]
                    if not t_syms or gene in t_syms:
                        if m.get("mechanismOfAction"):
                            moa_list.append(m["mechanismOfAction"])
                        if m.get("actionType"):
                            act_list.append(m["actionType"])
            if not moa_list and row.get("mechanismOfAction"):
                moa_list.append(row["mechanismOfAction"])

            # Extract indications
            inds = []
            if has_diseases and row.get("diseases"):
                for x in row["diseases"]:
                    if isinstance(x, dict):
                        nm = x.get("name") or (x.get("disease") or {}).get("name")
                        if nm:
                            inds.append(nm)
            elif has_disease and row.get("disease"):
                inds.append(row["disease"].get("name", ""))

            records.append({
                "gene": gene,
                "genetic_score": score_map.get(gene, 0.0),
                "drug_name": d.get("name"),
                "chembl_id": d.get("id"),
                "drug_type": d.get("drugType"),
                "first_approved": d.get("yearOfFirstApproval"),
                "action_type": "; ".join(sorted(set(act_list))),
                "moa": "; ".join(sorted(set(moa_list))),
                "black_box": d.get("blackBoxWarning"),
                "withdrawn": d.get("hasBeenWithdrawn"),
                "indications": "; ".join(sorted(set(inds))[:3]),
            })
    time.sleep(0.15)

df = pd.DataFrame(records)
if df.empty:
    print("No approved drugs matched—printing diagnostic sample.")
    raise SystemExit(0)

# Deduplicate to one row per (gene, drug)
df = (
    df.groupby(["gene", "genetic_score", "drug_name", "chembl_id", "drug_type", "first_approved", "action_type", "moa", "black_box", "withdrawn"], dropna=False)["indications"]
    .apply(lambda s: "; ".join(sorted(set(x for x in s if x))[:3]))
    .reset_index()
    .sort_values(["genetic_score", "black_box", "first_approved"], ascending=[False, True, True])
)
df.to_csv("results/tables/ht_all_approved_genetic_drugs.csv", index=False)

# Filter 1: SAFE, NON-WITHDRAWN, NO BLACK-BOX SMALL MOLECULES (prime off-patent repurposing pool)
safe_sm = df[
    (df["drug_type"] == "Small molecule") &
    (df["black_box"] == False) &
    (df["withdrawn"] == False)
].copy()
safe_sm.to_csv("results/tables/ht_safe_small_molecule_candidates.csv", index=False)

# Filter 2: SAFE BIOLOGICS / PEPTIDES (secondary check)
safe_bio = df[
    (df["drug_type"] != "Small molecule") &
    (df["black_box"] == False) &
    (df["withdrawn"] == False)
].copy()

print(f"Total approved drug-target pairs across 450 HT genes: {len(df)} (spanning {df['gene'].nunique()} unique genes)")
print(f"SAFE small-molecule pairs (no black box, not withdrawn): {len(safe_sm)} (spanning {safe_sm['gene'].nunique()} unique genes)")
print(f"SAFE biologic/other pairs (no black box, not withdrawn): {len(safe_bio)}")

print("\n=== TOP 35 SAFE SMALL-MOLECULE REPURPOSING CANDIDATES ===")
cols = ["gene", "genetic_score", "drug_name", "first_approved", "action_type", "moa"]
print(safe_sm.head(35)[cols].to_string(index=False))

print("\n=== TOP 15 SAFE NON-SMALL-MOLECULE CANDIDATES (FOR COMPARISON) ===")
print(safe_bio.head(15)[cols].to_string(index=False))

print("\nSaved full tables to results/tables/ht_all_approved_genetic_drugs.csv and ht_safe_small_molecule_candidates.csv")
