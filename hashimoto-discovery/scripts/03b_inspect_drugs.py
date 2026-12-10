import pandas as pd
import requests

# 1. Inspect the 100 drug-target pairs already saved
df = pd.read_csv("results/tables/ht_all_approved_genetic_drugs.csv")
print(f"Loaded {len(df)} approved pairs across {df['gene'].nunique()} unique genetic HT targets.")
print("\nUnique values in safety/type columns:")
for col in ["drug_type", "black_box", "withdrawn", "action_type"]:
    print(f"  {col}: {df[col].unique().tolist()[:10]}")

# Fix filter: treat NaN/None as False (not flagged)
safe_sm = df[
    (df["drug_type"].fillna("").str.lower() == "small molecule") &
    (df["black_box"] != True) &
    (df["withdrawn"] != True)
].sort_values(["genetic_score", "first_approved"], ascending=[False, True])

safe_sm.to_csv("results/tables/ht_safe_small_molecule_candidates.csv", index=False)

print(f"\n=== FIXED SAFE SMALL-MOLECULE COUNT: {len(safe_sm)} (across {safe_sm['gene'].nunique()} genes) ===")
cols = ["gene", "genetic_score", "drug_name", "first_approved", "action_type", "moa", "indications"]
pd.set_option("display.max_rows", 120)
pd.set_option("display.max_colwidth", 45)
pd.set_option("display.width", 180)
print(safe_sm[cols].to_string(index=False))

print("\n=== ALL OTHER APPROVED CANDIDATES (BIOLOGICS / BLACK-BOX / OTHER) ===")
other = df[~df.index.isin(safe_sm.index)].sort_values("genetic_score", ascending=False)
print(other[["gene", "genetic_score", "drug_name", "drug_type", "black_box", "action_type", "moa"]].to_string(index=False))
