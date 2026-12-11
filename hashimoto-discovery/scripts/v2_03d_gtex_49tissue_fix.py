import requests
import pandas as pd

print("=== TRUE GTEx v8 49-TISSUE SPECIFICITY & ALL-GENE PLEIOTROPY CHECK ===")
rows = []
for lbl, vid, ensg in [
    ("NR3C2_rs28435578", "chr4_148725386_T_C_b38", "ENSG00000151623.14"),
    ("S1PR4_rs61731111", "chr19_3179519_C_T_b38",  "ENSG00000125910.5"),
]:
    r = requests.get(
        "https://gtexportal.org/api/v2/association/singleTissueEqtl",
        params={"variantId": vid, "datasetId": "gtex_v8", "itemsPerPage": 250},
        timeout=30,
    ).json()
    data = r.get("data", [])
    print(f"\n[{lbl} | {vid}] Total significant GTEx v8 variant-gene-tissue pairs: {len(data)}")
    for d in sorted(data, key=lambda x: float(x.get("pValue", 1.0))):
        rec = {
            "query": lbl,
            "variantId": vid,
            "geneSymbol": d.get("geneSymbol"),
            "gencodeId": d.get("gencodeId"),
            "tissue": d.get("tissueSiteDetailId"),
            "nes": round(float(d.get("nes", 0.0)), 4),
            "pValue": f"{float(d.get('pValue', 1.0)):.2e}",
        }
        rows.append(rec)
        print(f"  {str(rec['geneSymbol']):18s} | {str(rec['tissue']):32s} | NES={rec['nes']:+.4f} | p={rec['pValue']}")

pd.DataFrame(rows).to_csv("results/v2_audit/gtex_49tissue_verified.csv", index=False)
print("\nSaved -> results/v2_audit/gtex_49tissue_verified.csv")
