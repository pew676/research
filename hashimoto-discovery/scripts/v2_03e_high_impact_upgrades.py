import os
import json
import time
import socket
import requests
import numpy as np
import pandas as pd
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v2_audit", exist_ok=True)
os.makedirs("data/snapshots", exist_ok=True)
HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}

# ==============================================================================
# UPGRADE A: FINNGEN R12 FULL PHEWAS (THYROID AXIS + AUTOIMMUNE + CARDIOMETABOLIC)
# ==============================================================================
print("=== UPGRADE A: FINNGEN R12 PHEWAS (THYROID AXIS + AUTOIMMUNE + CV) ===", flush=True)
WANT_PHENO_KEYS = [
    "E4_HYTHY_AI_STRICT", "E4_HYTHYNAS", "E4_GRAVES_STRICT", "E4_THYROTOX",
    "E4_THYROIDIT", "E4_GOITRE", "E4_THYROID", "AUTOIMMUNE",
    "T1D", "T1D_STRICT", "M13_RHEUMA", "RHEUMA_SEROPOS_OTH", "K11_IBD_STRICT",
    "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC", "M13_SLE", "G6_MS",
    "L12_PSORIASIS", "L12_VITILIGO", "I9_HYPTENS", "I9_HEARTFAIL", "I9_AF",
]

fg_rows = []
for lbl, vstr in [("NR3C2_rs28435578", "4-148725386-T-C"), ("S1PR4_rs61731111", "19-3179519-C-T")]:
    try:
        r = requests.get(f"https://r12.finngen.fi/api/variant/{vstr}", timeout=45)
        if r.status_code == 200:
            data = r.json()
            with open(f"data/snapshots/finngen_r12_pheweb_{lbl}.json", "w") as f:
                json.dump(data, f)
            phenos = data.get("phenos", [])
            print(f"\n  [{lbl} | {vstr}] Retrieved {len(phenos)} FinnGen R12 endpoints:", flush=True)
            # Show top 10 overall + all targeted thyroid/autoimmune/CV endpoints
            top_p = sorted(phenos, key=lambda x: float(x.get("pval") or 1.0))[:10]
            top_codes = {x.get("phenocode") for x in top_p}
            for ph in phenos:
                code = ph.get("phenocode", "")
                if code in WANT_PHENO_KEYS or code in top_codes:
                    b = ph.get("beta")
                    se = ph.get("sebeta")
                    pv = ph.get("pval")
                    fg_rows.append({
                        "variant": lbl, "phenocode": code,
                        "phenostring": str(ph.get("phenostring", ""))[:55],
                        "n_cases": ph.get("num_cases"), "n_ctrls": ph.get("num_controls"),
                        "beta": round(float(b), 4) if b is not None else np.nan,
                        "se": round(float(se), 4) if se is not None else np.nan,
                        "OR": round(float(np.exp(float(b))), 3) if b is not None else np.nan,
                        "pval": f"{float(pv):.2e}" if pv is not None else "NA",
                        "is_top10": code in top_codes,
                    })
        else:
            print(f"  FinnGen PheWeb HTTP {r.status_code} for {vstr}", flush=True)
    except Exception as e:
        print(f"  FinnGen PheWeb note for {lbl}: {e}", flush=True)

df_fg_phe = pd.DataFrame(fg_rows)
if not df_fg_phe.empty:
    df_fg_phe = df_fg_phe.drop_duplicates(subset=["variant", "phenocode"])
    df_fg_phe.to_csv("results/v2_audit/finngen_r12_phewas_specificity.csv", index=False)
    for lbl in df_fg_phe["variant"].unique():
        sub = df_fg_phe[df_fg_phe["variant"] == lbl].copy()
        sub["_p"] = pd.to_numeric(sub["pval"], errors="coerce")
        print(f"\n  --- {lbl} Selected + Top-10 FinnGen R12 Endpoints ---", flush=True)
        print(sub.sort_values("_p").drop(columns=["_p", "variant"]).to_string(index=False), flush=True)

# ==============================================================================
# UPGRADE B: MULTI-ANCESTRY ALLELE FREQUENCIES (gnomAD v4 GraphQL API)
# ==============================================================================
print("\n=== UPGRADE B: gnomAD v4 MULTI-ANCESTRY ALLELE FREQUENCIES ===", flush=True)
GNOMAD_URL = "https://gnomad.broadinstitute.org/api"
q_gnomad = """
query VarFreq($vid: String!, $ds: DatasetId!) {
  variant(variantId: $vid, dataset: $ds) {
    variant_id
    rsids
    exome { ac an populations { id ac an } }
    genome { ac an populations { id ac an } }
  }
}
"""
gn_rows = []
for lbl, vid in [("NR3C2_rs28435578", "4-148725386-T-C"), ("S1PR4_rs61731111", "19-3179519-C-T")]:
    try:
        r = requests.post(GNOMAD_URL, json={"query": q_gnomad, "variables": {"vid": vid, "ds": "gnomad_r4"}}, timeout=45).json()
        v = (r.get("data") or {}).get("variant") or {}
        # Prefer genome for non-coding NR3C2, exome+genome combined for coding S1PR4
        for src in ["genome", "exome"]:
            blk = v.get(src)
            if not blk or not blk.get("populations"):
                continue
            for pop in blk["populations"]:
                pid = pop["id"]
                if "_" in pid:  # Skip sex-split subpops (XX/XY) to keep clean ancestry totals
                    continue
                ac, an = int(pop["ac"]), int(pop["an"])
                if an > 0:
                    gn_rows.append({
                        "variant": lbl, "source": src, "ancestry": pid,
                        "AC": ac, "AN": an, "AF": round(ac / an, 5), "AF_pct": round(ac / an * 100, 2)
                    })
    except Exception as e:
        print(f"  gnomAD v4 note for {lbl}: {e}", flush=True)

df_gn = pd.DataFrame(gn_rows)
if not df_gn.empty:
    df_gn.to_csv("results/v2_audit/gnomad_v4_multiancestry_af.csv", index=False)
    print(df_gn.to_string(index=False), flush=True)

# ==============================================================================
# UPGRADE C: S1PR4 p.Arg243Cys STRUCTURAL TOPOLOGY, ALPHAMISSENSE & PDB CHECK
# ==============================================================================
print("\n=== UPGRADE C: S1PR4 (O95977) 3D STRUCTURAL TOPOLOGY & ALPHAMISSENSE ===", flush=True)
# 1. UniProt O95977 domain / transmembrane annotation around residue 243
try:
    up = requests.get("https://rest.uniprot.org/uniprotkb/O95977.json", timeout=30).json()
    seq = up.get("sequence", {}).get("value", "")
    print(f"  UniProt O95977 length={len(seq)} aa | Residue 243={seq[242] if len(seq)>=243 else '?'} | Window [233..253]={seq[232:253]}", flush=True)
    up_feats = []
    for ft in up.get("features", []):
        ftype = ft.get("type", "")
        if ftype in ("Transmembrane", "Topological domain", "Domain", "Mutagenesis", "Natural variant", "Disulfide bond", "Active site", "Binding site"):
            loc = ft.get("location", {})
            st = (loc.get("start") or {}).get("value")
            en = (loc.get("end") or {}).get("value")
            desc = ft.get("description", "")
            if st is not None and en is not None:
                hits_243 = (st <= 243 <= en)
                up_feats.append({"type": ftype, "start": st, "end": en, "desc": desc, "contains_R243": hits_243})
    df_up = pd.DataFrame(up_feats)
    df_up.to_csv("results/v2_audit/s1pr4_uniprot_topology.csv", index=False)
    print("  Topological & Transmembrane Domains of Human S1PR4 (O95977):", flush=True)
    print(df_up[df_up["type"].isin(["Transmembrane", "Topological domain"])].to_string(index=False), flush=True)
except Exception as e:
    print(f"  UniProt note: {e}", flush=True)

# 2. Ensembl VEP AlphaMissense + CADD + SIFT + PolyPhen for rs61731111
try:
    vep = requests.get(
        "https://rest.ensembl.org/vep/human/id/rs61731111",
        params={"CADD": 1, "AlphaMissense": 1, "canonical": 1, "mane": 1, "LoF": 1},
        headers=HEADERS_JSON, timeout=30
    ).json()
    for item in vep:
        for tc in item.get("transcript_consequences", []):
            if tc.get("gene_symbol") == "S1PR4" and tc.get("canonical") == 1:
                print(f"  Ensembl VEP Canonical S1PR4: {tc.get('hgvsp', '')} | pos={tc.get('protein_start')} | AA={tc.get('amino_acids')}", flush=True)
                print(f"    SIFT={tc.get('sift_prediction')} ({tc.get('sift_score')}) | PolyPhen={tc.get('polyphen_prediction')} ({tc.get('polyphen_score')})", flush=True)
                print(f"    CADD_phred={tc.get('cadd_phred')} | AlphaMissense={tc.get('alphamissense')}", flush=True)
except Exception as e:
    print(f"  VEP note: {e}", flush=True)

# 3. RCSB PDB structures of human S1PR4 (UniProt O95977)
try:
    pdb_q = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": "O95977"
            }
        },
        "return_type": "entry"
    }
    pr = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=pdb_q, timeout=30)
    if pr.status_code == 200 and pr.text.strip():
        pdb_ids = [x["identifier"] for x in pr.json().get("result_set", [])]
        print(f"  RCSB PDB experimental structures matching human S1PR4 (O95977): {pdb_ids}", flush=True)
        for pid in pdb_ids[:6]:
            er = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}", timeout=20).json()
            title = (er.get("struct") or {}).get("title", "")
            res_a = (er.get("rcsb_entry_info") or {}).get("resolution_combined", [None])[0]
            print(f"    PDB {pid} ({res_a} Å): {title}", flush=True)
    else:
        print(f"  RCSB PDB query returned HTTP {pr.status_code} (0 experimental entries mapped to O95977)", flush=True)
except Exception as e:
    print(f"  RCSB PDB note: {e}", flush=True)

# ==============================================================================
# UPGRADE D: TRUE GTEx v8 MULTI-TISSUE SPECIFICITY VIA dyneqtl (EXACT NES & P)
# ==============================================================================
print("\n=== UPGRADE D: TRUE GTEx v8 MULTI-TISSUE SPECIFICITY (dyneqtl) ===", flush=True)
KEY_TISSUES = [
    "Thyroid", "Kidney_Cortex", "Heart_Left_Ventricle", "Heart_Atrial_Appendage",
    "Artery_Aorta", "Artery_Coronary", "Adrenal_Gland", "Whole_Blood",
    "Spleen", "Lung", "Colon_Transverse", "Liver", "Pituitary", "Adipose_Subcutaneous"
]
dyn_rows = []
for tis in KEY_TISSUES:
    try:
        r = requests.get(
            "https://gtexportal.org/api/v2/association/dyneqtl",
            params={
                "gencodeId": "ENSG00000151623.14",
                "variantId": "chr4_148725386_T_C_b38",
                "tissueSiteDetailId": tis,
                "datasetId": "gtex_v8",
            },
            timeout=25,
        )
        time.sleep(0.15)
        if r.status_code == 200:
            d = r.json()
            dyn_rows.append({
                "gene": "NR3C2", "variant": "rs28435578", "tissue": tis,
                "nes": round(float(d.get("nes", np.nan)), 4),
                "t_stat": round(float(d.get("tStatistic", np.nan)), 3),
                "p_val": f"{float(d.get('pValue', np.nan)):.2e}",
            })
        else:
            print(f"  dyneqtl {tis}: HTTP {r.status_code}", flush=True)
    except Exception as e:
        print(f"  dyneqtl {tis} note: {e}", flush=True)

df_dyn = pd.DataFrame(dyn_rows)
if not df_dyn.empty:
    df_dyn["_p"] = pd.to_numeric(df_dyn["p_val"], errors="coerce")
    df_dyn = df_dyn.sort_values("_p").drop(columns=["_p"])
    df_dyn.to_csv("results/v2_audit/gtex_v8_nr3c2_multitissue_dyneqtl.csv", index=False)
    print(df_dyn.to_string(index=False), flush=True)
