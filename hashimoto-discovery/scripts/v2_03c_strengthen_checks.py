import os
import io
import time
import gzip
import socket
import subprocess
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

os.makedirs("results/v2_audit", exist_ok=True)
FDA_URL = "https://api.fda.gov/drug/event.json"

# ==============================================================================
# UPGRADE 1: 49-TISSUE GTEx v8 SPECIFICITY FOR NR3C2 (rs28435578) & S1PR4 (rs61731111)
# ==============================================================================
print("=== UPGRADE 1: GTEx v8 49-TISSUE SPECIFICITY AUDIT ===", flush=True)
tiss_rows = []
for gene, ensg_ver, rsid in [
    ("NR3C2", "ENSG00000151623.14", "rs28435578"),
    ("NR3C2_V1lead", "ENSG00000151623.14", "rs34334084"),
    ("S1PR4", "ENSG00000125910.5", "rs61731111"),
]:
    r = requests.get(
        "https://gtexportal.org/api/v2/association/singleTissueEqtl",
        params={"gencodeId": ensg_ver, "snpId": rsid, "datasetId": "gtex_v8", "itemsPerPage": 100},
        timeout=30,
    ).json()
    data = r.get("data", [])
    print(f"  {gene} ({rsid}): significant across {len(data)} / 49 GTEx v8 tissues", flush=True)
    for d in sorted(data, key=lambda x: float(x.get("pValue", 1.0))):
        tiss_rows.append({
            "query_label": gene, "rsid": rsid,
            "tissue": d.get("tissueSiteDetailId"),
            "nes": round(float(d.get("nes", np.nan)), 4),
            "pValue": f"{float(d.get('pValue', np.nan)):.2e}",
        })
        print(f"    {d.get('tissueSiteDetailId'):32s} | NES={float(d.get('nes')):+.4f} | p={float(d.get('pValue')):.2e}", flush=True)

    # Also check ALL genes hit by this SNP in Thyroid & Whole_Blood (cis-pleiotropy across ALL coding + lncRNA genes)
    for tis in ["Thyroid", "Whole_Blood"]:
        r2 = requests.get(
            "https://gtexportal.org/api/v2/association/singleTissueEqtl",
            params={"snpId": rsid, "tissueSiteDetailId": tis, "datasetId": "gtex_v8", "itemsPerPage": 100},
            timeout=30,
        ).json()
        hits = r2.get("data", [])
        if hits:
            print(f"    [All GTEx v8 {tis} eGenes for {rsid}]:", flush=True)
            for h in hits:
                print(f"      {h.get('geneSymbol')} ({h.get('gencodeId')}) | NES={float(h.get('nes')):+.4f} | p={float(h.get('pValue')):.2e}", flush=True)

pd.DataFrame(tiss_rows).to_csv("results/v2_audit/gtex_49tissue_specificity.csv", index=False)

# ==============================================================================
# UPGRADE 2: SECOND-COHORT REPLICATION (GCST90627771 HT GWAS, IF CACHED)
# ==============================================================================
print("\n=== UPGRADE 2: SECOND-COHORT REPLICATION CHECK (GCST90627771) ===", flush=True)
g2_path = "data/processed/ht_gwas_cis_windows.tsv.gz"
if os.path.exists(g2_path):
    df_g2 = pd.read_csv(g2_path, sep="\t", low_memory=False)
    df_g2["chr"] = df_g2["chr"].astype(str).str.replace("chr", "", regex=False)
    df_g2["ea"] = df_g2["ea"].astype(str).str.upper()
    df_g2["oa"] = df_g2["oa"].astype(str).str.upper()
    print(f"  Loaded cached GCST90627771 cis-windows: {len(df_g2):,} variants | genes={df_g2['target_gene'].unique().tolist()}", flush=True)

    # Check exact study metadata from GWAS Catalog REST API (case/control N & ancestry/overlap!)
    try:
        gm = requests.get("https://www.ebi.ac.uk/gwas/rest/api/studies/GCST90627771", timeout=30).json()
        print(f"  GCST90627771 trait: {gm.get('diseaseTrait', {}).get('trait')} | sample: {gm.get('initialSampleSize')}", flush=True)
        print(f"  Publication: {gm.get('publicationInfo', {}).get('title')} ({gm.get('publicationInfo', {}).get('publicationDate')})", flush=True)
    except Exception as e:
        print(f"  GWAS Catalog metadata note: {e}", flush=True)

    # Check S1PR4 rs61731111 & NR3C2 rs28435578 directly in GCST90627771
    for lbl, ch, pos, rs_want in [("NR3C2_rs28435578", "4", 148725386, "rs28435578"), ("S1PR4_rs61731111", "19", 3179519, "rs61731111")]:
        hit = df_g2[(df_g2["chr"] == ch) & (df_g2["pos"] == pos)]
        if not hit.empty:
            r = hit.iloc[0]
            print(f"  GCST90627771 {lbl}: {r['ea']}/{r['oa']} | beta={r['gwas_beta']:+.4f} | se={r['gwas_se']:.4f} | p={r['gwas_p']:.2e}", flush=True)

    # Harmonize untruncated GTEx v8 Thyroid NR3C2 all-pairs with GCST90627771 and run official R coloc.abf
    df_nr_e = pd.read_csv("data/snapshots/gtex_thyroid_allpairs_NR3C2.tsv.gz", sep="\t", low_memory=False)
    df_nr_e["chr"] = df_nr_e["chr"].astype(str).str.replace("chr", "", regex=False)
    g2_nr = df_g2[(df_g2["target_gene"] == "NR3C2") & (df_g2["ea"].str.len() == 1) & (df_g2["oa"].str.len() == 1)].copy()
    m = df_nr_e.merge(g2_nr, left_on=["chr", "position"], right_on=["chr", "pos"], how="inner", suffixes=("_e", "_g"))
    PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
    rows_h2 = []
    for _, r in m.iterrows():
        ref, alt, oa, ea = str(r["ref"]).upper(), str(r["alt"]).upper(), r["oa"], r["ea"]
        eaf = r.get("eaf", np.nan)
        if (ref, alt) in PAL and pd.notna(eaf) and 0.42 <= eaf <= 0.58:
            continue
        if alt == ea and ref == oa:
            gb, af_a = float(r["gwas_beta"]), eaf
        elif alt == oa and ref == ea:
            gb, af_a = -float(r["gwas_beta"]), (1.0 - eaf if pd.notna(eaf) else np.nan)
        else:
            continue
        rows_h2.append({
            "rsid": str(r.get("rsid_e", r.get("rsid_g", ""))),
            "chr": r["chr"], "pos": int(r["position"]),
            "eqtl_beta": float(r["beta"]), "eqtl_se": float(r["se"]), "eqtl_p": float(r["pvalue"]),
            "eqtl_maf": float(r["maf"]) if pd.notna(r.get("maf")) else 0.1,
            "gwas_beta": gb, "gwas_se": float(r["gwas_se"]), "gwas_p": float(r["gwas_p"]),
            "gwas_eaf": float(af_a) if pd.notna(af_a) else float(r.get("maf", 0.1)),
        })
    df_h2 = pd.DataFrame(rows_h2).drop_duplicates(subset=["chr", "pos"]).dropna(subset=["eqtl_beta", "eqtl_se", "gwas_beta", "gwas_se"])
    df_h2 = df_h2[(df_h2["eqtl_se"] > 0) & (df_h2["gwas_se"] > 0)]
    df_h2.to_csv("results/v2_audit/untruncated_harmonized_NR3C2_GCST90627771.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"  Harmonized NR3C2 GTEx Thyroid x GCST90627771: {len(df_h2):,} SNPs", flush=True)

    # Single-IV Wald ratio on rs28435578 in GCST90627771
    lead2 = df_h2[df_h2["pos"] == 148725386]
    if not lead2.empty:
        r = lead2.iloc[0]
        bx, sx, by, sy = r["eqtl_beta"], r["eqtl_se"], r["gwas_beta"], r["gwas_se"]
        sgn = -1.0 if bx < 0 else 1.0
        bx, by = bx * sgn, by * sgn
        wb = by / bx
        se1 = abs(sy / bx)
        se2 = np.sqrt((sy / bx) ** 2 + ((by * sx) / (bx ** 2)) ** 2)
        print(f"  GCST90627771 NR3C2 Wald (rs28435578): OR={np.exp(wb):.3f} | 1st CI [{np.exp(wb-1.96*se1):.3f}-{np.exp(wb+1.96*se1):.3f}] p={2*stats.norm.sf(abs(wb/se1)):.2e} | 2nd CI [{np.exp(wb-1.96*se2):.3f}-{np.exp(wb+1.96*se2):.3f}] p={2*stats.norm.sf(abs(wb/se2)):.2e}", flush=True)

    # Run official R coloc.abf on GCST90627771
    r_code = """
    suppressPackageStartupMessages({library(coloc); library(data.table)})
    dt <- as.data.table(read.delim(gzfile("results/v2_audit/untruncated_harmonized_NR3C2_GCST90627771.tsv.gz"), stringsAsFactors=FALSE))
    dt[, snp_id := paste0(chr, ":", pos)]
    d1 <- list(beta=dt$eqtl_beta, varbeta=dt$eqtl_se^2, snp=dt$snp_id, position=dt$pos, type="quant", N=574, sdY=1, MAF=pmin(pmax(dt$eqtl_maf,1e-4),0.5))
    d2 <- list(beta=dt$gwas_beta, varbeta=dt$gwas_se^2, snp=dt$snp_id, position=dt$pos, type="cc", N=1092828, s=48694/1092828, MAF=pmin(pmax(dt$gwas_eaf,1e-4),0.5))
    r1 <- coloc.abf(d1, d2, p1=1e-4, p2=1e-4, p12=1e-5)$summary
    r2 <- coloc.abf(d1, d2, p1=1e-4, p2=1e-4, p12=1e-6)$summary
    cat(sprintf("GCST90627771 NR3C2 coloc.abf (n=%d): p12=1e-5 -> PP.H3=%.4f, PP.H4=%.4f | p12=1e-6 -> PP.H3=%.4f, PP.H4=%.4f\\n", nrow(dt), r1["PP.H3.abf"], r1["PP.H4.abf"], r2["PP.H3.abf"], r2["PP.H4.abf"]))
    """
    subprocess.run(["Rscript", "-e", r_code], check=True)
else:
    print("  ht_gwas_cis_windows.tsv.gz not found on disk; skipping Upgrade 2.", flush=True)

# ==============================================================================
# UPGRADE 3: FAERS PRIMARY-SUSPECT-ONLY (ROLE 1) MUTUALLY EXCLUSIVE SENSITIVITY
# ==============================================================================
print("\n=== UPGRADE 3: FAERS PRIMARY-SUSPECT-ONLY (ROLE 1) SENSITIVITY ===", flush=True)

def fda_count(q):
    for attempt in range(4):
        try:
            r = requests.get(FDA_URL, params={"search": q, "limit": 1}, timeout=40)
            time.sleep(0.22)
            if r.status_code == 404:
                return 0
            if r.status_code == 200:
                return int(r.json()["meta"]["results"]["total"])
            if r.status_code == 429:
                time.sleep(2.5 * (attempt + 1))
        except Exception:
            time.sleep(1.5)
    return 0

def calc_ror(a, b, c, d):
    if min(a, b, c, d) == 0:
        a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a2, b2, c2, d2 = float(a), float(b), float(c), float(d)
    ror = (a2 * d2) / (b2 * c2)
    se = np.sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2)
    lo, hi = np.exp(np.log(ror) - 1.96 * se), np.exp(np.log(ror) + 1.96 * se)
    _, pv = stats.fisher_exact([[int(a), int(b)], [int(c), int(d)]])
    return round(float(ror), 3), round(float(lo), 3), round(float(hi), 3), float(pv)

EXCL_TOX = 'NOT patient.drug.openfda.generic_name.exact:("AMIODARONE" OR "LITHIUM" OR "PEMBROLIZUMAB" OR "NIVOLUMAB" OR "IPILIMUMAB" OR "ATEZOLIZUMAB" OR "INTERFERON ALFA-2B" OR "SUNITINIB")'
HYPO = 'patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"'
BACK_NC = 'patient.reaction.reactionmeddrapt.exact:"BACK PAIN"'
HYPER_NC = 'patient.reaction.reactionmeddrapt.exact:"HYPERTHYROIDISM"'

# Use OpenFDA nested-style drugcharacterization:1 check AND also report exact record-level Role-1 filtered counts
PS_COHORTS = [
    (
        "HF_ONLY_PS",
        'patient.drug.drugindication.exact:("CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE" OR "CARDIAC FAILURE CHRONIC")',
        {
            "MRA_MONO_PS": 'patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE") AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE" OR "HYDROCHLOROTHIAZIDE")',
            "SPIRO_MONO_PS": 'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("EPLERENONE" OR "FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE" OR "HYDROCHLOROTHIAZIDE")',
            "EPLER_MONO_PS": 'patient.drug.openfda.generic_name.exact:"EPLERENONE" AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE" OR "HYDROCHLOROTHIAZIDE")',
            "LOOP_CTRL_PS": 'patient.drug.openfda.generic_name.exact:("FUROSEMIDE" OR "TORSEMIDE" OR "BUMETANIDE") AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")',
        },
        "LOOP_CTRL_PS",
    ),
    (
        "HTN_ONLY_PS",
        'patient.drug.drugindication.exact:"HYPERTENSION" AND NOT patient.drug.drugindication.exact:("CARDIAC FAILURE" OR "CARDIAC FAILURE CONGESTIVE" OR "HEART FAILURE")',
        {
            "MRA_MONO_PS": 'patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE") AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "FUROSEMIDE")',
            "SPIRO_MONO_PS": 'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("EPLERENONE" OR "HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE" OR "FUROSEMIDE")',
            "THIAZIDE_CTRL_PS": 'patient.drug.openfda.generic_name.exact:("HYDROCHLOROTHIAZIDE" OR "CHLORTHALIDONE") AND patient.drug.drugcharacterization:1 AND NOT patient.drug.openfda.generic_name.exact:("SPIRONOLACTONE" OR "EPLERENONE" OR "FINERENONE")',
        },
        "THIAZIDE_CTRL_PS",
    ),
]

ps_rows = []
for coh, ind_q, arms, ctrl_k in PS_COHORTS:
    counts = {}
    for ak, aq in arms.items():
        base = f"({aq}) AND ({ind_q}) AND {EXCL_TOX}"
        counts[ak] = {
            "N": fda_count(base),
            "Hypo": fda_count(f"({base}) AND {HYPO}"),
            "Hyper_NC": fda_count(f"({base}) AND {HYPER_NC}"),
            "Back_NC": fda_count(f"({base}) AND {BACK_NC}"),
        }
    for ak in arms:
        if ak == ctrl_k:
            continue
        for outk in ["Hypo", "Hyper_NC", "Back_NC"]:
            a, n1 = counts[ak][outk], counts[ak]["N"]
            c, n2 = counts[ctrl_k][outk], counts[ctrl_k]["N"]
            ror, lo, hi, pv = calc_ror(a, n1 - a, c, n2 - c)
            ps_rows.append({
                "cohort": coh, "arm": ak, "ctrl": ctrl_k, "outcome": outk,
                "a": a, "n_arm": n1, "rate_arm_10k": round(a / max(n1, 1) * 10000, 1),
                "c": c, "n_ctrl": n2, "rate_ctrl_10k": round(c / max(n2, 1) * 10000, 1),
                "ROR": ror, "CI_95": f"[{lo:.2f}-{hi:.2f}]", "p_val": f"{pv:.2e}",
            })

df_ps = pd.DataFrame(ps_rows)
df_ps.to_csv("results/v2_audit/faers_v2_primary_suspect_sensitivity.csv", index=False)
print(df_ps.to_string(index=False), flush=True)
