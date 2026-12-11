import os
import json
import time
import socket
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats
import urllib3.util.connection as urllib3_cn

try:
    urllib3_cn.allowed_gai_family = lambda: socket.AF_INET
except Exception:
    pass

HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
N_GTEX_THYROID = 574
N_FG_CASES = 54752
N_FG_CTRLS = 362639

def fetch_ld_proxies_eur(rs, r2_thresh=0.01, window_kb=500):
    # Correct Ensembl REST path: /ld/human/:id/:population_name (no /id/ segment)
    url = f"https://rest.ensembl.org/ld/human/{rs}/1000GENOMES:phase_3:EUR"
    for attempt in range(3):
        try:
            r = requests.get(url, params={"r2": r2_thresh, "window_size": window_kb}, headers=HEADERS_JSON, timeout=30)
            time.sleep(0.2)
            if r.status_code == 200:
                proxies = {rs}
                rows = r.json()
                for item in rows:
                    if float(item.get("r2", 0)) >= r2_thresh:
                        proxies.add(item.get("variation1"))
                        proxies.add(item.get("variation2"))
                return True, proxies, rows
            if r.status_code == 429:
                time.sleep(2.0)
                continue
            return False, set(), []
        except Exception:
            time.sleep(1.0)
    return False, set(), []

def steiger_single(bx, sx, by, sy, eaf, n_exp, n_cases, n_ctrls):
    p = np.clip(eaf, 0.001, 0.999)
    r2_exp = (2 * p * (1 - p) * (bx ** 2)) / (2 * p * (1 - p) * (bx ** 2) + 2 * p * (1 - p) * n_exp * (sx ** 2))
    n_eff = 4.0 / (1.0 / n_cases + 1.0 / n_ctrls)
    z_out = by / sy
    r2_out = (z_out ** 2) / (z_out ** 2 + n_eff)
    z1, z2 = np.arctanh(min(np.sqrt(r2_exp), 0.999)), np.arctanh(min(np.sqrt(r2_out), 0.999))
    se_diff = np.sqrt(1.0 / (n_exp - 3) + 1.0 / (n_eff - 3))
    p_st = float(2 * stats.norm.sf(abs((z1 - z2) / se_diff)))
    return float(r2_exp), float(r2_out), bool(r2_exp > r2_out), p_st

print("=== 1. TRUE EUR r2 < 0.01 CLUMPING & SuSiE-LEAD SINGLE-IV cis-MR (NR3C2 & PDE8B) ===", flush=True)
mr_rows = []
for gene, susie_lead in [("NR3C2", "rs28435578"), ("PDE8B", "rs2127387")]:
    df_h = pd.read_csv(f"results/v2_audit/untruncated_harmonized_{gene}.tsv.gz", sep="\t")
    sub = df_h[(df_h["eqtl_p"] < 5e-8) & (df_h["rsid"].astype(str).str.startswith("rs"))].copy()
    sub["F_stat"] = (sub["eqtl_beta"] / sub["eqtl_se"]) ** 2
    sub = sub.sort_values("eqtl_p", ascending=True).reset_index(drop=True)

    kept = []
    rem = sub.copy()
    while not rem.empty and len(kept) < 10:
        lead = rem.iloc[0]
        ok, proxies, _ = fetch_ld_proxies_eur(lead["rsid"], r2_thresh=0.01, window_kb=500)
        if not ok:
            rem = rem.iloc[1:]
            continue
        kept.append(lead)
        rem = rem[~rem["rsid"].isin(proxies)]
    df_k = pd.DataFrame(kept)
    df_k.to_csv(f"results/v2_audit/clumped_eur_r2_001_{gene}.csv", index=False)
    print(f"\n--- {gene}: TRUE EUR r2 < 0.01 clumped instruments (p < 5e-8): k = {len(df_k)} ---", flush=True)
    if not df_k.empty:
        print(df_k[["rsid", "chr", "pos", "ref", "alt", "eqtl_beta", "eqtl_se", "eqtl_p", "gwas_beta", "gwas_se", "gwas_p", "F_stat"]].to_string(index=False), flush=True)

    # Compute exact single-IV Wald ratio (1st-order & 2nd-order delta SE) + Steiger for SuSiE lead + top eQTL
    cand_rs = list(dict.fromkeys([susie_lead] + (df_k["rsid"].tolist() if not df_k.empty else [])))
    for rs in cand_rs:
        m = df_h[df_h["rsid"] == rs]
        if m.empty:
            continue
        r = m.iloc[0]
        bx, sx, by, sy = float(r["eqtl_beta"]), float(r["eqtl_se"]), float(r["gwas_beta"]), float(r["gwas_se"])
        sign = -1.0 if bx < 0 else 1.0
        bx, by = bx * sign, by * sign
        wald_b = by / bx
        se1 = abs(sy / bx)
        se2 = float(np.sqrt((sy / bx) ** 2 + ((by * sx) / (bx ** 2)) ** 2))
        p1 = float(2 * stats.norm.sf(abs(wald_b / se1)))
        p2 = float(2 * stats.norm.sf(abs(wald_b / se2)))
        r2e, r2o, dok, pst = steiger_single(bx, sx, by, sy, float(r["gwas_eaf"]), N_GTEX_THYROID, N_FG_CASES, N_FG_CTRLS)
        mr_rows.append({
            "gene": gene, "rsid": rs, "role": "SuSiE_L1_lead" if rs == susie_lead else "clumped_IV",
            "F_stat": round((bx / sx) ** 2, 1),
            "eqtl_beta": round(bx, 4), "eqtl_se": round(sx, 4), "eqtl_p": f"{r['eqtl_p']:.2e}",
            "gwas_beta": round(by, 4), "gwas_se": round(sy, 4), "gwas_p": f"{r['gwas_p']:.2e}",
            "wald_OR": round(float(np.exp(wald_b)), 3),
            "CI_1st": f"[{np.exp(wald_b - 1.96*se1):.3f}-{np.exp(wald_b + 1.96*se1):.3f}]",
            "p_1st": f"{p1:.2e}",
            "CI_2nd": f"[{np.exp(wald_b - 1.96*se2):.3f}-{np.exp(wald_b + 1.96*se2):.3f}]",
            "p_2nd": f"{p2:.2e}",
            "r2_exp": round(r2e, 4), "r2_out": round(r2o, 6), "steiger_OK": dok, "steiger_p": f"{pst:.2e}",
        })

df_mr_v2 = pd.DataFrame(mr_rows)
df_mr_v2.to_csv("results/v2_audit/v2_mr_summary.csv", index=False)
print("\n=== VERIFIED V2 SINGLE-IV cis-MR SUMMARY (1st & 2nd ORDER DELTA SE + STEIGER) ===", flush=True)
print(df_mr_v2.to_string(index=False), flush=True)

print("\n=== 2. GTEx v8 THYROID CROSS-GENE PLEIOTROPY CHECK FOR NR3C2 LEAD (rs28435578) ===", flush=True)
try:
    er = requests.get(
        "https://gtexportal.org/api/v2/association/singleTissueEqtl",
        params={"snpId": "rs28435578", "tissueSiteDetailId": "Thyroid", "datasetId": "gtex_v8"},
        timeout=30,
    ).json()
    for row in er.get("data", []):
        print(f"  Gene={row.get('geneSymbol')} | NES={row.get('nes'):+.4f} | p={row.get('pValue'):.2e}", flush=True)
except Exception as e:
    print(f"  GTEx check note: {e}", flush=True)

print("\n=== 3. S1PR4 (rs61731111, 19p13.3) OPEN TARGETS FINE-MAPPING PIP, LD PROXIES & NEIGHBORS ===", flush=True)
q_var = """
query VarAudit($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    credibleSets(page: {index: 0, size: 35}) {
      rows {
        studyLocusId
        study { id traitFromSource studyType nCases nSamples biosample { biosampleName } target { approvedSymbol } }
        beta standardError pValueMantissa pValueExponent finemappingMethod
        locus(variantIds: [$vid]) {
          rows { posteriorProbability }
        }
      }
    }
  }
}
"""
for lbl, vid in [("S1PR4_rs61731111", "19_3179519_C_T"), ("NR3C2_rs28435578", "4_148725386_T_C")]:
    res = requests.post(OT_URL, json={"query": q_var, "variables": {"vid": vid}}, timeout=45).json()
    with open(f"data/snapshots/opentargets_{lbl}.json", "w") as f:
        json.dump(res, f, indent=2)
    rows_out = []
    for r in (res.get("data", {}).get("variant") or {}).get("credibleSets", {}).get("rows", []):
        st = r.get("study") or {}
        loc_rows = (r.get("locus") or {}).get("rows", [])
        pip = loc_rows[0].get("posteriorProbability") if loc_rows else None
        rows_out.append({
            "study_id": st.get("id"),
            "type": st.get("studyType"),
            "trait_or_gene": st.get("traitFromSource") or (st.get("target") or {}).get("approvedSymbol"),
            "biosample": (st.get("biosample") or {}).get("biosampleName", ""),
            "nCases": st.get("nCases"),
            "beta": round(float(r["beta"]), 4) if r.get("beta") is not None else np.nan,
            "se": round(float(r["standardError"]), 4) if r.get("standardError") is not None else np.nan,
            "p": f"{r.get('pValueMantissa', 0):.1f}e{r.get('pValueExponent', 0)}",
            "PIP": round(float(pip), 4) if pip is not None else np.nan,
            "method": r.get("finemappingMethod", ""),
        })
    df_fm = pd.DataFrame(rows_out)
    df_fm.to_csv(f"results/v2_audit/finemapping_{lbl}.csv", index=False)
    print(f"\n--- Open Targets Credible Sets & PIPs: {lbl} ({vid}) [n={len(df_fm)}] ---", flush=True)
    if not df_fm.empty:
        print(df_fm.head(25).to_string(index=False), flush=True)

ok_s1, _, ld_s1 = fetch_ld_proxies_eur("rs61731111", r2_thresh=0.2, window_kb=250)
print(f"\nEUR LD proxies of rs61731111 with r2 >= 0.2 (ok={ok_s1}): {len(ld_s1)}", flush=True)
for item in sorted(ld_s1, key=lambda x: -float(x["r2"]))[:15]:
    print(f"  {item['variation2']:14s} | r2={float(item['r2']):.3f} | D'={float(item['d_prime']):.3f}", flush=True)

genes_19 = requests.get(
    "https://rest.ensembl.org/overlap/region/human/19:2929519-3429519",
    params={"feature": "gene"}, headers=HEADERS_JSON, timeout=30
).json()
coding_19 = [g for g in genes_19 if g.get("biotype") == "protein_coding"]
print(f"\nProtein-coding genes within ±250kb of S1PR4 rs61731111 (chr19:3,179,519): {len(coding_19)}", flush=True)
for g in sorted(coding_19, key=lambda x: x["start"]):
    dist = 0 if g["start"] <= 3179519 <= g["end"] else min(abs(3179519 - g["start"]), abs(3179519 - g["end"]))
    print(f"  {g.get('external_name','?'):12s} | chr19:{g['start']:,}-{g['end']:,} | dist={dist:,} bp", flush=True)
