import os
import io
import json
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

HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
N_GTEX_THYROID = 574
N_FG_CASES = 54752
N_FG_CTRLS = 362639

print("=== 1. RUNNING OFFICIAL R coloc.abf ON CACHED UNTRUNCATED ±500kb LOCI ===", flush=True)
subprocess.run(["Rscript", "scripts/v2_01b_run_coloc_r.R"], check=True)

print("\n=== 2. FETCHING OFFICIAL eQTL CATALOGUE SuSiE CREDIBLE SETS (GTEx v8 THYROID, QTD000341) ===", flush=True)
EBI_SESS = requests.Session()
cs_cache = "data/snapshots/QTD000341.credible_sets.tsv.gz"
try:
    if not os.path.exists(cs_cache) or os.path.getsize(cs_cache) < 10000:
        for url in [
            "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000341/QTD000341.credible_sets.tsv.gz",
            "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000341/QTD000341.credible_sets.tsv.gz",
        ]:
            try:
                r = EBI_SESS.get(url, timeout=90)
                if r.status_code == 200:
                    with open(cs_cache, "wb") as f:
                        f.write(r.content)
                    break
            except Exception:
                time.sleep(1.5)
    with gzip.open(cs_cache, "rt") as f_cs:
        df_cs = pd.read_csv(f_cs, sep="\t", low_memory=False)
    ensg_map = {"ENSG00000151623": "NR3C2", "ENSG00000113231": "PDE8B", "ENSG00000125910": "S1PR4"}
    gcol = "gene_id" if "gene_id" in df_cs.columns else "molecular_trait_id"
    df_cs["ensg_clean"] = df_cs[gcol].astype(str).str.split(".").str[0]
    sub_cs = df_cs[df_cs["ensg_clean"].isin(ensg_map.keys())].copy()
    sub_cs["gene"] = sub_cs["ensg_clean"].map(ensg_map)
    sub_cs.to_csv("results/v2_audit/gtex_thyroid_susie_credible_sets.csv", index=False)
    print(f"  SuSiE credible set summary (total rows={len(sub_cs)}):", flush=True)
    if not sub_cs.empty:
        keep_c = [c for c in ["gene", "cs_id", "variant", "rsid", "pip", "z", "cs_size", "cs_min_r2"] if c in sub_cs.columns]
        print(sub_cs.sort_values(["gene", "cs_id", "pip"], ascending=[True, True, False]).groupby(["gene", "cs_id"]).head(3)[keep_c].to_string(index=False), flush=True)
except Exception as e:
    print(f"  [SuSiE fetch note: {e}]", flush=True)

print("\n=== 3. VERIFYING TRUE ENSEMBL 1000G EUR LD CLUMPING, PAIRWISE LD, STEIGER & I2_GX ===", flush=True)

def fetch_ld_proxies_eur(rs, r2_thresh=0.01):
    # Correct Ensembl REST path: /ld/human/id/:id/:population_name
    url = f"https://rest.ensembl.org/ld/human/id/{rs}/1000GENOMES:phase_3:EUR"
    for attempt in range(3):
        try:
            r = requests.get(url, params={"r2": r2_thresh, "window_size": 500}, headers=HEADERS_JSON, timeout=30)
            time.sleep(0.2)
            if r.status_code == 200:
                proxies = {rs}
                for item in r.json():
                    if float(item.get("r2", 0)) >= r2_thresh:
                        proxies.add(item.get("variation1"))
                        proxies.add(item.get("variation2"))
                return True, proxies
            if r.status_code == 429:
                time.sleep(2.0)
                continue
            if attempt == 0:
                print(f"    [Ensembl LD note for {rs}: HTTP {r.status_code} {r.text[:120]}]", flush=True)
            return False, set()
        except Exception as e:
            time.sleep(1.0)
    return False, set()

def fetch_pairwise_r2(rs1, rs2):
    if rs1 == rs2:
        return 1.0
    try:
        r = requests.get(
            f"https://rest.ensembl.org/ld/human/pairwise/{rs1}/{rs2}",
            params={"population_name": "1000GENOMES:phase_3:EUR"},
            headers=HEADERS_JSON,
            timeout=25,
        )
        time.sleep(0.18)
        if r.status_code == 200 and r.json():
            return float(r.json()[0]["r2"])
    except Exception:
        pass
    return 0.0

# Audit exact V1 3 NR3C2 SNPs pairwise LD
print("  Pairwise 1000G EUR r2 among V1's 3 NR3C2 SNPs (rs11732089, rs17582815, rs4292311) + lead rs34334084:", flush=True)
v1_snps = ["rs34334084", "rs11732089", "rs17582815", "rs4292311"]
v1_ld = pd.DataFrame(index=v1_snps, columns=v1_snps, dtype=float)
for i, r1 in enumerate(v1_snps):
    for j, r2 in enumerate(v1_snps):
        v1_ld.loc[r1, r2] = v1_ld.loc[r2, r1] if j < i else fetch_pairwise_r2(r1, r2)
v1_ld.to_csv("results/v2_audit/v1_nr3c2_snps_pairwise_ld.csv")
print(v1_ld.round(4).to_string(), flush=True)

def strict_clump_eur(df_h, p_thresh=5e-8, r2_thresh=0.01):
    sub = df_h[(df_h["eqtl_p"] < p_thresh) & (df_h["rsid"].astype(str).str.startswith("rs"))].copy()
    sub["F_stat"] = (sub["eqtl_beta"] / sub["eqtl_se"]) ** 2
    sub = sub.sort_values("eqtl_p", ascending=True).reset_index(drop=True)
    kept = []
    rem = sub.copy()
    while not rem.empty and len(kept) < 15:
        lead = rem.iloc[0]
        rs = lead["rsid"]
        ok, proxies = fetch_ld_proxies_eur(rs, r2_thresh=r2_thresh)
        if not ok:
            rem = rem.iloc[1:]
            continue
        kept.append(lead)
        rem = rem[~rem["rsid"].isin(proxies)]
    return pd.DataFrame(kept)

def calc_i2_gx(bx, sx):
    if len(bx) < 2:
        return np.nan
    w = 1.0 / (sx ** 2)
    b_bar = np.sum(w * bx) / np.sum(w)
    Q_gx = np.sum(w * ((bx - b_bar) ** 2))
    df = len(bx) - 1
    return float(max(0.0, (Q_gx - df) / Q_gx)) if Q_gx > 0 else 0.0

def steiger_test(bx, sx, by, sy, eaf, n_exp, n_cases, n_ctrls):
    p = np.clip(eaf, 0.001, 0.999)
    r2_exp = (2 * p * (1 - p) * (bx ** 2)) / (2 * p * (1 - p) * (bx ** 2) + 2 * p * (1 - p) * n_exp * (sx ** 2))
    n_eff = 4.0 / (1.0 / n_cases + 1.0 / n_ctrls)
    z_out = by / sy
    r2_out = (z_out ** 2) / (z_out ** 2 + n_eff)
    r_exp, r_out = np.sqrt(np.sum(r2_exp)), np.sqrt(np.sum(r2_out))
    z1, z2 = np.arctanh(min(r_exp, 0.999)), np.arctanh(min(r_out, 0.999))
    se_diff = np.sqrt(1.0 / (n_exp - 3) + 1.0 / (n_eff - 3))
    p_steiger = float(2 * stats.norm.sf(abs((z1 - z2) / se_diff)))
    return float(np.sum(r2_exp)), float(np.sum(r2_out)), bool(np.sum(r2_exp) > np.sum(r2_out)), p_steiger

def weighted_median_full(bx, sx, by, sy, n_boot=5000, seed=42):
    ratios = by / bx
    se_r = np.sqrt((sy / bx) ** 2 + ((by * sx) / (bx ** 2)) ** 2)
    w = 1.0 / (se_r ** 2)
    w /= w.sum()
    idx = np.argsort(ratios)
    est = float(np.interp(0.5, np.cumsum(w[idx]) - 0.5 * w[idx], ratios[idx]))
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        bxb = rng.normal(bx, sx)
        byb = rng.normal(by, sy)
        if np.any(np.abs(bxb) < 1e-6):
            continue
        rb = byb / bxb
        ob = np.argsort(rb)
        boots.append(np.interp(0.5, np.cumsum(w[ob]) - 0.5 * w[ob], rb[ob]))
    se = float(np.std(boots, ddof=1))
    p = float(2 * stats.norm.sf(abs(est / se)))
    return est, se, p

mr_records = []
for gene in ["NR3C2", "PDE8B"]:
    df_h = pd.read_csv(f"results/v2_audit/untruncated_harmonized_{gene}.tsv.gz", sep="\t")
    clumped = strict_clump_eur(df_h, p_thresh=5e-8, r2_thresh=0.01)
    clumped.to_csv(f"results/v2_audit/clumped_instruments_{gene}.csv", index=False)
    k = len(clumped)
    print(f"\n--- {gene} (Untruncated GTEx Thyroid -> FinnGen R12) | k = {k} SNPs (EUR r2 < 0.01, p < 5e-8) ---", flush=True)
    if k == 0:
        continue

    rsids = clumped["rsid"].tolist()
    ld_mat = pd.DataFrame(index=rsids, columns=rsids, dtype=float)
    for i, r1 in enumerate(rsids):
        for j, r2 in enumerate(rsids):
            ld_mat.loc[r1, r2] = ld_mat.loc[r2, r1] if j < i else fetch_pairwise_r2(r1, r2)
    ld_mat.to_csv(f"results/v2_audit/pairwise_ld_{gene}.csv")
    print("Pairwise 1000G EUR r2 matrix:", flush=True)
    print(ld_mat.round(4).to_string(), flush=True)

    bx = clumped["eqtl_beta"].values
    sx = clumped["eqtl_se"].values
    by = clumped["gwas_beta"].values
    sy = clumped["gwas_se"].values
    eaf = clumped["gwas_eaf"].values
    sign = np.where(bx < 0, -1.0, 1.0)
    bx, by = bx * sign, by * sign

    clumped_disp = clumped[["rsid", "chr", "pos", "eqtl_beta", "eqtl_se", "eqtl_p", "gwas_beta", "gwas_se", "gwas_p", "F_stat"]].copy()
    clumped_disp["wald_OR"] = np.exp(by / bx)
    clumped_disp["wald_SE2"] = np.sqrt((sy / bx) ** 2 + ((by * sx) / (bx ** 2)) ** 2)
    print("\nSingle-SNP Instruments:", flush=True)
    print(clumped_disp.to_string(index=False), flush=True)

    r2_e, r2_o, dir_ok, p_st = steiger_test(bx, sx, by, sy, eaf, N_GTEX_THYROID, N_FG_CASES, N_FG_CTRLS)
    i2_gx = calc_i2_gx(bx, sx)
    print(f"Steiger Directionality: r2_exp={r2_e:.4f} vs r2_out={r2_o:.6f} | Correct_Dir={dir_ok} (p={p_st:.2e}) | I2_GX={i2_gx:.4f}", flush=True)

    w = 1.0 / (sy ** 2)
    b_ivw = float(np.sum(w * bx * by) / np.sum(w * (bx ** 2)))
    se_fe = float(np.sqrt(1.0 / np.sum(w * (bx ** 2))))
    Q = float(np.sum(w * ((by - b_ivw * bx) ** 2)))
    Q_p = float(stats.chi2.sf(Q, df=max(k - 1, 1))) if k > 1 else np.nan
    se_re = se_fe * np.sqrt(max(1.0, Q / max(k - 1, 1))) if k > 1 else se_fe
    p_ivw = float(2 * stats.norm.sf(abs(b_ivw / se_re)))
    mr_records.append({
        "gene": gene, "method": "IVW (MRE)" if k > 1 else "Wald Ratio", "k": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
        "OR": round(float(np.exp(b_ivw)), 3), "CI_lo": round(float(np.exp(b_ivw - 1.96 * se_re)), 3),
        "CI_hi": round(float(np.exp(b_ivw + 1.96 * se_re)), 3), "p_val": f"{p_ivw:.2e}",
        "notes": f"Q={Q:.2f} (p={Q_p:.2e}); Steiger_OK={dir_ok} (p={p_st:.1e})" if k > 1 else f"Steiger_OK={dir_ok} (p={p_st:.1e})"
    })

    if k >= 3:
        b_wm, se_wm, p_wm = weighted_median_full(bx, sx, by, sy)
        mr_records.append({
            "gene": gene, "method": "Weighted Median (full boot)", "k": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
            "OR": round(float(np.exp(b_wm)), 3), "CI_lo": round(float(np.exp(b_wm - 1.96 * se_wm)), 3),
            "CI_hi": round(float(np.exp(b_wm + 1.96 * se_wm)), 3), "p_val": f"{p_wm:.2e}",
            "notes": "5,000 bootstraps perturbing both bx & by"
        })

        X = np.column_stack([np.ones(k), bx])
        W = np.diag(w)
        XtWX_inv = np.linalg.inv(X.T @ W @ X)
        coef = XtWX_inv @ (X.T @ W @ by)
        resid = by - X @ coef
        sigma2 = max(1.0, float((resid.T @ W @ resid) / (k - 2)))
        cov = XtWX_inv * sigma2
        se_int, se_eg = float(np.sqrt(cov[0, 0])), float(np.sqrt(cov[1, 1]))
        df_eg = k - 2
        t_crit = float(stats.t.ppf(0.975, df=df_eg))
        p_int = float(2 * stats.t.sf(abs(coef[0] / se_int), df=df_eg))
        p_eg = float(2 * stats.t.sf(abs(coef[1] / se_eg), df=df_eg))
        mr_records.append({
            "gene": gene, "method": f"MR-Egger (df={df_eg})", "k": k, "mean_F": round(float(clumped["F_stat"].mean()), 1),
            "OR": round(float(np.exp(coef[1])), 3), "CI_lo": round(float(np.exp(coef[1] - t_crit * se_eg)), 3),
            "CI_hi": round(float(np.exp(coef[1] + t_crit * se_eg)), 3), "p_val": f"{p_eg:.2e}",
            "notes": f"t_crit={t_crit:.3f}; int={coef[0]:+.4f} (p={p_int:.2e}); I2_GX={i2_gx:.3f}"
        })

df_mr_v2 = pd.DataFrame(mr_records)
df_mr_v2.to_csv("results/v2_audit/v2_mr_summary.csv", index=False)
print("\n=== VERIFIED V2 MR SUMMARY ===", flush=True)
print(df_mr_v2.to_string(index=False), flush=True)

print("\n=== 4. S1PR4 (rs61731111, 19p13.3) FINE-MAPPING PIP & NEIGHBOR AUDIT ===", flush=True)
q_s1pr4 = """
query S1PR4Audit($vid: String!) {
  variant(variantId: $vid) {
    id
    rsIds
    credibleSets(page: {index: 0, size: 30}) {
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
res_s1 = requests.post(OT_URL, json={"query": q_s1pr4, "variables": {"vid": "19_3179519_C_T"}}, timeout=45).json()
with open("data/snapshots/opentargets_s1pr4_rs61731111.json", "w") as f:
    json.dump(res_s1, f, indent=2)

s1_rows = []
for r in (res_s1.get("data", {}).get("variant") or {}).get("credibleSets", {}).get("rows", []):
    st = r.get("study") or {}
    loc_rows = (r.get("locus") or {}).get("rows", [])
    pip = loc_rows[0].get("posteriorProbability") if loc_rows else None
    s1_rows.append({
        "study_id": st.get("id"),
        "type": st.get("studyType"),
        "trait_or_gene": st.get("traitFromSource") or (st.get("target") or {}).get("approvedSymbol"),
        "biosample": (st.get("biosample") or {}).get("biosampleName", ""),
        "beta": r.get("beta"),
        "p": f"{r.get('pValueMantissa', 0):.1f}e{r.get('pValueExponent', 0)}",
        "PIP": round(float(pip), 4) if pip is not None else np.nan,
        "method": r.get("finemappingMethod", ""),
    })
df_s1_fm = pd.DataFrame(s1_rows)
df_s1_fm.to_csv("results/v2_audit/s1pr4_finemapping_pip.csv", index=False)
print(df_s1_fm.head(25).to_string(index=False), flush=True)

ld_s1 = requests.get(
    "https://rest.ensembl.org/ld/human/id/rs61731111/1000GENOMES:phase_3:EUR",
    params={"r2": 0.2, "window_size": 250},
    headers=HEADERS_JSON, timeout=30
).json()
print(f"\nEUR LD proxies of rs61731111 with r2 >= 0.2: {len(ld_s1) if isinstance(ld_s1, list) else 0}", flush=True)
if isinstance(ld_s1, list):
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
