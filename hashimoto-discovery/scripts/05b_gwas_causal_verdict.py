import os
import gzip
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats
from scipy.special import logsumexp

TARGETS = ["NR3C2", "S1PR4", "PDE8B", "ITK", "TBXAS1", "PDE4A", "TYK2", "JAK1"]

GENE_COORDS = {
    "S1PR4":  ("19", 3172346,   3180332),
    "NR3C2":  ("4",  148078762, 148444698),
    "PDE8B":  ("5",  77210449,  77429807),
    "ITK":    ("5",  157142933, 157255191),
    "TBXAS1": ("7",  139777051, 140020325),
    "PDE4A":  ("19", 10416773,  10469631),
    "TYK2":   ("19", 10350529,  10380676),
    "JAK1":   ("1",  64833229,  64966504),
}

print("==========================================================")
print("1. LOCATING & DOWNLOADING FINNGEN R12 E4_HYTHY_AI_STRICT")
print("==========================================================")
gwas_path = "data/raw/finngen_R12_E4_HYTHY_AI_STRICT.gz"
os.makedirs("data/raw", exist_ok=True)

if not os.path.exists(gwas_path) or os.path.getsize(gwas_path) < 100_000_000:
    manifest_url = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv"
    print("  Fetching FinnGen R12 manifest...")
    mr = requests.get(manifest_url, timeout=60)
    mr.raise_for_status()
    dl_url = None
    for line in mr.text.splitlines():
        if line.startswith("E4_HYTHY_AI_STRICT\t"):
            parts = line.split("\t")
            print(f"  Manifest match: {parts[0]} | {parts[2]} | cases={parts[4]} | controls={parts[5]}")
            for p in parts:
                if "https://" in p and p.endswith(".gz"):
                    dl_url = p.strip()
                    break
            break
    if not dl_url:
        dl_url = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_E4_HYTHY_AI_STRICT.gz"
    print(f"  Downloading from Google Cloud Storage:\n    {dl_url}")
    with requests.get(dl_url, stream=True, timeout=300) as resp:
        resp.raise_for_status()
        with open(gwas_path, "wb") as f:
            for chunk in resp.iter_content(chunk_size=4 * 1024 * 1024):
                f.write(chunk)
    print(f"  Done! Size: {os.path.getsize(gwas_path)/(1024*1024):.1f} MB")
else:
    print(f"  Cached: {gwas_path} ({os.path.getsize(gwas_path)/(1024*1024):.1f} MB)")

with gzip.open(gwas_path, "rt") as f:
    header = f.readline().strip().split("\t")
print("  Columns:", header)

def pick_col(cands):
    for c in cands:
        if c in header:
            return c
    return None

c_chr  = pick_col(["#chrom", "chrom", "chromosome"])
c_pos  = pick_col(["pos", "base_pair_location"])
c_ref  = pick_col(["ref", "other_allele"])
c_alt  = pick_col(["alt", "effect_allele"])
c_beta = pick_col(["beta"])
c_se   = pick_col(["sebeta", "standard_error"])
c_p    = pick_col(["pval", "p_value"])
c_rsid = pick_col(["rsids", "rsid"])
c_af   = pick_col(["af_alt", "effect_allele_frequency"])

use_cols = [c for c in [c_chr, c_pos, c_ref, c_alt, c_beta, c_se, c_p, c_rsid, c_af] if c]

print("\n==========================================================")
print("2. SLICING ±500kb cis-WINDOWS FOR ALL 8 TARGETS")
print("==========================================================")
PAD = 500_000
windows = [(sym, ch, max(1, st - PAD), en + PAD) for sym, (ch, st, en) in GENE_COORDS.items()]
target_chroms = set(w[1] for w in windows)

cis_chunks = []
for chunk in pd.read_csv(gwas_path, sep="\t", usecols=use_cols, chunksize=500_000, low_memory=False):
    chunk[c_chr] = chunk[c_chr].astype(str).str.replace("chr", "", regex=False)
    sub = chunk[chunk[c_chr].isin(target_chroms)]
    if sub.empty:
        continue
    pos_num = pd.to_numeric(sub[c_pos], errors="coerce")
    for sym, ch, lo, hi in windows:
        m = (sub[c_chr] == ch) & (pos_num >= lo) & (pos_num <= hi)
        if m.any():
            hit = sub.loc[m].copy()
            hit["target_gene"] = sym
            cis_chunks.append(hit)

df_cis = pd.concat(cis_chunks, ignore_index=True).rename(columns={
    c_chr: "chr", c_pos: "pos", c_ref: "oa", c_alt: "ea",
    c_beta: "gwas_beta", c_se: "gwas_se", c_p: "gwas_p"
})
if c_rsid:
    df_cis = df_cis.rename(columns={c_rsid: "rsid"})
if c_af:
    df_cis = df_cis.rename(columns={c_af: "eaf"})

df_cis["pos"] = pd.to_numeric(df_cis["pos"], errors="coerce")
df_cis["gwas_beta"] = pd.to_numeric(df_cis["gwas_beta"], errors="coerce")
df_cis["gwas_se"] = pd.to_numeric(df_cis["gwas_se"], errors="coerce")
df_cis["gwas_p"] = pd.to_numeric(df_cis["gwas_p"], errors="coerce")
df_cis["ea"] = df_cis["ea"].astype(str).str.upper()
df_cis["oa"] = df_cis["oa"].astype(str).str.upper()

os.makedirs("data/processed", exist_ok=True)
df_cis.to_csv("data/processed/finngen_r12_ht_cis_windows.tsv.gz", sep="\t", index=False, compression="gzip")
print(f"  Saved {len(df_cis):,} FinnGen R12 cis-window variants.")

print("\n==========================================================")
print("3. PEAK FINNGEN R12 AUTOIMMUNE HYPOTHYROIDISM GWAS SIGNALS")
print("==========================================================")
peak_rows = []
for sym in TARGETS:
    s = df_cis[df_cis["target_gene"] == sym].dropna(subset=["gwas_p"])
    if s.empty:
        continue
    best = s.loc[s["gwas_p"].idxmin()]
    peak_rows.append({
        "gene": sym,
        "n_snps": len(s),
        "lead_rsid": str(best.get("rsid", ""))[:18],
        "chr_pos": f"{best['chr']}:{int(best['pos'])}",
        "alt_ref": f"{best['ea']}/{best['oa']}",
        "beta": round(float(best["gwas_beta"]), 4),
        "se": round(float(best["gwas_se"]), 4),
        "gwas_p": f"{float(best['gwas_p']):.2e}",
    })
print(pd.DataFrame(peak_rows).to_string(index=False))

print("\n==========================================================")
print("4. CAUSAL DIRECTION VERDICT (GTEx v8 cis-eQTL -> FINNGEN R12 HT)")
print("==========================================================")
df_eqtl = pd.read_csv("results/tables/gtex_cis_eqtls.csv", dtype={"chr": str})
df_eqtl["chr"] = df_eqtl["chr"].str.replace("chr", "", regex=False)
df_eqtl["alt"] = df_eqtl["alt"].str.upper()
df_eqtl["ref"] = df_eqtl["ref"].str.upper()

merged = df_eqtl.merge(
    df_cis,
    left_on=["gene", "chr", "pos"],
    right_on=["target_gene", "chr", "pos"],
    how="inner",
    suffixes=("_eqtl", "_gwas")
)

aligned = []
for _, r in merged.iterrows():
    if r["alt"] == r["ea"] and r["ref"] == r["oa"]:
        g_beta = r["gwas_beta"]
    elif r["alt"] == r["oa"] and r["ref"] == r["ea"]:
        g_beta = -r["gwas_beta"]
    else:
        continue
    aligned.append({
        "gene": r["gene"],
        "tissue": r["tissue"],
        "rsid": r["rsid_eqtl"] if pd.notna(r["rsid_eqtl"]) and str(r["rsid_eqtl"]) else str(r.get("rsid_gwas", "")),
        "chr_pos": f"{r['chr']}:{int(r['pos'])}",
        "eqtl_beta": float(r["eqtl_beta"]),
        "eqtl_p": float(r["eqtl_p"]),
        "gwas_beta_aligned": float(g_beta),
        "gwas_se": float(r["gwas_se"]),
        "gwas_p": float(r["gwas_p"]),
    })

df_al = pd.DataFrame(aligned)
df_al.to_csv("results/tables/harmonized_eqtl_finngen_ht.csv", index=False)

def approx_coloc_abf(b1, p1_vals, b2, se2, W1=0.15**2, W2=0.2**2, pr1=1e-4, pr2=1e-4, pr12=1e-5):
    z1 = np.sign(b1) * stats.norm.isf(np.clip(p1_vals, 1e-300, 1.0) / 2.0)
    se1 = np.abs(b1) / np.maximum(np.abs(z1), 1e-6)
    V1 = se1 ** 2
    V2 = se2 ** 2
    r1 = W1 / (W1 + V1)
    r2 = W2 / (W2 + V2)
    z2 = b2 / se2
    labf1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    labf2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))

    ls1 = logsumexp(labf1)
    ls2 = logsumexp(labf2)
    ls12 = logsumexp(labf1 + labf2)

    lH0 = 0.0
    lH1 = np.log(pr1) + ls1
    lH2 = np.log(pr2) + ls2
    # H3 excludes i == j term
    diff = (ls1 + ls2) - ls12
    lH3 = np.log(pr1) + np.log(pr2) + (ls1 + ls2 + np.log(-np.expm1(-diff)) if diff > 1e-12 else -1e9)
    lH4 = np.log(pr12) + ls12

    all_l = np.array([lH0, lH1, lH2, lH3, lH4])
    pps = np.exp(all_l - logsumexp(all_l))
    return float(pps[3]), float(pps[4])

mr_rows = []
for (sym, tis), grp in df_al.groupby(["gene", "tissue"]):
    grp = grp.dropna(subset=["eqtl_beta", "eqtl_p", "gwas_beta_aligned", "gwas_se", "gwas_p"])
    if grp.empty:
        continue
    # Lead cis-eQTL instrument
    top = grp.loc[grp["eqtl_p"].idxmin()]
    wald_b = top["gwas_beta_aligned"] / top["eqtl_beta"]
    wald_se = abs(top["gwas_se"] / top["eqtl_beta"])
    z = wald_b / wald_se
    p_mr = 2 * stats.norm.sf(abs(z))
    or_val = np.exp(wald_b)
    ci_lo = np.exp(wald_b - 1.96 * wald_se)
    ci_hi = np.exp(wald_b + 1.96 * wald_se)

    # Also check best GWAS-hitting eQTL in the matched set
    best_g = grp.loc[grp["gwas_p"].idxmin()]
    pp3, pp4 = approx_coloc_abf(
        grp["eqtl_beta"].values, grp["eqtl_p"].values,
        grp["gwas_beta_aligned"].values, grp["gwas_se"].values
    )

    if p_mr < 0.05:
        verdict = "INHIBITOR/ANTAGONIST PROTECTS" if wald_b > 0 else "AGONIST PROTECTS (BLOCKING HARMS!)"
    else:
        verdict = "NULL AT LEAD eQTL"

    mr_rows.append({
        "gene": sym,
        "tissue": tis,
        "n_eqtl": len(grp),
        "lead_eqtl": str(top["rsid"])[:14],
        "eqtl_p": f"{top['eqtl_p']:.1e}",
        "gwas_p": f"{top['gwas_p']:.1e}",
        "best_gwas_p_in_eqtls": f"{best_g['gwas_p']:.1e}",
        "OR_per_SD": round(float(or_val), 3),
        "CI_95": f"[{ci_lo:.2f}-{ci_hi:.2f}]",
        "MR_p": f"{p_mr:.2e}",
        "PP_H4_screen": round(pp4, 3),
        "THERAPEUTIC_VERDICT": verdict,
    })

df_mr = pd.DataFrame(mr_rows).sort_values(["PP_H4_screen", "gene"], ascending=[False, True])
df_mr.to_csv("results/tables/finngen_r12_causal_verdict.csv", index=False)
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print(df_mr.to_string(index=False))
