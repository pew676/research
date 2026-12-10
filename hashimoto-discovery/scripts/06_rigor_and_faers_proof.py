import time
import requests
import numpy as np
import pandas as pd
import scipy.stats as stats

HEADERS_JSON = {"Content-Type": "application/json", "Accept": "application/json"}

print("==========================================================")
print("TEST 1: ENSEMBL VEP FUNCTIONAL PROOF FOR S1PR4 rs61731111 (R243C)")
print("==========================================================")
try:
    vep = requests.get(
        "https://rest.ensembl.org/vep/human/id/rs61731111",
        params={"CADD": 1, "AlphaMissense": 1, "canonical": 1},
        headers=HEADERS_JSON,
        timeout=30
    ).json()
    for item in vep:
        print(f"  Variant: {item.get('id')} | Alleles: {item.get('allele_string')} | Most severe: {item.get('most_severe_consequence')}")
        for tc in item.get("transcript_consequences", []):
            if tc.get("gene_symbol") == "S1PR4" and tc.get("canonical") == 1:
                print(f"    Gene: {tc.get('gene_symbol')} | Amino acid: {tc.get('amino_acids')} (pos {tc.get('protein_start')})")
                print(f"    SIFT: {tc.get('sift_prediction')} ({tc.get('sift_score')}) | PolyPhen: {tc.get('polyphen_prediction')} ({tc.get('polyphen_score')})")
                print(f"    CADD phred: {tc.get('cadd_phred')} | AlphaMissense: {tc.get('alphamissense')}")
except Exception as e:
    print("  Ensembl VEP warning:", e)

print("\n==========================================================")
print("TEST 2: LD INDEPENDENCE CHECK (PDE4A vs TYK2 & NR3C2 PEAK)")
print("==========================================================")
ld_pairs = [
    ("PDE4A_eQTL_vs_TYK2_P1104A", "rs539820608", "rs34536443"),
    ("PDE4A_Blood_vs_TYK2_P1104A", "rs145530718", "rs34536443"),
    ("NR3C2_eQTL_vs_NR3C2_GWAS_peak", "rs34334084", "rs10009291"),
    ("PDE8B_eQTL_vs_PDE8B_GWAS_peak", "rs6885099", "rs2046045"),
]

# Also check allele frequencies & nearest_genes directly in our FinnGen R12 slice
df_cis = pd.read_csv("data/processed/finngen_r12_ht_cis_windows.tsv.gz", sep="\t", low_memory=False)
print("  Local FinnGen R12 SNP Check:")
for rsid in ["rs539820608", "rs145530718", "rs34536443", "rs34334084", "rs10009291", "rs61731111", "rs6885099", "rs2046045"]:
    sub = df_cis[df_cis["rsid"].astype(str).str.contains(rsid, na=False)].drop_duplicates(subset=["chr", "pos"])
    if not sub.empty:
        r = sub.iloc[0]
        print(f"    {rsid:12s} | chr{r['chr']}:{int(r['pos']):<10d} | {r['ea']}/{r['oa']} | af={r.get('eaf', np.nan):.4f} | beta={r['gwas_beta']:+.4f} | p={r['gwas_p']:.2e}")

print("\n  1000 Genomes European (EUR) LD Pairwise Check via Ensembl:")
for label, snp1, snp2 in ld_pairs:
    try:
        url = f"https://rest.ensembl.org/ld/human/pairwise/{snp1}/{snp2}"
        res = requests.get(url, params={"population_name": "1000GENOMES:phase_3:EUR"}, headers=HEADERS_JSON, timeout=30)
        if res.status_code == 200 and res.json():
            d = res.json()[0]
            print(f"    {label:32s} | {snp1} vs {snp2} -> r2 = {float(d['r2']):.4f}, D' = {float(d['d_prime']):.4f}")
        else:
            print(f"    {label:32s} | {snp1} vs {snp2} -> HTTP {res.status_code} (likely r2 < 0.05 or rare/indel in 1KG)")
    except Exception as e:
        print(f"    {label:32s} | Error: {e}")
    time.sleep(0.25)

print("\n==========================================================")
print("TEST 3: LIVE OPENFDA FAERS REAL-WORLD PATIENT PROOF (MILLIONS OF REPORTS)")
print("==========================================================")
FDA_URL = "https://api.fda.gov/drug/event.json"

def fda_count(search_query):
    for attempt in range(3):
        try:
            r = requests.get(FDA_URL, params={"search": search_query, "limit": 1}, timeout=30)
            if r.status_code == 404:
                return 0
            if r.status_code == 200:
                return int(r.json()["meta"]["results"]["total"])
            if r.status_code == 429:
                time.sleep(2.0)
                continue
        except Exception:
            time.sleep(1.0)
    return np.nan

# Get global FAERS baseline totals
print("  Fetching global FDA FAERS denominator counts...")
N_TOTAL = fda_count("_exists_:patient.drug.medicinalproduct")
N_HYPO  = fda_count('patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"')
N_AUTO_THY = fda_count('patient.reaction.reactionmeddrapt.exact:("AUTOIMMUNE THYROIDITIS" OR "HASHIMOTO\'S THYROIDITIS" OR "THYROIDITIS" OR "HYPOTHYROIDISM")')
print(f"  Global FAERS reports: {N_TOTAL:,} | Hypothyroidism: {N_HYPO:,} | Thyroiditis/Hypo composite: {N_AUTO_THY:,}")

DRUGS_TO_TEST = [
    # Positive controls (known thyroid toxicants)
    ("Positive_Control", "AMIODARONE"),
    ("Positive_Control", "LITHIUM"),
    ("Positive_Control", "PEMBROLIZUMAB"),
    # NR3C2 Antagonists (Safety discovery hypothesis!)
    ("NR3C2_Blocker", "SPIRONOLACTONE"),
    ("NR3C2_Blocker", "EPLERENONE"),
    ("NR3C2_Blocker", "FINERENONE"),
    # Active Diuretic Comparators (same patient population, no NR3C2 block)
    ("Diuretic_Control", "HYDROCHLOROTHIAZIDE"),
    ("Diuretic_Control", "FUROSEMIDE"),
    ("Diuretic_Control", "CHLORTHALIDONE"),
    ("Diuretic_Control", "AMILORIDE"),
    # PDE4 Inhibitors (Therapeutic repurposing hypothesis)
    ("PDE4_Inhibitor", "APREMILAST"),
    ("PDE4_Inhibitor", "ROFLUMILAST"),
    # S1P Modulators (S1PR4 hypothesis)
    ("S1P_Modulator", "ETRASIMOD"),
    ("S1P_Modulator", "FINGOLIMOD"),
    ("S1P_Modulator", "SIPONIMOD"),
    ("S1P_Modulator", "OZANIMOD"),
    # JAK/ITK Benchmarks & Autoimmune Comparators
    ("JAK_Benchmark", "TOFACITINIB"),
    ("JAK_Benchmark", "UPADACITINIB"),
    ("Autoimmune_Control", "METHOTREXATE"),
    ("Autoimmune_Control", "ADALIMUMAB"),
]

def calc_ror(a, b, c, d):
    if a == 0 or b == 0 or c == 0 or d == 0:
        # Haldane-Anscombe correction for 0 cells
        a2, b2, c2, d2 = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a2, b2, c2, d2 = float(a), float(b), float(c), float(d)
    ror = (a2 * d2) / (b2 * c2)
    se = np.sqrt(1/a2 + 1/b2 + 1/c2 + 1/d2)
    lo = np.exp(np.log(ror) - 1.96 * se)
    hi = np.exp(np.log(ror) + 1.96 * se)
    _, pval = stats.fisher_exact([[a, b], [c, d]])
    return ror, lo, hi, pval

faers_rows = []
for grp, drug in DRUGS_TO_TEST:
    q_drug = f'patient.drug.openfda.generic_name.exact:"{drug}"'
    n_drug = fda_count(q_drug)
    time.sleep(0.22)
    if not n_drug or np.isnan(n_drug) or n_drug < 50:
        # Fallback to medicinalproduct if generic_name exact misses
        q_drug = f'patient.drug.medicinalproduct.exact:"{drug}"'
        n_drug = fda_count(q_drug)
        time.sleep(0.22)

    a_hypo = fda_count(f'{q_drug} AND patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"')
    time.sleep(0.22)
    a_ait = fda_count(f'{q_drug} AND patient.reaction.reactionmeddrapt.exact:("AUTOIMMUNE THYROIDITIS" OR "THYROIDITIS")')
    time.sleep(0.22)

    if n_drug and n_drug > 0:
        b = max(0, n_drug - a_hypo)
        c = max(0, N_HYPO - a_hypo)
        d = max(0, N_TOTAL - n_drug - c)
        ror, lo, hi, pval = calc_ror(a_hypo, b, c, d)
        rate_per_10k = (a_hypo / n_drug) * 10000
    else:
        ror, lo, hi, pval, rate_per_10k = np.nan, np.nan, np.nan, np.nan, np.nan

    faers_rows.append({
        "group": grp,
        "drug": drug,
        "total_reports": int(n_drug) if pd.notna(n_drug) else 0,
        "hypo_cases": int(a_hypo) if pd.notna(a_hypo) else 0,
        "thyroiditis_cases": int(a_ait) if pd.notna(a_ait) else 0,
        "hypo_per_10k": round(rate_per_10k, 1) if pd.notna(rate_per_10k) else np.nan,
        "ROR_vs_FAERS": round(ror, 2) if pd.notna(ror) else np.nan,
        "CI_95": f"[{lo:.2f}-{hi:.2f}]" if pd.notna(lo) else "",
        "p_val": f"{pval:.2e}" if pd.notna(pval) else "",
    })

df_faers = pd.DataFrame(faers_rows)
df_faers.to_csv("results/tables/faers_thyroid_signals.csv", index=False)
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)
print("\n=== FDA FAERS HYPOTHYROIDISM & THYROIDITIS DISPROPORTIONALITY ===")
print(df_faers.to_string(index=False))

# Head-to-head Active-Comparator ROR: Spironolactone & Eplerenone vs Hydrochlorothiazide/Furosemide/Amiloride
print("\n=== ACTIVE-COMPARATOR HEAD-TO-HEAD: NR3C2 BLOCKERS vs OTHER DIURETICS ===")
ctrl_sub = df_faers[df_faers["group"] == "Diuretic_Control"]
ctrl_a = ctrl_sub["hypo_cases"].sum()
ctrl_n = ctrl_sub["total_reports"].sum()
ctrl_b = ctrl_n - ctrl_a

for drug in ["SPIRONOLACTONE", "EPLERENONE", "FINERENONE"]:
    row = df_faers[df_faers["drug"] == drug].iloc[0]
    if row["total_reports"] > 0:
        a = row["hypo_cases"]
        b = row["total_reports"] - a
        ror, lo, hi, pval = calc_ror(a, b, ctrl_a, ctrl_b)
        print(f"  {drug:16s} vs Pooled Other Diuretics -> ROR = {ror:.2f} [{lo:.2f}-{hi:.2f}], p = {pval:.2e} ({row['hypo_per_10k']}/10k vs {ctrl_a/ctrl_n*10000:.1f}/10k)")

# Sex-stratified check for Spironolactone vs Hydrochlorothiazide (FDA patientsex: 2=Female, 1=Male)
print("\n=== SEX-STRATIFIED CHECK: SPIRONOLACTONE vs HYDROCHLOROTHIAZIDE ===")
for sex_code, sex_label in [("2", "FEMALE"), ("1", "MALE")]:
    sp_n = fda_count(f'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND patient.patientsex:{sex_code}')
    sp_a = fda_count(f'patient.drug.openfda.generic_name.exact:"SPIRONOLACTONE" AND patient.patientsex:{sex_code} AND patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"')
    hc_n = fda_count(f'patient.drug.openfda.generic_name.exact:"HYDROCHLOROTHIAZIDE" AND patient.patientsex:{sex_code}')
    hc_a = fda_count(f'patient.drug.openfda.generic_name.exact:"HYDROCHLOROTHIAZIDE" AND patient.patientsex:{sex_code} AND patient.reaction.reactionmeddrapt.exact:"HYPOTHYROIDISM"')
    time.sleep(0.25)
    ror, lo, hi, pval = calc_ror(sp_a, sp_n - sp_a, hc_a, hc_n - hc_a)
    print(f"  {sex_label:6s} | Spiro: {sp_a}/{sp_n:,} ({sp_a/max(sp_n,1)*10000:.1f}/10k) vs HCTZ: {hc_a}/{hc_n:,} ({hc_a/max(hc_n,1)*10000:.1f}/10k) -> ROR = {ror:.2f} [{lo:.2f}-{hi:.2f}], p = {pval:.2e}")
