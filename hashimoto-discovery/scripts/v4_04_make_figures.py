import os
import numpy as np
import pandas as pd
import scipy.stats as stats
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

os.makedirs("results/v4_figures", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

def fmt2(val):
    return f"{float(val) + 1e-12:.2f}"

def fmt_p(pv):
    pv = float(pv)
    return f"{pv:.2f}" if pv >= 0.01 else f"{pv:.2e}"

# Load verified source tables
df_nr_all = pd.read_csv("results/v2_audit/untruncated_harmonized_NR3C2.tsv.gz", sep="\t")
df_susie  = pd.read_csv("results/v2_audit/gtex_thyroid_susie_credible_sets.csv")
df_mr     = pd.read_csv("results/v2_audit/v2_mr_summary.csv").set_index("gene")
df_coloc  = pd.read_csv("results/v2_audit/v2_official_coloc_abf.csv").set_index("gene")
df_gt     = pd.read_csv("results/v3_audit/audit4_gtex_49tissue_heterogeneity.csv").set_index("tissue")
df_faers  = pd.read_csv("results/v4_audit/v4_faers_corrected_role_denominators.csv")
df_sc     = pd.read_csv("results/v4_audit/v4_donor_scrna_with_fdr.csv")
df_ap     = pd.read_csv("results/v4_audit/v4_apremilast_all_hcp.csv")

# ==============================================================================
# FIGURE 1: NR3C2 COLOC, GTEx HETEROGENEITY + CORR BOUNDS, LINEAGE & V4 FAERS
# ==============================================================================
fig = plt.figure(figsize=(18.8, 6.4), dpi=300)
outer = gridspec.GridSpec(1, 4, width_ratios=[1.14, 0.96, 0.22, 1.38], wspace=0.40)

# --- Panel A: Untruncated ±500kb Colocalization Scatter ---
ax1 = fig.add_subplot(outer[0])
df_nr_all["mlog_e"] = -np.log10(np.clip(df_nr_all["eqtl_p"].values, 1e-300, 1.0))
df_nr_all["mlog_g"] = -np.log10(np.clip(df_nr_all["gwas_p"].values, 1e-300, 1.0))

cs_rsids = set(df_susie[df_susie["gene"] == "NR3C2"]["rsid"].dropna().tolist())
is_cs = df_nr_all["rsid"].isin(cs_rsids)
is_lead = df_nr_all["rsid"] == "rs28435578"
bg, cs, ld = df_nr_all[~is_cs & ~is_lead], df_nr_all[is_cs & ~is_lead], df_nr_all[is_lead].iloc[0]

ax1.scatter(bg["mlog_e"], bg["mlog_g"], c="#95a5a6", alpha=0.45, s=14, linewidths=0, label=f"All ±500 kb SNPs (n={len(df_nr_all):,})")
ax1.scatter(cs["mlog_e"], cs["mlog_g"], c="#1f5a8c", alpha=0.90, s=36, edgecolors="white", linewidth=0.4, zorder=4, label="SuSiE L1 credible set (11 SNPs)")
ax1.scatter([ld["mlog_e"]], [ld["mlog_g"]], c="#c0392b", s=85, marker="D", edgecolors="black", linewidth=0.7, zorder=5, label="SuSiE lead rs28435578")

ax1.annotate(
    "rs28435578\n(SuSiE L1 lead)",
    xy=(ld["mlog_e"], ld["mlog_g"]),
    xytext=(ld["mlog_e"] - 8.8, ld["mlog_g"] - 8.8),
    fontsize=7.4, fontweight="bold", color="#c0392b",
    arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.0),
)
nr_mr = df_mr.loc["NR3C2"]
nr_cl = df_coloc.loc["NR3C2"]
ax1.text(
    0.03, 0.97,
    f"Prior-sensitive coloc.abf ({int(nr_cl['n_snps_untruncated']):,} SNPs)\n"
    f"PP.H4 = {nr_cl['PP_H4_p12_1e5']:.3f} (p12 = 1e-5)\n"
    f"PP.H4 = {nr_cl['PP_H4_p12_1e6']:.3f} (p12 = 1e-6; BF = 48.7)\n"
    f"Wald OR = {nr_mr['wald_OR']:.3f}/SD (direct OR = 0.872)\n"
    f"2nd-order CI {nr_mr['CI_2nd']}, p={nr_mr['p_2nd']:.2e}\n"
    f"Steiger p = {nr_mr['steiger_p']:.2e} (F = {nr_mr['F_stat']:.1f}, k = 1 IV)",
    transform=ax1.transAxes, va="top", ha="left", fontsize=7.0,
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#f4f7fa", edgecolor="#b0c4de", lw=0.8),
)
ax1.set_xlim(-0.8, 25.4)
ax1.set_ylim(-1.2, 40.8)
ax1.set_xlabel("GTEx v8 Thyroid NR3C2 eQTL (-log10 P)")
ax1.set_ylabel("FinnGen R12 Strict AIHT GWAS (-log10 P)")
ax1.set_title("A. Prior-Sensitive 4q31.23 Colocalization (NR3C2)", pad=10)
ax1.legend(loc="lower right", fontsize=6.7, frameon=True, facecolor="white", framealpha=0.94)
ax1.grid(True, linestyle=":", alpha=0.4)

# --- Panel B: Split Stacked Subpanels (B1: GTEx Heterogeneity; B2: Paratumor PTC Lineages) ---
gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[1.12, 0.92], hspace=0.62)

ax2a = fig.add_subplot(gs_b[0])
key_tis = [
    ("Thyroid",                "Thyroid (N=574)"),
    ("Kidney_Cortex",          "Kidney Cortex (N=73)"),
    ("Heart_Left_Ventricle",   "Heart LV (N=386)"),
    ("Artery_Aorta",           "Aorta (N=387)"),
    ("Whole_Blood",            "Whole Blood (N=670)"),
    ("Pituitary",              "Pituitary (N=237)"),
    ("Adrenal_Gland",          "Adrenal (N=233)"),
]
ax2a.axvline(0.0, color="black", ls="--", lw=0.9)
for i, (tk, tlbl) in enumerate(key_tis):
    r = df_gt.loc[tk]
    nes, lo, hi = float(r["nes"]), float(r["ci_lo"]), float(r["ci_hi"])
    col = "#c0392b" if tk == "Thyroid" else "#4a5568"
    ax2a.errorbar(nes, i, xerr=[[nes - lo], [hi - nes]], fmt="o", color=col, ecolor=col, elinewidth=1.5, capsize=2.8, markersize=5.1)
ax2a.text(
    0.98, 0.05,
    "Exploratory Q49 = 423.8 (indep. approx.)\n48 non-thyroid Q = 58.4 (p=0.123)\nWorst-case rho=-1: Thy vs Kid p=1.3e-4",
    transform=ax2a.transAxes, va="bottom", ha="right", fontsize=6.3,
    bbox=dict(boxstyle="round,pad=0.26", facecolor="#f4f7fa", edgecolor="#cbd5e0", lw=0.7),
)
ax2a.set_yticks(np.arange(len(key_tis)))
ax2a.set_yticklabels([x[1] for x in key_tis], fontsize=7.2, fontweight="bold")
ax2a.invert_yaxis()
ax2a.set_xlim(-0.22, 0.82)
ax2a.set_xlabel("GTEx v8 rs28435578 NR3C2 NES (±95% CI)")
ax2a.set_title("B1. Cross-Tissue Effect Enrichment", pad=8)
ax2a.grid(axis="x", linestyle=":", alpha=0.4)

ax2b = fig.add_subplot(gs_b[1])
lin_labels = ["Thyrocyte\n(n=7,299)", "Endo/Stroma\n(n=1,314)", "T/NK Cell\n(n=28,493)", "B/Plasma\n(n=11,624)", "Myeloid\n(n=1,468)"]
pct_nr3c2   = [12.44, 3.88, 1.86, 0.97, 0.95]
pct_hsd11b2 = [ 3.47, 0.30, 0.01, 0.01, 0.20]
y_b2 = np.arange(len(lin_labels))
h = 0.36
ax2b.barh(y_b2 - h/2, pct_nr3c2,   height=h, color="#1f5a8c", label="NR3C2 (GTEx 19.31 TPM)")
ax2b.barh(y_b2 + h/2, pct_hsd11b2, height=h, color="#d35400", alpha=0.90, label="HSD11B2 (GTEx 22.90 TPM)")
for i, (vn, vh) in enumerate(zip(pct_nr3c2, pct_hsd11b2)):
    ax2b.text(vn + 0.3, i - h/2, f"{vn:.1f}%", va="center", ha="left", fontsize=6.9, color="#1f5a8c", fontweight="bold" if i == 0 else "normal")
    ax2b.text(vh + 0.3, i + h/2, f"{vh:.2f}%", va="center", ha="left", fontsize=6.8, color="#a04000", fontweight="bold" if i == 0 else "normal")
ax2b.set_yticks(y_b2)
ax2b.set_yticklabels(lin_labels, fontsize=7.1, fontweight="bold")
ax2b.invert_yaxis()
ax2b.set_xlim(0, 17.8)
ax2b.set_xlabel("% Cells Detected (Paratumor PTC, GSE184362)")
ax2b.set_title("B2. Lineage Detection (NR3C2 & HSD11B2)", pad=8)
ax2b.legend(loc="lower right", fontsize=6.3, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#cbd5e0")
ax2b.grid(axis="x", linestyle=":", alpha=0.4)

# --- Panel C: Verified Matched-Denominator FAERS Audit ---
ax3 = fig.add_subplot(outer[3])
faers_items = [
    ("HF_Spiro_Only",  "ALL_raw",     "Hypothyroidism", "HF: Spiro Only ALL (5/1,588)",       "#1f5a8c", "o"),
    ("HF_Spiro_Only",  "Role1_dedup", "Hypothyroidism", "HF: Spiro Role-1 Dedup (2/499)",     "#1f5a8c", "s"),
    ("HF_Epler_Only",  "ALL_raw",     "Hypothyroidism", "HF: Eplerenone Only ALL (3/489)",    "#8e1c1c", "o"),
    ("HF_Epler_Only",  "Role1_dedup", "Hypothyroidism", "HF: Epler Role-1 Dedup (3/198)",     "#8e1c1c", "s"),
    ("HF_Epler_Loop",  "ALL_raw",     "Hypothyroidism", "HF: Epler + Loop ALL (1/608)",       "#1f5a8c", "D"),
    ("HTN_Spiro_Only", "ALL_raw",     "Hypothyroidism", "HTN: Spiro Only ALL (15/5,570)",     "#2b83ba", "o"),
    ("HTN_Spiro_Only", "Role1_dedup", "Hypothyroidism", "HTN: Spiro Role-1 Dedup (2/1,420)",  "#2b83ba", "s"),
    ("HTN_Epler_Only", "ALL_raw",     "Hypothyroidism", "HTN: Eplerenone Only ALL (1/564)",   "#2b83ba", "o"),
    ("HF_Spiro_Only",  "HCP_raw",     "NC_Osteoarth",   "NC: HF Spiro HCP OA (4/1,088)",      "#6c7a89", "^"),
    ("HF_Epler_Loop",  "HCP_raw",     "NC_BackPain",    "NC: HF Epler+Loop HCP Back",         "#6c7a89", "^"),
    ("HTN_Spiro_Only", "ALL_raw",     "NC_BackPain",    "NC: HTN Spiro Back Pain",            "#6c7a89", "^"),
]

ax3.axhspan(-0.5, 4.5, color="#fdecea", alpha=0.35, zorder=0)
ax3.axhspan(4.5, 7.5, color="#eaf2f8", alpha=0.45, zorder=0)
ax3.axhspan(7.5, 10.5, color="#f2f4f4", alpha=0.60, zorder=0)
ax3.axvline(1.0, color="black", ls="--", lw=1.0, zorder=1)

y_c = np.arange(len(faers_items))
for i, (arm, mode, outc, lbl, col, mk) in enumerate(faers_items):
    row = df_faers[(df_faers["arm"] == arm) & (df_faers["mode"] == mode) & (df_faers["outcome"] == outc)].iloc[0]
    ror, lo, hi, pv = float(row["ror"]), float(row["ci_lo"]), float(row["ci_hi"]), float(row["fisher_p"])
    ax3.errorbar(ror, i, xerr=[[max(ror - lo, 0)], [max(hi - ror, 0)]],
                 fmt=mk, color=col, ecolor=col, elinewidth=1.4, capsize=2.8, markersize=5.2, zorder=4)
    if hi < 1.0:
        ax3.text(lo * 0.85, i, f"{fmt2(ror)} (p={fmt_p(pv)})", va="center", ha="right", fontsize=6.9, color=col,
                 bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.88), zorder=5)
    else:
        ax3.text(hi * 1.12, i, f"{fmt2(ror)} (p={fmt_p(pv)})", va="center", ha="left", fontsize=6.9,
                 fontweight="bold" if pv < 0.05 else "normal", color=col)

ax3.set_xscale("log")
ax3.set_xlim(0.05, 520.0)
ax3.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 16.0, 64.0])
ax3.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax3.set_yticks(y_c)
ax3.set_yticklabels([x[3] for x in faers_items], fontsize=7.2, fontweight="bold")
ax3.invert_yaxis()
ax3.set_xlabel("Matched-Denominator FAERS ROR (95% CI, log)\nHF vs. Loop; HTN vs. Thiazide (ALL & Role-1 Sensitivity)")
ax3.set_title("C. Audited FAERS: Principal Arms Null & Role-1 Sensitivity", pad=10)
ax3.grid(axis="x", linestyle=":", alpha=0.4)

fig.suptitle(
    "Axis 1: Prior-Sensitive Thyroid NR3C2 Colocalization, Cross-Tissue Enrichment, and Matched-Denominator FAERS Audit",
    fontsize=11.0, fontweight="bold", y=1.01
)
plt.savefig("results/v4_figures/Fig1_V4_NR3C2_Genetics_PV.png", dpi=300, bbox_inches="tight")
plt.savefig("results/v4_figures/Fig1_V4_NR3C2_Genetics_PV.pdf", bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 2: S1PR4 p.Arg243Cys FINE-MAPPING & DESCRIPTIVE DONOR-LEVEL scRNA-SEQ
# ==============================================================================
fig = plt.figure(figsize=(18.2, 6.5), dpi=300)
outer2 = gridspec.GridSpec(1, 3, width_ratios=[1.30, 1.02, 1.02], wspace=0.48)
gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer2[0], height_ratios=[0.94, 1.32], hspace=0.56)

ax2_a1 = fig.add_subplot(gs_a[0])
gwas_bin = [
    ("Autoimmune Hypothyroidism\n(GCST90837324; FG+UKB overlap)", -0.0933, 0.0140, "3.0e-11", "PIP=0.999"),
    ("Strict AIHT\n(FinnGen R12 primary; 54.8k cases)",             -0.0888, 0.0155, "9.4e-09", "Lead 19p13.3"),
    ("Broad Hypothyroidism\n(GCST90627749; 19-biobank overlap)",   -0.0968, 0.0139, "3.8e-12", "PIP=0.999"),
    ("Strict Graves' Disease\n(FinnGen R12; 4.0k cases)",          -0.1504, 0.0532, "4.7e-03", "Nom. (FDR16=0.074)"),
]
ax2_a1.axvline(1.0, color="black", ls="--", lw=0.9)
for i, (lbl, b, se, pv, tag) in enumerate(gwas_bin):
    or_v, lo, hi = np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
    col = "#1b7837" if i < 3 else "#4a5568"
    ax2_a1.errorbar(or_v, i, xerr=[[or_v - lo], [hi - or_v]], fmt="o", color=col, ecolor=col, elinewidth=1.6, capsize=3.0, markersize=5.5)
    ax2_a1.text(lo - 0.005, i, f"{tag}, p={pv}", va="center", ha="right", fontsize=6.4, fontweight="bold" if i < 3 else "normal", color=col)
ax2_a1.set_yticks(np.arange(len(gwas_bin)))
ax2_a1.set_yticklabels([x[0] for x in gwas_bin], fontsize=7.0)
ax2_a1.set_ylim(3.55, -0.55)
ax2_a1.set_xlim(0.50, 1.03)
ax2_a1.set_xlabel("Odds Ratio per T Allele (95% CI)")
ax2_a1.set_title("A1. S1PR4 p.Arg243Cys Thyroid Disease Associations", pad=8)
ax2_a1.grid(axis="x", linestyle=":", alpha=0.4)

ax2_a2 = fig.add_subplot(gs_a[1])
def se_from_bp(b, p):
    return abs(b) / stats.norm.isf(p / 2.0)

phewas_cont = [
    ("Non-Albumin Protein (Globulins)", -0.0856, 0.0105,                     "3.7e-16", "PIP=1.00"),
    ("Eosinophil Count (GCST90002381)", -0.0203, se_from_bp(-0.0203, 1.5e-37), "1.5e-37", "PIP=1.00"),
    ("Platelet Crit (UKB 30090)",       -0.0168, se_from_bp(-0.0168, 3.3e-27), "3.3e-27", "PIP=1.00"),
    ("Monocyte Count (UKB 30130)",      -0.0151, se_from_bp(-0.0151, 3.5e-21), "3.5e-21", "PIP=1.00"),
    ("Monocyte % (UKB 30190)",          -0.0136, se_from_bp(-0.0136, 4.8e-18), "4.8e-18", "PIP=1.00"),
    ("Lymphocyte Count (UKB 30120)",    -0.0107, se_from_bp(-0.0107, 3.7e-12), "3.7e-12", "PIP=1.00"),
    ("Neutrophil % (UKB 30200)",        +0.0810, 0.0100,                     "6.1e-16", "PIP=1.00"),
]
ax2_a2.axvline(0.0, color="black", ls="--", lw=0.9)
for i, (lbl, b, se, pv, pip_s) in enumerate(phewas_cont):
    col = "#2b83ba" if b < 0 else "#d95f02"
    ax2_a2.errorbar(b, i, xerr=1.96 * se, fmt="s", color=col, ecolor=col, elinewidth=1.5, capsize=3.0, markersize=5.0)
    if b < 0:
        ax2_a2.text(b - 1.96 * se - 0.006, i, f"{pip_s}, p={pv}", va="center", ha="right", fontsize=6.6, color=col, fontweight="bold")
    else:
        ax2_a2.text(b + 1.96 * se + 0.006, i, f"{pip_s}, p={pv}", va="center", ha="left", fontsize=6.6, color=col, fontweight="bold")
ax2_a2.set_yticks(np.arange(len(phewas_cont)))
ax2_a2.set_yticklabels([x[0] for x in phewas_cont], fontsize=7.2)
ax2_a2.set_ylim(6.55, -0.55)
ax2_a2.set_xlim(-0.30, 0.25)
ax2_a2.set_xlabel("Standardized Beta per T Allele (±95% CI)")
ax2_a2.set_title("A2. Fine-Mapped Leukocyte & Globulin PheWAS", pad=8)
ax2_a2.grid(axis="x", linestyle=":", alpha=0.4)

# --- Panel B: Descriptive Donor-Level T/NK Co-Expression (NO significance stars; BH-FDR >= 0.115) ---
ax2_b = fig.add_subplot(outer2[1])
sub_t = df_sc[df_sc["lineage"].str.contains("NK", na=False)].sort_values("median_slope", ascending=False).reset_index(drop=True)
ax2_b.axvline(0.0, color="black", ls="--", lw=0.9)
for i, row in sub_t.iterrows():
    med, mn, mx = float(row["median_slope"]), float(row["min_slope"]), float(row["max_slope"])
    npos, nneg, nd = int(row["n_pos"]), int(row["n_neg"]), int(row["n_donors"])
    unanimous = (max(npos, nneg) == nd)
    near_u = (max(npos, nneg) == nd - 1)
    if unanimous and med > 0:
        col = "#1b7837"
    elif unanimous and med < 0:
        col = "#762a83"
    elif near_u and med > 0:
        col = "#66a61e"
    elif near_u and med < 0:
        col = "#9970ab"
    else:
        col = "#95a5a6"
    ax2_b.hlines(i, mn, mx, color=col, lw=1.8, alpha=0.85)
    ax2_b.scatter([med], [i], color=col, s=36, zorder=4, edgecolors="white", linewidth=0.5)
    conc_lbl = f"{max(npos, nneg)}/{nd} {'(+)' if npos >= nneg else '(-)'}"
    tx = max(mx, 0.015) + 0.025
    ax2_b.text(tx, i, conc_lbl, va="center", ha="left", fontsize=6.9, fontweight="bold" if unanimous else "normal", color=col,
               bbox=dict(boxstyle="round,pad=0.07", facecolor="white", edgecolor="none", alpha=0.90), zorder=5)
ax2_b.set_yticks(np.arange(len(sub_t)))
ax2_b.set_yticklabels(sub_t["gene"], fontweight="bold")
ax2_b.invert_yaxis()
ax2_b.set_xlim(-0.22, 0.92)
ax2_b.set_xlabel("Within-Donor Adjusted Slope: Median & [Min–Max]")
ax2_b.set_title("B. Descriptive T/NK Donor Concordance\n(Paratumor PTC; G=6; All Exact BH-FDR ≥ 0.115)", pad=8)
ax2_b.grid(axis="x", linestyle=":", alpha=0.4)

# --- Panel C: Descriptive Donor-Level Myeloid Co-Expression (BH-FDR >= 0.563) ---
ax2_c = fig.add_subplot(outer2[2])
sub_m = df_sc[df_sc["lineage"].str.contains("Myeloid", na=False)].sort_values("median_slope", ascending=False).reset_index(drop=True)
ax2_c.axvline(0.0, color="black", ls="--", lw=0.9)
for i, row in sub_m.iterrows():
    med, mn, mx = float(row["median_slope"]), float(row["min_slope"]), float(row["max_slope"])
    npos, nneg, nd = int(row["n_pos"]), int(row["n_neg"]), int(row["n_donors"])
    unanimous = (max(npos, nneg) == nd)
    col = "#2b83ba" if (unanimous and med < 0) else ("#d95f02" if (unanimous and med > 0) else "#95a5a6")
    ax2_c.hlines(i, mn, mx, color=col, lw=1.8, alpha=0.85)
    ax2_c.scatter([med], [i], color=col, s=36, zorder=4, edgecolors="white", linewidth=0.5)
    conc_lbl = f"{max(npos, nneg)}/{nd} {'(+)' if npos >= nneg else '(-)'}"
    tx = max(mx, 0.02) + 0.06
    ax2_c.text(tx, i, conc_lbl, va="center", ha="left", fontsize=6.9, fontweight="bold" if unanimous else "normal", color=col,
               bbox=dict(boxstyle="round,pad=0.07", facecolor="white", edgecolor="none", alpha=0.90), zorder=5)
ax2_c.set_yticks(np.arange(len(sub_m)))
ax2_c.set_yticklabels(sub_m["gene"], fontweight="bold")
ax2_c.invert_yaxis()
ax2_c.set_xlim(-1.08, 1.38)
ax2_c.set_xlabel("Within-Donor Adjusted Slope: Median & [Min–Max]")
ax2_c.set_title("C. Descriptive Myeloid Donor Concordance\n(Paratumor PTC; G=5; All Exact BH-FDR ≥ 0.563)", pad=8)
ax2_c.grid(axis="x", linestyle=":", alpha=0.4)

fig.suptitle(
    "Axis 2: Fine-Mapped S1PR4 p.Arg243Cys (rs61731111, PIP ≈ 1.0) and Exploratory Donor-Level Paratumor PTC Profiling",
    fontsize=11.0, fontweight="bold", y=1.01
)
plt.savefig("results/v4_figures/Fig2_V4_S1PR4_FineMapping_scRNA.png", dpi=300, bbox_inches="tight")
plt.savefig("results/v4_figures/Fig2_V4_S1PR4_FineMapping_scRNA.pdf", bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 3: EXACT 2x2 APREMILAST BENCHMARK (ALL & HCP-STRATIFIED)
# ==============================================================================
label_map = {
    "Hypothyroidism":  "Hypothyroidism (Target)",
    "Hyperthyroidism": "Hyperthyroidism (Dir. Ctrl)",
    "Hypertension":    "Hypertension (Neg. Ctrl)",
    "Diabetes":        "Diabetes Mellitus (Neg. Ctrl)",
    "Osteoarthritis":  "Osteoarthritis (Neg. Ctrl)",
}
outs_order = ["Hypothyroidism", "Hyperthyroidism", "Hypertension", "Diabetes", "Osteoarthritis"]
ap_all = df_ap[df_ap["stratum"] == "ALL"].set_index("outcome").reindex(outs_order)
ap_hcp = df_ap[df_ap["stratum"] == "HCP"].set_index("outcome").reindex(outs_order)

fig, ax = plt.subplots(figsize=(9.0, 4.8), dpi=300)
ax.axvline(1.0, color="black", ls="--", lw=1.0, zorder=1)
dy = 0.16
for i, outk in enumerate(outs_order):
    # ALL stratum
    rA, loA, hiA, pA = float(ap_all.loc[outk, "ror"]), float(ap_all.loc[outk, "ci_lo"]), float(ap_all.loc[outk, "ci_hi"]), float(ap_all.loc[outk, "fisher_p"])
    aA, cA = int(ap_all.loc[outk, "a"]), int(ap_all.loc[outk, "c"])
    colA = "#c0392b" if i == 0 else "#2c3e50"
    ax.errorbar(rA, i - dy, xerr=[[rA - loA], [hiA - rA]], fmt="o", color=colA, ecolor=colA, elinewidth=1.6, capsize=3.2, markersize=5.8, zorder=4,
                label="All Reports (N=63,765 vs 95,199)" if i == 1 else None)
    ax.text(hiA * 1.10, i - dy, f"ALL: {fmt2(rA)} [{fmt2(loA)}–{fmt2(hiA)}] ({aA} vs {cA}; p={pA:.1e})",
            va="center", ha="left", fontsize=7.1, color=colA, fontweight="bold" if i == 0 else "normal",
            bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.90), zorder=5)
    # HCP stratum
    rH, loH, hiH, pH = float(ap_hcp.loc[outk, "ror"]), float(ap_hcp.loc[outk, "ci_lo"]), float(ap_hcp.loc[outk, "ci_hi"]), float(ap_hcp.loc[outk, "fisher_p"])
    aH, cH = int(ap_hcp.loc[outk, "a"]), int(ap_hcp.loc[outk, "c"])
    colH = "#e67e22" if i == 0 else "#7f8c8d"
    ax.errorbar(rH, i + dy, xerr=[[rH - loH], [hiH - rH]], fmt="s", color=colH, ecolor=colH, elinewidth=1.4, capsize=3.0, markersize=5.0, zorder=4,
                label="HCP Only (N=47,151 vs 35,905)" if i == 1 else None)
    ax.text(hiH * 1.10, i + dy, f"HCP: {fmt2(rH)} [{fmt2(loH)}–{fmt2(hiH)}] ({aH} vs {cH}; p={pH:.1e})",
            va="center", ha="left", fontsize=6.9, color=colH,
            bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.90), zorder=5)

ax.set_xscale("log")
ax.set_xlim(0.045, 7.2)
ax.set_xticks([0.05, 0.1, 0.25, 0.5, 1.0, 2.0])
ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax.set_yticks(np.arange(len(outs_order)))
ax.set_yticklabels([label_map[k] for k in outs_order], fontweight="bold")
ax.invert_yaxis()
ax.set_xlabel("Mutually Exclusive Psoriasis FAERS ROR (95% CI, log scale)\nApremilast vs. Pooled Methotrexate / Adalimumab / Ustekinumab")
ax.set_title("Methodological Rigor Benchmark: Exact 2×2 Apremilast Negative Controls (ALL & HCP)\n(Consistent With Broad Differences in Reporting Patterns Across Unrelated Comorbidities)")
ax.legend(loc="lower right", fontsize=7.4, frameon=True, facecolor="white", framealpha=0.95)
ax.grid(axis="x", linestyle=":", alpha=0.4)
plt.savefig("results/v4_figures/Fig3_V4_Apremilast_Falsification.png", dpi=300, bbox_inches="tight")
plt.savefig("results/v4_figures/Fig3_V4_Apremilast_Falsification.pdf", bbox_inches="tight")
plt.close()

print("V4_FIGURES_OK")
