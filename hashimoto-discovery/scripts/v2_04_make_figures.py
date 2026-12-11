import os
import re
import numpy as np
import pandas as pd
import scipy.stats as stats
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

os.makedirs("results/v2_figures", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.6,
    "axes.titlesize": 9.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

def parse_ci(ci_str):
    m = re.findall(r"[0-9.]+", str(ci_str))
    return float(m[0]), float(m[1])

def fmt2(val):
    return f"{val + 1e-12:.2f}"

# ==============================================================================
# FIGURE 1: NR3C2 UNTRUNCATED COLOCALIZATION, EXPRESSION, & STRATIFIED FAERS
# ==============================================================================
df_nr_all = pd.read_csv("results/v2_audit/untruncated_harmonized_NR3C2.tsv.gz", sep="\t")
df_susie  = pd.read_csv("results/v2_audit/gtex_thyroid_susie_credible_sets.csv")
df_pct    = pd.read_csv("results/tables/target_pct_by_celltype.csv", index_col=0)
df_tpm    = pd.read_csv("results/v2_audit/gtex_v8_median_tpm.csv")
df_faers  = pd.read_csv("results/v2_audit/faers_v2_mutually_exclusive_rors.csv")

# 4-column GridSpec with dedicated empty gutter (col 2) so Panel C y-labels NEVER touch Panel B
fig = plt.figure(figsize=(18.2, 6.0), dpi=300)
outer = gridspec.GridSpec(1, 4, width_ratios=[1.12, 0.94, 0.24, 1.32], wspace=0.28)

# --- Panel A: Untruncated ±500kb Colocalization Scatter (3,365 SNPs) ---
ax1 = fig.add_subplot(outer[0])
df_nr_all["mlog_e"] = -np.log10(np.clip(df_nr_all["eqtl_p"].values, 1e-300, 1.0))
df_nr_all["mlog_g"] = -np.log10(np.clip(df_nr_all["gwas_p"].values, 1e-300, 1.0))

cs_rsids = set(df_susie[df_susie["gene"] == "NR3C2"]["rsid"].dropna().tolist())
is_cs = df_nr_all["rsid"].isin(cs_rsids)
is_lead = df_nr_all["rsid"] == "rs28435578"

bg = df_nr_all[~is_cs & ~is_lead]
cs = df_nr_all[is_cs & ~is_lead]
ld = df_nr_all[is_lead].iloc[0]

ax1.scatter(bg["mlog_e"], bg["mlog_g"], c="#95a5a6", alpha=0.45, s=14, linewidths=0, label=f"All ±500 kb SNPs (n={len(df_nr_all):,})")
ax1.scatter(cs["mlog_e"], cs["mlog_g"], c="#1f5a8c", alpha=0.90, s=36, edgecolors="white", linewidth=0.4, zorder=4, label="SuSiE L1 credible set (11 SNPs)")
ax1.scatter([ld["mlog_e"]], [ld["mlog_g"]], c="#c0392b", s=85, marker="D", edgecolors="black", linewidth=0.7, zorder=5, label="SuSiE lead rs28435578")

ax1.annotate(
    "rs28435578\n(SuSiE L1 lead)",
    xy=(ld["mlog_e"], ld["mlog_g"]),
    xytext=(ld["mlog_e"] - 8.6, ld["mlog_g"] - 8.5),
    fontsize=7.6, fontweight="bold", color="#c0392b",
    arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.0),
)
ax1.text(
    0.03, 0.97,
    "Untruncated coloc.abf (3,365 SNPs)\n"
    "PP.H4 = 0.935 (p12 = 1e-5)\n"
    "PP.H4 = 0.592 (p12 = 1e-6)\n"
    "Single-IV Wald OR = 0.776\n"
    "2nd-order CI [0.728–0.826], p=2.9e-15\n"
    "Steiger p = 1.2e-19 (F = 101.7)",
    transform=ax1.transAxes, va="top", ha="left", fontsize=7.3,
    bbox=dict(boxstyle="round,pad=0.38", facecolor="#f4f7fa", edgecolor="#b0c4de", lw=0.8),
)
ax1.set_xlim(-0.8, 24.0)
ax1.set_ylim(-1.2, 40.8)
ax1.set_xlabel("GTEx v8 Thyroid NR3C2 eQTL (-log10 P)")
ax1.set_ylabel("FinnGen R12 Strict AIHT GWAS (-log10 P)")
ax1.set_title("A. Untruncated 4q31.23 Colocalization (NR3C2)", pad=10)
ax1.legend(loc="lower right", fontsize=6.9, frameon=True, facecolor="white", framealpha=0.94)
ax1.grid(True, linestyle=":", alpha=0.4)

# --- Panel B: Split Stacked Subpanels (B1: scRNA Lineage; B2: GTEx Bulk TPM) ---
gs_b = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[1], height_ratios=[0.98, 1.05], hspace=0.66)

ax2a = fig.add_subplot(gs_b[0])
ct_order = ["Thyrocyte", "Endo_Stroma", "T_NK_cell", "B_Plasma", "Myeloid"]
ct_labels = ["Thyrocyte", "Endo/Stroma", "T/NK Cell", "B/Plasma", "Myeloid"]
vals_nr = [float(df_pct.loc["NR3C2", c]) for c in ct_order]
cols_b1 = ["#c0392b" if c == "Thyrocyte" else "#7f8c8d" for c in ct_order]
y_b1 = np.arange(len(ct_order))
ax2a.barh(y_b1, vals_nr, color=cols_b1, height=0.62, alpha=0.9)
for i, v in enumerate(vals_nr):
    ax2a.text(v + 0.35, i, f"{v:.1f}%", va="center", ha="left", fontsize=7.6, fontweight="bold" if i == 0 else "normal")
ax2a.set_yticks(y_b1)
ax2a.set_yticklabels(ct_labels, fontweight="bold")
ax2a.invert_yaxis()
ax2a.set_xlim(0, 16.5)
ax2a.set_xlabel("% Cells Expressing NR3C2 (GSE184362)")
ax2a.set_title("B1. Descriptive Thyroid Lineage Mapping", pad=8)
ax2a.grid(axis="x", linestyle=":", alpha=0.4)

ax2b = fig.add_subplot(gs_b[1])
tpm_genes = ["HSD11B2", "NR3C2", "HSD11B1", "S1PR4"]
sub_tpm = df_tpm.set_index("gene").reindex(tpm_genes)
y_b2 = np.arange(len(tpm_genes))
h = 0.36
ax2b.barh(y_b2 - h/2, sub_tpm["Thyroid_TPM"], height=h, color="#1f5a8c", label="GTEx Thyroid")
ax2b.barh(y_b2 + h/2, sub_tpm["Whole_Blood_TPM"].clip(upper=28), height=h, color="#d35400", alpha=0.88, label="Whole Blood (cap 28)")
for i, g in enumerate(tpm_genes):
    tv = float(sub_tpm.loc[g, "Thyroid_TPM"])
    bv = float(sub_tpm.loc[g, "Whole_Blood_TPM"])
    ax2b.text(tv + 0.6, i - h/2, f"{tv:.1f}", va="center", ha="left", fontsize=7.3, color="#1f5a8c", fontweight="bold")
    lbl_b = f"{bv:.0f} (off-scale)" if bv > 28 else f"{bv:.2f}"
    ax2b.text(min(bv, 28) + 0.6, i + h/2, lbl_b, va="center", ha="left", fontsize=7.1, color="#a04000")
ax2b.set_yticks(y_b2)
ax2b.set_yticklabels(tpm_genes, fontweight="bold")
ax2b.invert_yaxis()
ax2b.set_xlim(0, 44)
ax2b.set_xlabel("Median Bulk Expression (GTEx v8 TPM)")
ax2b.set_title("B2. Bulk Thyroid TPM (HSD11B2 Expressed)", pad=20)
ax2b.legend(loc="lower center", bbox_to_anchor=(0.48, 1.00), ncol=2, fontsize=6.9, frameon=False)
ax2b.grid(axis="x", linestyle=":", alpha=0.4)

# --- Panel C: Mutually Exclusive, Indication-Stratified FAERS Forest Plot ---
ax3 = fig.add_subplot(outer[3])
faers_items = [
    ("HF_ONLY",  "SPIRONOLACTONE_ONLY", "ALL",      "Hypothyroidism", "HF: Spiro Only (All)",      "#c0392b", "o"),
    ("HF_ONLY",  "SPIRONOLACTONE_ONLY", "HCP_ONLY", "Hypothyroidism", "HF: Spiro Only (HCP)",      "#c0392b", "s"),
    ("HF_ONLY",  "EPLERENONE_ONLY",     "ALL",      "Hypothyroidism", "HF: Eplerenone Only (All)", "#8e1c1c", "o"),
    ("HF_ONLY",  "EPLER_PLUS_LOOP",     "ALL",      "Hypothyroidism", "HF: Epler + Loop (All)",    "#8e1c1c", "D"),
    ("HTN_ONLY", "SPIRONOLACTONE_ONLY", "ALL",      "Hypothyroidism", "HTN: Spiro Only (All)",     "#1f5a8c", "o"),
    ("HTN_ONLY", "EPLERENONE_ONLY",     "ALL",      "Hypothyroidism", "HTN: Eplerenone Only",      "#1f5a8c", "s"),
    ("HF_ONLY",  "SPIRONOLACTONE_ONLY", "HCP_ONLY", "BackPain_NC",    "NC: HF Spiro Back Pain",    "#6c7a89", "^"),
    ("HF_ONLY",  "EPLER_PLUS_LOOP",     "HCP_ONLY", "BackPain_NC",    "NC: HF Epler+Loop Back",    "#6c7a89", "^"),
    ("HTN_ONLY", "SPIRONOLACTONE_ONLY", "ALL",      "BackPain_NC",    "NC: HTN Spiro Back Pain",   "#6c7a89", "^"),
]

ax3.axhspan(-0.5, 3.5, color="#fdecea", alpha=0.45, zorder=0)
ax3.axhspan(3.5, 5.5, color="#eaf2f8", alpha=0.50, zorder=0)
ax3.axhspan(5.5, 8.5, color="#f2f4f4", alpha=0.60, zorder=0)
ax3.axvline(1.0, color="black", ls="--", lw=1.0, zorder=1)

y_c = np.arange(len(faers_items))
for i, (coh, arm, strat, outc, lbl, col, mk) in enumerate(faers_items):
    row = df_faers[
        (df_faers["cohort"] == coh) & (df_faers["arm"] == arm) &
        (df_faers["stratum"] == strat) & (df_faers["outcome"] == outc)
    ].iloc[0]
    ror = float(row["ROR"])
    lo, hi = parse_ci(row["CI_95"])
    pv = float(row["p_val"])
    ax3.errorbar(
        ror, i, xerr=[[max(ror - lo, 0)], [max(hi - ror, 0)]],
        fmt=mk, color=col, ecolor=col, elinewidth=1.5, capsize=3.0, markersize=5.8, zorder=4
    )
    if hi < 1.0:
        ax3.text(
            lo * 0.86, i, f"{fmt2(ror)} (p={pv:.1e})", va="center", ha="right", fontsize=7.3,
            fontweight="bold" if (i < 6 and pv < 0.05) else "normal", color=col,
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.88),
            zorder=5,
        )
    else:
        ax3.text(
            hi * 1.12, i, f"{fmt2(ror)} (p={pv:.1e})", va="center", ha="left", fontsize=7.3,
            fontweight="bold" if (i < 6 and pv < 0.05) else "normal", color=col,
        )

ax3.set_xscale("log")
ax3.set_xlim(0.06, 52.0)
ax3.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
ax3.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax3.set_yticks(y_c)
ax3.set_yticklabels([x[4] for x in faers_items], fontsize=7.8, fontweight="bold")
ax3.invert_yaxis()
ax3.set_xlabel("Reporting Odds Ratio (95% CI, log) — HF vs Loop; HTN vs Thiazide")
ax3.set_title("C. Exploratory FAERS Audit: HF vs. Null HTN & Neg. Controls", pad=10)
ax3.grid(axis="x", linestyle=":", alpha=0.4)

fig.suptitle(
    "Axis 1: Protective Thyroid NR3C2 cis-eQTL Colocalization and Exploratory Indication-Stratified MRA Pharmacovigilance",
    fontsize=11.4, fontweight="bold", y=1.01
)
plt.savefig("results/v2_figures/Fig1_V2_NR3C2_Genetics_PV.png", dpi=300, bbox_inches="tight")
plt.savefig("results/v2_figures/Fig1_V2_NR3C2_Genetics_PV.pdf", bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 2: S1PR4 p.Arg243Cys FINE-MAPPING (PIP ~ 1.0) & ADJUSTED scRNA-SEQ
# ==============================================================================
df_adj = pd.read_csv("results/v2_audit/gse184362_umi_donor_adjusted_coexpr.csv")

fig = plt.figure(figsize=(17.6, 6.2), dpi=300)
outer2 = gridspec.GridSpec(1, 3, width_ratios=[1.32, 0.98, 0.98], wspace=0.46)

gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer2[0], height_ratios=[0.80, 1.38], hspace=0.58)

ax2_a1 = fig.add_subplot(gs_a[0])
gwas_bin = [
    ("Autoimmune Hypothyroidism\n(GCST90837324, 81.7k cases)", -0.0933, 0.0140, "3.0e-11", "PIP=0.999"),
    ("Strict AIHT\n(FinnGen R12, 54.8k cases)",                 -0.0888, 0.0155, "9.4e-09", "Lead 19p13.3"),
    ("All Hypothyroidism\n(GCST90627749, 221.6k cases)",       -0.0968, 0.0139, "3.8e-12", "PIP=0.999"),
]
ax2_a1.axvline(1.0, color="black", ls="--", lw=0.9)
for i, (lbl, b, se, pv, pip_s) in enumerate(gwas_bin):
    or_v, lo, hi = np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se)
    ax2_a1.errorbar(or_v, i, xerr=[[or_v - lo], [hi - or_v]], fmt="o", color="#1b7837", ecolor="#1b7837", elinewidth=1.6, capsize=3.2, markersize=6.0)
    ax2_a1.text(lo - 0.005, i, f"{pip_s}, p={pv}", va="center", ha="right", fontsize=7.0, fontweight="bold", color="#1b7837")
ax2_a1.set_yticks(np.arange(len(gwas_bin)))
ax2_a1.set_yticklabels([x[0] for x in gwas_bin], fontsize=7.6)
ax2_a1.set_ylim(2.55, -0.55)
ax2_a1.set_xlim(0.755, 1.025)
ax2_a1.set_xlabel("Odds Ratio per T Allele (95% CI)")
ax2_a1.set_title("A1. S1PR4 p.Arg243Cys Disease Protection", pad=8)
ax2_a1.grid(axis="x", linestyle=":", alpha=0.4)

ax2_a2 = fig.add_subplot(gs_a[1])
def se_from_bp(b, p):
    z = stats.norm.isf(p / 2.0)
    return abs(b) / z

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
    ax2_a2.errorbar(b, i, xerr=1.96 * se, fmt="s", color=col, ecolor=col, elinewidth=1.5, capsize=3.0, markersize=5.2)
    if b < 0:
        ax2_a2.text(b - 1.96 * se - 0.006, i, f"{pip_s}, p={pv}", va="center", ha="right", fontsize=6.9, color=col, fontweight="bold")
    else:
        ax2_a2.text(b + 1.96 * se + 0.006, i, f"{pip_s}, p={pv}", va="center", ha="left", fontsize=6.9, color=col, fontweight="bold")
ax2_a2.set_yticks(np.arange(len(phewas_cont)))
ax2_a2.set_yticklabels([x[0] for x in phewas_cont], fontsize=7.6)
ax2_a2.set_ylim(6.55, -0.55)
ax2_a2.set_xlim(-0.295, 0.245)
ax2_a2.set_xlabel("Standardized Beta per T Allele (±95% CI)")
ax2_a2.set_title("A2. Fine-Mapped Leukocyte & Globulin PheWAS", pad=8)
ax2_a2.grid(axis="x", linestyle=":", alpha=0.4)

ax2_b = fig.add_subplot(outer2[1])
sub_t = df_adj[(df_adj["cell_type"] == "T_NK_cell") & (df_adj["target"] == "S1PR4")].sort_values("adj_beta", ascending=False).reset_index(drop=True)
yt = np.arange(len(sub_t))
ax2_b.axvline(0.0, color="black", ls="--", lw=0.9)
for i, row in sub_t.iterrows():
    b, se, fdr = float(row["adj_beta"]), float(row["adj_se"]), float(row["adj_fdr"])
    col = "#1b7837" if (b > 0 and fdr < 0.05) else ("#762a83" if (b < 0 and fdr < 0.05) else "#95a5a6")
    ax2_b.errorbar(b, i, xerr=1.96 * se, fmt="o", color=col, ecolor=col, elinewidth=1.5, capsize=3.0, markersize=5.6)
    sig = "***" if fdr < 1e-4 else ("**" if fdr < 1e-2 else ("*" if fdr < 0.05 else "ns"))
    x_pos = (b + 1.96 * se + 0.006) if b >= 0 else (b - 1.96 * se - 0.006)
    ha = "left" if b >= 0 else "right"
    ax2_b.text(x_pos, i, sig, va="center", ha=ha, fontsize=7.6, fontweight="bold" if sig != "ns" else "normal", color=col)
ax2_b.set_yticks(yt)
ax2_b.set_yticklabels(sub_t["marker"], fontweight="bold")
ax2_b.invert_yaxis()
ax2_b.set_xlim(-0.11, 0.21)
ax2_b.set_xlabel("UMI & Donor-Adjusted Beta (log1p, ±95% CI)")
ax2_b.set_title("B. S1PR4+ vs S1PR4- T/NK Cells\n(6 Donors; n=28,493 Cells)", pad=8)
ax2_b.grid(axis="x", linestyle=":", alpha=0.4)

ax2_c = fig.add_subplot(outer2[2])
sub_m = df_adj[(df_adj["cell_type"] == "Myeloid") & (df_adj["target"] == "S1PR4")].sort_values("adj_beta", ascending=False).reset_index(drop=True)
ym = np.arange(len(sub_m))
ax2_c.axvline(0.0, color="black", ls="--", lw=0.9)
for i, row in sub_m.iterrows():
    b, se, fdr = float(row["adj_beta"]), float(row["adj_se"]), float(row["adj_fdr"])
    col = "#d95f02" if (b > 0 and fdr < 0.05) else ("#2b83ba" if (b < 0 and fdr < 0.05) else "#95a5a6")
    ax2_c.errorbar(b, i, xerr=1.96 * se, fmt="o", color=col, ecolor=col, elinewidth=1.5, capsize=3.0, markersize=5.6)
    sig = "***" if fdr < 1e-3 else ("**" if fdr < 1e-2 else ("*" if fdr < 0.05 else "ns"))
    x_pos = (b + 1.96 * se + 0.03) if b >= 0 else (b - 1.96 * se - 0.03)
    ha = "left" if b >= 0 else "right"
    ax2_c.text(x_pos, i, sig, va="center", ha=ha, fontsize=7.6, fontweight="bold" if sig != "ns" else "normal", color=col)
ax2_c.set_yticks(ym)
ax2_c.set_yticklabels(sub_m["marker"], fontweight="bold")
ax2_c.invert_yaxis()
ax2_c.set_xlim(-0.68, 1.08)
ax2_c.set_xlabel("UMI & Donor-Adjusted Beta (log1p, ±95% CI)")
ax2_c.set_title("C. S1PR4+ vs S1PR4- Myeloid Cells\n(5 Donors; n=1,430 Cells)", pad=8)
ax2_c.grid(axis="x", linestyle=":", alpha=0.4)

fig.suptitle(
    "Axis 2: Fine-Mapped S1PR4 p.Arg243Cys (rs61731111, PIP ≈ 1.0) Protection and Adjusted Thyroid Immune Co-Expression",
    fontsize=11.4, fontweight="bold", y=1.01
)
plt.savefig("results/v2_figures/Fig2_V2_S1PR4_FineMapping_scRNA.png", dpi=300, bbox_inches="tight")
plt.savefig("results/v2_figures/Fig2_V2_S1PR4_FineMapping_scRNA.pdf", bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 3: MUTUALLY EXCLUSIVE APREMILAST NEGATIVE-CONTROL FALSIFICATION
# ==============================================================================
df_ap = pd.read_csv("results/v2_audit/faers_v2_apremilast_mutually_exclusive.csv")
label_map = {
    "Hypothyroidism":  "Hypothyroidism (Target)",
    "Hyperthyroidism": "Hyperthyroidism (Dir. Ctrl)",
    "Hypertension_NC": "Hypertension (Neg. Ctrl)",
    "Diabetes_NC":     "Diabetes Mellitus (Neg. Ctrl)",
    "Osteoarth_NC":    "Osteoarthritis (Neg. Ctrl)",
}
fig, ax = plt.subplots(figsize=(8.2, 4.3), dpi=300)
ax.axvline(1.0, color="black", ls="--", lw=1.0, zorder=1)
for i, row in df_ap.iterrows():
    r = float(row["ROR"])
    lo, hi = parse_ci(row["CI_95"])
    col = "#c0392b" if i == 0 else "#4a5568"
    ax.errorbar(r, i, xerr=[[r - lo], [hi - r]], fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=4, markersize=6.8, zorder=3)
    ax.text(
        hi * 1.10, i,
        f"ROR = {fmt2(r)} [{fmt2(lo)}–{fmt2(hi)}] (p={float(row['p_val']):.1e})",
        va="center", ha="left", fontsize=8.0, color=col, fontweight="bold" if i == 0 else "normal",
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.92),
        zorder=5
    )
ax.set_xscale("log")
ax.set_xlim(0.045, 5.2)
ax.set_xticks([0.05, 0.1, 0.25, 0.5, 1.0, 2.0])
ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax.set_yticks(np.arange(len(df_ap)))
ax.set_yticklabels([label_map[k] for k in df_ap["outcome"]], fontweight="bold")
ax.invert_yaxis()
ax.set_xlabel("Mutually Exclusive Psoriasis FAERS ROR (95% CI, log scale)\nApremilast (n=63,822) vs. Pooled MTX/Adalimumab/Ustekinumab (n=94,515)")
ax.set_title("Methodological Rigor Check: Negative-Control Falsification of Apremilast\n(Uniform Non-Specific Reporting Dilution Across Unrelated Comorbidities)")
ax.grid(axis="x", linestyle=":", alpha=0.4)
plt.savefig("results/v2_figures/Fig3_V2_Apremilast_Falsification.png", dpi=300, bbox_inches="tight")
plt.savefig("results/v2_figures/Fig3_V2_Apremilast_Falsification.pdf", bbox_inches="tight")
plt.close()

print("POLISHED_FIGURES_OK")
