import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

os.makedirs("results/figures", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 9.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

def parse_ci(ci_str):
    m = re.findall(r"[0-9.]+", str(ci_str))
    return float(m[0]), float(m[1])

# Load saved tables
df_eqtl = pd.read_csv("results/tables/harmonized_eqtl_finngen_ht.csv")
df_nc   = pd.read_csv("results/tables/nr3c2_nc_summary.csv")
df_de   = pd.read_csv("results/tables/within_celltype_DE.csv")
df_nr   = pd.read_csv("results/tables/mech_nr3c2_thyrocytes.csv")
df_s1t  = pd.read_csv("results/tables/mech_s1pr4_tcells.csv")
df_s1m  = pd.read_csv("results/tables/mech_s1pr4_myeloid.csv")

# ==============================================================================
# FIGURE 1: NR3C2 / MINERALOCORTICOID RECEPTOR ANTAGONIST SAFETY DISCOVERY
# ==============================================================================
fig = plt.figure(figsize=(15.5, 5.4), dpi=300)
gs = gridspec.GridSpec(1, 3, width_ratios=[1.05, 1.0, 1.35], wspace=0.42)

# Panel A: Colocalization scatter (GTEx Thyroid NR3C2 eQTL vs FinnGen R12 AIHT)
ax1 = fig.add_subplot(gs[0])
sub_nr = df_eqtl[(df_eqtl["gene"] == "NR3C2") & (df_eqtl["tissue"] == "Thyroid")].copy()
sub_nr["mlog_eqtl"] = -np.log10(np.clip(sub_nr["eqtl_p"], 1e-300, 1.0))
sub_nr["mlog_gwas"] = -np.log10(np.clip(sub_nr["gwas_p"], 1e-300, 1.0))
ax1.scatter(sub_nr["mlog_eqtl"], sub_nr["mlog_gwas"], c="#1f5a8c", alpha=0.72, s=26, edgecolors="white", linewidth=0.3)
lead = sub_nr.loc[sub_nr["eqtl_p"].idxmin()]
ax1.scatter([lead["mlog_eqtl"]], [lead["mlog_gwas"]], c="#c0392b", s=85, marker="D", zorder=5, edgecolors="black", linewidth=0.7)
ax1.annotate(
    f"Lead cis-eQTL\n{lead['rsid']}",
    xy=(lead["mlog_eqtl"], lead["mlog_gwas"]),
    xytext=(lead["mlog_eqtl"] - 26, lead["mlog_gwas"] - 8),
    fontsize=8, fontweight="bold", color="#c0392b",
    arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.0)
)
ax1.text(
    0.04, 0.96,
    "Thyroid cis-eQTL -> AIHT\nOR = 0.809 [0.78-0.84]\np = 5.59e-37\nPP.H4 = 0.933\n(Higher NR3C2 Protects)",
    transform=ax1.transAxes, va="top", ha="left", fontsize=8,
    bbox=dict(boxstyle="round,pad=0.4", facecolor="#f4f7fa", edgecolor="#b0c4de", lw=0.8)
)
ax1.set_xlabel("GTEx Thyroid NR3C2 eQTL (-log10 P)")
ax1.set_ylabel("FinnGen R12 Strict AIHT GWAS (-log10 P)")
ax1.set_title("A. Shared Causal Locus at 4q31.23 (NR3C2)")
ax1.grid(True, linestyle=":", alpha=0.4)

# Panel B: Single-cell NR3C2 induction + HLA-II/FAS stress signature in HT Thyrocytes
ax2 = fig.add_subplot(gs[1])
# Plot NR3C2+ vs NR3C2- enrichment of key markers inside HT thyrocytes
keep_m = ["HLA-DRA", "HLA-DPA1", "FAS", "CD74", "BAX", "ATP1A1", "TG", "TPO", "HSD11B2"]
sub_m = df_nr[df_nr["marker"].isin(keep_m)].set_index("marker").reindex(keep_m).reset_index()
sub_m["log2fc"] = np.log2(sub_m["fold_change"])
colors_b = ["#c0392b" if float(p) < 0.05 and fc > 1 else "#7f8c8d" for p, fc in zip(sub_m["p_val"], sub_m["fold_change"])]
y_pos = np.arange(len(sub_m))
ax2.barh(y_pos, sub_m["log2fc"], color=colors_b, height=0.62, edgecolor="none", alpha=0.9)
ax2.axvline(0, color="black", lw=0.9, ls="--")
ax2.set_yticks(y_pos)
ax2.set_yticklabels(sub_m["marker"], fontweight="bold")
ax2.invert_yaxis()
for i, row in sub_m.iterrows():
    pv = float(row["p_val"]) if pd.notna(row["p_val"]) else 1.0
    sig = "***" if pv < 1e-3 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else ""))
    x_txt = row["log2fc"] + (0.015 if row["log2fc"] >= 0 else -0.015)
    ha = "left" if row["log2fc"] >= 0 else "right"
    pct_lbl = f"{row['pct_NR3C2+']:.0f}% {sig}".strip()
    ax2.text(x_txt, i, pct_lbl, va="center", ha=ha, fontsize=7.8, color="#222222")
ax2.set_xlim(-0.35, 0.56)
ax2.set_xlabel("log2 Fold Change (NR3C2+ vs NR3C2- HT Thyrocytes)")
ax2.set_title("B. NR3C2 (4.61x Up, p=1e-35) Marks Stressed HLA-II+ Thyrocytes")
ax2.text(
    0.98, 0.04,
    "HSD11B2 absent (3.3%)\n-> Cortisol-sensing MR",
    transform=ax2.transAxes, va="bottom", ha="right", fontsize=7.8, style="italic",
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff8e7", edgecolor="#d4a017", lw=0.8)
)
ax2.grid(axis="x", linestyle=":", alpha=0.4)

# Panel C: Clean CV FAERS Active-Comparator & Negative-Control Forest Plot
ax3 = fig.add_subplot(gs[2])
order_outcomes = [
    ("Hypothyroidism_HCP_ONLY", "Hypothyroidism (HCP-Only)"),
    ("Hypothyroidism",          "Hypothyroidism (All CV)"),
    ("Hyperthyroidism_NC",      "Hyperthyroidism (Dir. Ctrl)"),
    ("Osteoarthritis_NC",       "Osteoarthritis (Neg. Ctrl)"),
    ("Cataract_NC",             "Cataract (Neg. Ctrl)"),
    ("BackPain_NC",             "Back Pain (Neg. Ctrl)"),
]
y_idx = np.arange(len(order_outcomes))
offset = {"SPIRONOLACTONE": -0.17, "EPLERENONE": 0.17}
styles = {
    "SPIRONOLACTONE": {"color": "#d35400", "marker": "o", "label": "Spironolactone vs HCTZ+Furo"},
    "EPLERENONE":     {"color": "#8e1c1c", "marker": "s", "label": "Eplerenone (Selective MRA) vs HCTZ+Furo"},
}

ax3.axhspan(-0.5, 1.5, color="#fdecea", alpha=0.55, zorder=0)
ax3.axvline(1.0, color="black", ls="--", lw=1.0, zorder=1)

for drug in ["SPIRONOLACTONE", "EPLERENONE"]:
    st = styles[drug]
    for i, (okey, _) in enumerate(order_outcomes):
        row = df_nc[(df_nc["drug"] == drug) & (df_nc["outcome"] == okey)].iloc[0]
        ror = float(row["ROR"])
        lo, hi = parse_ci(row["CI_95"])
        y = i + offset[drug]
        ax3.errorbar(
            ror, y, xerr=[[ror - lo], [hi - ror]],
            fmt=st["marker"], color=st["color"], ecolor=st["color"],
            elinewidth=1.6, capsize=3.5, markersize=6.2,
            label=st["label"] if i == 0 else None, zorder=4
        )
        if i <= 1:
            ax3.text(hi * 1.07, y, f"{ror:.2f} (p={float(row['p_val']):.1e})", va="center", ha="left", fontsize=7.4, fontweight="bold", color=st["color"])

ax3.set_xscale("log")
ax3.set_xlim(0.03, 18.0)
ax3.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
ax3.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax3.set_yticks(y_idx)
ax3.set_yticklabels([lbl for _, lbl in order_outcomes], fontweight="bold")
ax3.invert_yaxis()
ax3.set_xlabel("Reporting Odds Ratio (95% CI, log scale) — Clean HTN/HF Cohort")
ax3.set_title("C. Real-World FDA FAERS Class-Wide Hypothyroidism Signal")
ax3.legend(loc="lower left", fontsize=7.6, frameon=True, facecolor="white", framealpha=0.9)
ax3.grid(axis="x", linestyle=":", alpha=0.4)

fig.suptitle(
    "Discovery Axis 1: Mineralocorticoid Receptor (NR3C2) Blockade Induces Hypothyroidism via Loss of Thyrocyte Protection",
    fontsize=12, fontweight="bold", y=1.02
)
plt.savefig("results/figures/Fig1_NR3C2_Safety_Discovery.png", dpi=300, bbox_inches="tight")
plt.savefig("results/figures/Fig1_NR3C2_Safety_Discovery.pdf", bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 2: S1PR4 R243C -> ETRASIMOD PRECISION REPURPOSING DISCOVERY
# ==============================================================================
fig = plt.figure(figsize=(15.5, 5.4), dpi=300)
gs = gridspec.GridSpec(1, 3, width_ratios=[1.15, 1.05, 1.05], wspace=0.42)

# Panel A: Human Genetics & PheWAS of S1PR4 p.Arg243Cys (rs61731111, T allele)
ax1 = fig.add_subplot(gs[0])
phewas_data = [
    ("Autoimmune Hypothyroidism\n(GCST90837324, 81.7k cases)", -0.0933, 0.0140, "3.0e-11", "#1b7837"),
    ("Strict AIHT\n(FinnGen R12, 54.8k cases)",                 -0.0888, 0.0155, "9.4e-09", "#1b7837"),
    ("All Hypothyroidism\n(GCST90627749, 221.6k cases)",       -0.0968, 0.0139, "3.8e-12", "#1b7837"),
    ("Serum Non-Albumin Protein\n(Globulins / Ig, UKB)",       -0.0856, 0.0105, "3.7e-16", "#2b83ba"),
    ("Blood Monocyte %\n(UKB Field 30190)",                    -0.0136, 0.0016, "4.8e-18", "#2b83ba"),
    ("Blood Monocyte Count\n(UKB Field 30130)",                -0.0114, 0.0015, "5.5e-14", "#2b83ba"),
]
yp = np.arange(len(phewas_data))
ax1.axvline(0, color="black", ls="--", lw=1.0)
for i, (lbl, b, se, pv, col) in enumerate(phewas_data):
    ax1.errorbar(b, i, xerr=1.96 * se, fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=3.5, markersize=6.5)
    ax1.text(b - 1.96 * se - 0.004, i, f"p={pv}", va="center", ha="right", fontsize=7.6, fontweight="bold", color=col)
ax1.set_yticks(yp)
ax1.set_yticklabels([x[0] for x in phewas_data], fontsize=8.0)
ax1.invert_yaxis()
ax1.set_xlim(-0.175, 0.025)
ax1.set_xlabel("Effect Size (Beta ± 95% CI) per Damaging R243C Allele (T)")
ax1.set_title("A. Damaging S1PR4 R243C (SIFT=0, PolyPhen=0.97)")
ax1.text(
    0.03, 0.04,
    "Protective LoF Mimic ->\nEtrasimod (S1PR1/4/5 Modulator)",
    transform=ax1.transAxes, va="bottom", ha="left", fontsize=7.8, fontweight="bold", color="#1b7837",
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#edf8e9", edgecolor="#74c476", lw=0.8)
)
ax1.grid(axis="x", linestyle=":", alpha=0.4)

# Panel B: S1PR4+ vs S1PR4- HT T/NK Cell Program (Trafficking + Cytotoxic vs Exhausted)
ax2 = fig.add_subplot(gs[1])
keep_t = ["S1PR1", "KLF2", "TCF7", "GZMB", "PRF1", "IL7R", "SELL", "CCR7", "PDCD1", "CTLA4", "CXCL13"]
sub_t = df_s1t[df_s1t["marker"].isin(keep_t)].set_index("marker").reindex(keep_t).reset_index()
sub_t["log2fc"] = np.log2(sub_t["fold_change"])
cols_t = ["#1b7837" if v > 0 else "#762a83" for v in sub_t["log2fc"]]
yt = np.arange(len(sub_t))
ax2.barh(yt, sub_t["log2fc"], color=cols_t, height=0.62, alpha=0.88)
ax2.axvline(0, color="black", lw=0.9, ls="--")
ax2.set_yticks(yt)
ax2.set_yticklabels(sub_t["marker"], fontweight="bold")
ax2.invert_yaxis()
for i, row in sub_t.iterrows():
    pv = float(row["p_val"])
    sig = "***" if pv < 1e-4 else ("**" if pv < 1e-2 else "*")
    x_txt = row["log2fc"] + (0.025 if row["log2fc"] >= 0 else -0.025)
    ha = "left" if row["log2fc"] >= 0 else "right"
    ax2.text(x_txt, i, f"{row['fold_change']:.2f}x {sig}", va="center", ha=ha, fontsize=7.6)
ax2.set_xlim(-0.98, 0.98)
ax2.set_xlabel("log2 Fold Change (S1PR4+ vs S1PR4- HT T/NK Cells)")
ax2.set_title("B. S1PR4+ T Cells = S1PR1+/KLF2+ Trafficking Killers")
ax2.text(0.97, 0.96, "Up: 2.82x in HT T cells\n(p = 4.5e-08)", transform=ax2.transAxes, ha="right", va="top",
         fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", facecolor="#f4f7fa", edgecolor="#b0c4de", lw=0.7))
ax2.grid(axis="x", linestyle=":", alpha=0.4)

# Panel C: S1PR4+ vs S1PR4- HT Myeloid Program (FCN1+ IL1B+ Infiltrating Monocytes vs APOE+ Resident)
ax3 = fig.add_subplot(gs[2])
keep_my = ["FCN1", "IL1B", "CXCL10", "CD86", "CD68", "C1QA", "LAMP3", "CXCL9", "APOE"]
sub_my = df_s1m[df_s1m["marker"].isin(keep_my)].set_index("marker").reindex(keep_my).reset_index()
sub_my["log2fc"] = np.log2(sub_my["fold_change"])
cols_m = ["#d95f02" if (v > 0 and float(p) < 0.05) else ("#2b83ba" if (v < 0 and float(p) < 0.05) else "#999999")
          for v, p in zip(sub_my["log2fc"], sub_my["p_val"])]
ym = np.arange(len(sub_my))
ax3.barh(ym, sub_my["log2fc"], color=cols_m, height=0.62, alpha=0.9)
ax3.axvline(0, color="black", lw=0.9, ls="--")
ax3.set_yticks(ym)
ax3.set_yticklabels(sub_my["marker"], fontweight="bold")
ax3.invert_yaxis()
for i, row in sub_my.iterrows():
    pv = float(row["p_val"])
    sig = "***" if pv < 1e-4 else ("**" if pv < 1e-2 else ("*" if pv < 0.05 else ""))
    x_txt = row["log2fc"] + (0.04 if row["log2fc"] >= 0 else -0.04)
    ha = "left" if row["log2fc"] >= 0 else "right"
    ax3.text(x_txt, i, f"{row['fold_change']:.2f}x {sig}".strip(), va="center", ha=ha, fontsize=7.6)
ax3.set_xlim(-1.65, 1.75)
ax3.set_xlabel("log2 Fold Change (S1PR4+ vs S1PR4- HT Myeloids)")
ax3.set_title("C. S1PR4+ Myeloids = FCN1+/IL1B+ Monocyte Wave")
ax3.text(0.97, 0.04, "Up: 3.11x in HT Myeloids\n(p = 2.0e-13)", transform=ax3.transAxes, ha="right", va="bottom",
         fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5eb", edgecolor="#fd8d3c", lw=0.7))
ax3.grid(axis="x", linestyle=":", alpha=0.4)

fig.suptitle(
    "Discovery Axis 2: S1PR4 Loss-of-Function (R243C) & Dual S1PR1/S1PR4 Immune Trafficking Rationale for Etrasimod",
    fontsize=12, fontweight="bold", y=1.02
)
plt.savefig("results/figures/Fig2_S1PR4_Etrasimod_Repurposing.png", dpi=300, bbox_inches="tight")
plt.savefig("results/figures/Fig2_S1PR4_Etrasimod_Repurposing.pdf", bbox_inches="tight")
plt.close()

# ==============================================================================
# FIGURE 3: NEGATIVE-CONTROL FALSIFICATION (WHY APREMILAST WAS REJECTED)
# ==============================================================================
df_pso = pd.read_csv("results/tables/stress_test_apremilast_psoriasis.csv")
fig, ax = plt.subplots(figsize=(7.2, 4.3), dpi=300)
ap = df_pso[df_pso["drug"] == "APREMILAST"].iloc[0]
comp = df_pso[df_pso["drug"].isin(["METHOTREXATE", "ADALIMUMAB", "USTEKINUMAB"])]
outcomes_ap = [
    ("Hypothyroidism",  "Hypothyroidism (Target)"),
    ("Hyperthyroidism", "Hyperthyroidism"),
    ("Hypertension_NC", "Hypertension (Neg. Ctrl)"),
    ("Diabetes_NC",     "Diabetes (Neg. Ctrl)"),
    ("Osteoarth_NC",    "Osteoarthritis (Neg. Ctrl)"),
]
rors, los, his = [], [], []
for okey, _ in outcomes_ap:
    a = float(ap[f"{okey}_n"])
    b = float(ap["pso_total"] - a)
    c = float(comp[f"{okey}_n"].sum())
    d = float(comp["pso_total"].sum() - c)
    ror = (a * d) / (b * c)
    se = np.sqrt(1/a + 1/b + 1/c + 1/d)
    rors.append(ror)
    los.append(np.exp(np.log(ror) - 1.96 * se))
    his.append(np.exp(np.log(ror) + 1.96 * se))

y_ap = np.arange(len(outcomes_ap))
ax.axvline(1.0, color="black", ls="--", lw=1.0)
for i, (r, lo, hi) in enumerate(zip(rors, los, his)):
    col = "#c0392b" if i == 0 else "#555555"
    ax.errorbar(r, i, xerr=[[r - lo], [hi - r]], fmt="o", color=col, ecolor=col, elinewidth=1.8, capsize=4, markersize=7)
    ax.text(hi * 1.08, i, f"ROR = {r:.2f} [{lo:.2f}-{hi:.2f}]", va="center", ha="left", fontsize=8.3, color=col)
ax.set_xscale("log")
ax.set_xlim(0.06, 2.2)
ax.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0])
ax.get_xaxis().set_major_formatter(plt.ScalarFormatter())
ax.set_yticks(y_ap)
ax.set_yticklabels([x[1] for x in outcomes_ap], fontweight="bold")
ax.invert_yaxis()
ax.set_xlabel("Apremilast vs Pooled Psoriasis Comparators (ROR, 95% CI)")
ax.set_title("Methodological Rigor Check: Falsification of Apremilast via Negative Controls\n(Non-Specific GI Reporting Dilution Across All Unrelated Outcomes)")
ax.grid(axis="x", linestyle=":", alpha=0.4)
plt.savefig("results/figures/Fig3_Apremilast_Falsification_Control.png", dpi=300, bbox_inches="tight")
plt.savefig("results/figures/Fig3_Apremilast_Falsification_Control.pdf", bbox_inches="tight")
plt.close()

print("SUCCESS! Generated 3 publication-grade figures (PNG + Vector PDF):")
for fn in sorted(os.listdir("results/figures")):
    sz = os.path.getsize(os.path.join("results/figures", fn)) / 1024
    print(f"  -> results/figures/{fn} ({sz:.1f} KB)")
