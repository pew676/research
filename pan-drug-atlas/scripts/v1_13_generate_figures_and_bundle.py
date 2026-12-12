#!/usr/bin/env python3
"""
Phase 5B (v1_13): Generate 4 Publication-Grade Figures (300 DPI PNG + PDF) and export
a single plain-text master audit bundle (results/v1_audit/v1_13_master_audit_bundle.txt)
compiling every verified number across v1_01 through v1_12c for manuscript compilation.
"""

import json
import math
from collections import Counter
from pathlib import Path
import duckdb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path("/workspaces/research/pan-drug-atlas")
AUDIT_DIR = ROOT / "results" / "v1_audit"
FIG_DIR = ROOT / "results" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

PALETTE = {
    "navy": "#0F172A",
    "blue": "#2563EB",
    "sky": "#0284C7",
    "teal": "#0D9488",
    "green": "#16A34A",
    "amber": "#D97706",
    "red": "#DC2626",
    "rose": "#E11D48",
    "slate": "#64748B",
    "light": "#E2E8F0",
}


def load_json(name: str) -> dict:
    return json.loads((AUDIT_DIR / name).read_text())


def build_figure_1(m_uni: dict, m_cis: dict, m_tri: dict) -> dict:
    """Fig 1: Two-panel Genetic Audit Funnel (Panel A: Cis-Gate Purge by Modality; Panel B: L2G & Polarity Triage)."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: Raw vs Strict Cis Colocalizations (log scale or stacked % purged)
    mods = {row["qtl_type"]: row for row in m_cis["cis_gate_by_modality"]}
    order = ["pqtl", "eqtl", "sqtl", "sceqtl"]
    labels = ["Plasma pQTL", "Bulk eQTL", "Splicing sQTL", "Single-Cell eQTL"]
    pct_cis = [100.0 - mods[m]["pct_purged"] for m in order]
    pct_trans = [mods[m]["pct_purged"] for m in order]
    y = np.arange(len(order))

    ax1.barh(y, pct_cis, color=PALETTE["teal"], height=0.58, label="Strict cis (±500 kb) retained")
    ax1.barh(y, pct_trans, left=pct_cis, color=PALETTE["rose"], height=0.58, label="Trans-QTL pleiotropy purged")

    for i, m in enumerate(order):
        r = mods[m]
        txt = f"{r['cis']:,} / {r['raw']:,} cis ({r['pct_purged']:.1f}% purged)"
        ax1.text(101.5, i, txt, va="center", ha="left", fontsize=8.3, color=PALETTE["navy"], fontweight="bold" if m == "pqtl" else "normal")

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 165)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Share of Raw Open Targets 26.12 Colocalizations (%)")
    ax1.set_title("A. Gate 1: Strict ±500 kb Cis-Window Purge")
    ax1.legend(loc="lower right", frameon=True, fontsize=8)

    # Panel B: Tier-2 L2G Attrition & Atlas Polarity Breakdown
    l2g = m_tri["tier2_l2g_attrition"]
    stages = [
        ("Raw Coloc\n(H4 ≥ 0.70)", m_cis["n_raw_coloc_rows"], PALETTE["slate"]),
        ("Strict Cis\n(±500 kb)", m_cis["n_strict_cis_coloc_rows"], PALETTE["sky"]),
        ("Cis Gene–Disease\nPairs", m_cis["n_unique_cis_gene_disease_pairs"], PALETTE["blue"]),
        ("Tier-1 Clean\nL2G Atlas", m_tri["n_tier1_clean_atlas_pairs"], PALETTE["teal"]),
        ("Tier-2 Gold\nSilent Killers", m_tri["n_tier2_gold_pairs"], PALETTE["green"]),
    ]
    sx = np.arange(len(stages))
    vals = [s[1] for s in stages]
    cols = [s[2] for s in stages]

    bars = ax2.bar(sx, vals, color=cols, width=0.58)
    ax2.set_yscale("log")
    ax2.set_ylim(20, max(vals) * 4.5)
    ax2.set_xticks(sx)
    ax2.set_xticklabels([s[0] for s in stages], fontsize=8)
    ax2.set_ylabel("Count (Log10 Scale)")
    ax2.set_title("B. Multi-Gate Atlas Attrition Funnel")
    for b, v in zip(bars, vals):
        ax2.text(b.get_x() + b.get_width() / 2, v * 1.18, f"{v:,}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")

    note = (
        f"Tier-2 L2G bystanders purged: {l2g.get('L2G_LIKELY_BYSTANDER', 0)}\n"
        f"pQTL–eQTL sign conflicts flagged: {m_tri['atlas_polarity_audit'].get('PQTL_EQTL_SIGN_CONFLICT', 0)}"
    )
    ax2.text(0.97, 0.94, note, transform=ax2.transAxes, ha="right", va="top",
             fontsize=8, bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFF7ED", edgecolor=PALETTE["amber"]))

    fig.suptitle(
        f"Pan-Drug Genetic Discovery & Audit Pipeline ({m_uni['n_approved_drugs_with_human_target']:,} Drugs × {m_uni['n_unique_human_drug_targets']:,} Targets × 214 Clinical Diseases)",
        fontsize=12, fontweight="bold", y=1.03,
    )
    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig1_genetic_audit_funnel.{ext}")
    plt.close(fig)
    return {"file": "fig1_genetic_audit_funnel.png", "pqtl_pct_purged": mods["pqtl"]["pct_purged"]}


def build_figure_2(coloc_data: dict) -> dict:
    """Fig 2: Untruncated ±500 kb Official R coloc::coloc.abf 5-Point Prior Sensitivity & Wald cis-MR."""
    loci_map = {r["locus"]: r for r in coloc_data["loci"] if r.get("status") == "OK"}

    confirmed_keys = [
        ("IGF1R_AFib_LV", "IGF1R → AFib (LV, n=4,291 SNPs)", PALETTE["blue"], "o"),
        ("ACE_AD_Cerebellum", "ACE → AD (Cerebellum, n=1,512 SNPs)", PALETTE["teal"], "s"),
        ("ACE_AD_NerveTibial", "ACE → AD (Tibial Nerve, n=1,595 SNPs)", PALETTE["green"], "^"),
        ("TNFSF11_AIHT_LCL", "TNFSF11 → AIHT (LCL, n=2,760 SNPs)", PALETTE["amber"], "D"),
    ]
    mismatch_keys = [
        ("ACE_AD_SkinSuprapubic", "ACE → AD (Skin, underpowered)", "#94A3B8", "--"),
        ("ACE_AD_Cortex", "ACE → AD (Cortex N=205)", "#64748B", ":"),
        ("PCSK9_AAA_Liver", "PCSK9 → AAA (Liver mRNA vs pQTL)", "#CBD5E1", "-."),
        ("GHR_AFib_ColonTransverse", "GHR → AFib (Colon mRNA vs pQTL)", "#CBD5E1", ":"),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), gridspec_kw={"width_ratios": [1.2, 1.0]})

    # Panel A: 5-point prior sensitivity curves
    for key, lbl, col, mk in confirmed_keys:
        if key not in loci_map:
            continue
        grid = loci_map[key]["prior_grid"]
        xs = [g["p12"] for g in grid]
        ys = [g["PP_H4"] for g in grid]
        ax1.plot(xs, ys, marker=mk, linewidth=2.2, markersize=6, color=col, label=lbl)

    for key, lbl, col, ls in mismatch_keys:
        if key not in loci_map:
            continue
        grid = loci_map[key]["prior_grid"]
        xs = [g["p12"] for g in grid]
        ys = [g["PP_H4"] for g in grid]
        ax1.plot(xs, ys, linestyle=ls, linewidth=1.4, color=col, label=lbl)

    ax1.axhline(0.80, color=PALETTE["rose"], linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.text(6e-7, 0.815, "PP.H4 = 0.80 threshold", fontsize=8, color=PALETTE["rose"])
    ax1.set_xscale("log")
    ax1.invert_xaxis()
    ax1.set_ylim(-0.02, 1.05)
    ax1.set_xlabel("Colocalization Prior $p_{12}$ (Default $10^{-5}$ → Conservative $5\\times 10^{-7}$)")
    ax1.set_ylabel("Posterior Probability of Shared Causal Variant (PP.H4)")
    ax1.set_title("A. Untruncated ±500 kb R coloc::coloc.abf Prior Sensitivity")
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True)
    ax1.grid(True, linestyle=":", alpha=0.35)

    # Panel B: Single-IV Wald Ratio cis-MR Forest Plot (2nd-order delta 95% CIs)
    mr_specs = [
        ("IGF1R_AFib_LV", "IGF1R → AFib\n(LV, rs7166287, F=25.7)"),
        ("ACE_AD_Cerebellum", "ACE → AD\n(Cerebellum, rs4308, F=22.0)"),
        ("ACE_AD_Cortex", "ACE → AD\n(Cortex, rs4293, F=12.1)"),
        ("TNFSF11_AIHT_LCL", "TNFSF11 → AIHT\n(LCL, rs9533095, F=23.0)"),
        ("PCSK9_AAA_Liver", "PCSK9 → AAA\n(Liver, rs1165287, F=22.3)"),
    ]
    mr_rows = [(lbl, loci_map[k]["lead_iv"], loci_map[k]["prior_grid"][0]["BF_H4_H3"]) for k, lbl in mr_specs if k in loci_map]
    yp = np.arange(len(mr_rows))

    ax2.axvline(1.0, color=PALETTE["slate"], linestyle="--", linewidth=1.2)
    for i, (lbl, iv, bf) in enumerate(mr_rows):
        or_v, lo, hi = iv["wald_or"], iv["wald_ci2_lo"], iv["wald_ci2_hi"]
        col = PALETTE["teal"] if or_v < 1.0 else PALETTE["rose"]
        ax2.errorbar(or_v, i, xerr=[[or_v - lo], [hi - or_v]], fmt="o", color=col, ecolor=col, elinewidth=2, capsize=4, markersize=6.5)
        ax2.text(hi + 0.02, i, f"OR={or_v:.3f} [{lo:.3f}–{hi:.3f}]\nBF={bf:.1f}", va="center", ha="left", fontsize=7.8)

    ax2.set_yticks(yp)
    ax2.set_yticklabels([r[0] for r in mr_rows], fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xlim(0.65, 1.62)
    ax2.set_xlabel("Wald Ratio Odds Ratio per SD Higher Expression (2nd-Order 95% CI)")
    ax2.set_title("B. Lead cis-eQTL Directional Effect & Regional BF")
    ax2.grid(True, axis="x", linestyle=":", alpha=0.35)

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig2_untruncated_coloc_and_mr.{ext}")
    plt.close(fig)
    return {"file": "fig2_untruncated_coloc_and_mr.png", "n_confirmed_loci": 4}


def build_figure_3(faers8: dict, faers9: dict) -> dict:
    """Fig 3: Pharmacovigilance Failure-Mode Forensics — Gate 5 (Neg Controls) & Gate 6 (Matched Role-1)."""
    r8 = {(x["comparison"], x["mode"], x["outcome"]): x for x in faers8["results"]}
    r9 = {(x["comparison"], x["stratum"], x["outcome"]): x for x in faers9["results"]}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: Gate 5 Negative-Control Distortion (HCP-only)
    g5_items = [
        ("Denosumab vs Bisph (Osteo): Hypothyroidism*", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "Target_Hypothyroidism")], True),
        ("  ↳ Neg Ctrl: Osteoarthritis", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "NC_Osteoarthritis")], False),
        ("  ↳ Neg Ctrl: Cataract", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "NC_Cataract")], False),
        ("PCSK9i vs Statin/Ez (Lipid): Aortic Aneurysm*", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "Target_Aortic_Aneurysm")], True),
        ("  ↳ Neg Ctrl: Osteoarthritis", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "NC_Osteoarthritis")], False),
        ("  ↳ Neg Ctrl: Hypothyroidism", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "NC_Hypothyroidism")], False),
        ("EGFR TKI vs Non-EGFR (NSCLC): Dementia*", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "Target_Strict_Dementia_AD")], True),
        ("  ↳ Neg Ctrl: Cataract (radiation/survival)", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "NC_Cataract")], False),
        ("  ↳ Neg Ctrl: Back Pain", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "NC_BackPain")], False),
    ]
    y1 = np.arange(len(g5_items))
    ax1.axvline(1.0, color=PALETTE["slate"], linestyle="--", linewidth=1.1)
    for i, (lbl, row, is_target) in enumerate(g5_items):
        ror, lo, hi = row["ror"], max(row["ci_lo"], 0.04), row["ci_hi"]
        col = PALETTE["rose"] if is_target else PALETTE["slate"]
        mk = "D" if is_target else "o"
        ax1.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt=mk, color=col, ecolor=col, elinewidth=1.8, capsize=3.5, markersize=5.8)
        ax1.text(hi * 1.12, i, f"{ror:.2f} [{row['ci_lo']:.2f}–{hi:.2f}]", va="center", ha="left", fontsize=7.6,
                 fontweight="bold" if is_target else "normal", color=col)

    ax1.set_xscale("log")
    ax1.set_xlim(0.05, 35)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([x[0] for x in g5_items], fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlabel("Reporting Odds Ratio (HCP-Only, Log Scale)")
    ax1.set_title("A. Gate 5: Negative-Control Distortion Traps")
    ax1.grid(True, axis="x", linestyle=":", alpha=0.35)

    # Panel B: Gate 6 Acromegaly Pegv+SSA -> AFib Collapse Under Matched Role-1
    g6_items = [
        ("Pegv+SSA vs SSA: ALL Raw\n(48/1,000 vs 37/6,675)", r9[("Acro_PegvPlusSSA_vs_SSAOnly", "ALL_raw", "AFib_Flutter")], PALETTE["rose"]),
        ("Pegv+SSA vs SSA: HCP Dedup\n(33/599 vs 19/3,017)", r9[("Acro_PegvPlusSSA_vs_SSAOnly", "HCP_dedup", "AFib_Flutter")], PALETTE["rose"]),
        ("Pegv+SSA vs SSA: Matched Role-1\n(2/655 vs 34/6,439; 47/48 SSA Role-1)", r9[("Acro_PegvPlusSSA_vs_SSAOnly", "Role1_dedup", "AFib_Flutter")], PALETTE["teal"]),
        ("Pegv+SSA vs SSA: Role-1 xMfr\n(2/641 vs 32/6,296)", r9[("Acro_PegvPlusSSA_vs_SSAOnly", "Role1_xMfr", "AFib_Flutter")], PALETTE["teal"]),
        ("Pegv+SSA vs SSA: Role-1 HCP\n(1/375 vs 19/2,979)", r9[("Acro_PegvPlusSSA_vs_SSAOnly", "Role1_HCP_dedup", "AFib_Flutter")], PALETTE["teal"]),
        ("Pegv-Only vs SSA: Role-1 Dedup\n(8/1,724 vs 34/6,439)", r9[("Acro_PegvOnly_vs_SSAOnly", "Role1_dedup", "AFib_Flutter")], PALETTE["blue"]),
    ]
    y2 = np.arange(len(g6_items))
    ax2.axvline(1.0, color=PALETTE["slate"], linestyle="--", linewidth=1.1)
    for i, (lbl, row, col) in enumerate(g6_items):
        ror, lo, hi = row["ror"], max(row["ci_lo"], 0.04), row["ci_hi"]
        ax2.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt="s", color=col, ecolor=col, elinewidth=2.0, capsize=4, markersize=6)
        ax2.text(hi * 1.12, i, f"{ror:.2f}\n(p={row['p']:.2g})", va="center", ha="left", fontsize=7.6, color=col, fontweight="bold")

    ax2.set_xscale("log")
    ax2.set_xlim(0.04, 65)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[0] for x in g6_items], fontsize=7.8)
    ax2.invert_yaxis()
    ax2.set_xlabel("AFib/Flutter Reporting Odds Ratio (Log Scale)")
    ax2.set_title("B. Gate 6: Acromegaly Pegv+SSA Role-1 Collapse")
    ax2.grid(True, axis="x", linestyle=":", alpha=0.35)

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig3_faers_gates5_and_6_forensics.{ext}")
    plt.close(fig)
    return {"file": "fig3_faers_gates5_and_6_forensics.png"}


def build_figure_4(faers9: dict, ramipril_forensics: dict) -> dict:
    """Fig 4: Gate 7 Deep-Dive — Heart Failure Amyloid-Degrading Enzyme Audit & Polish Literature Multiplication."""
    r9 = {(x["comparison"], x["stratum"], x["outcome"]): x for x in faers9["results"]}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # Panel A: Heart Failure Strict Dementia Forest Plot (Sacubitril, Non-CNS ACEi, Apparent CNS-ACEi)
    hf_items = [
        ("Sacubitril vs ARB: ALL Dedup", r9[("HF_Sacubitril_vs_ARB", "ALL_dedup", "Strict_Dementia_AD")], PALETTE["blue"]),
        ("Sacubitril vs ARB: Age ≥65 HCP", r9[("HF_Sacubitril_vs_ARB", "Age65plus_HCP_dedup", "Strict_Dementia_AD")], PALETTE["blue"]),
        ("Sacubitril vs ARB: Role-1 Dedup", r9[("HF_Sacubitril_vs_ARB", "Role1_dedup", "Strict_Dementia_AD")], PALETTE["blue"]),
        ("Non-CNS ACEi vs ARB: ALL Dedup", r9[("HF_ACEi_NonCNS_vs_ARB", "ALL_dedup", "Strict_Dementia_AD")], PALETTE["teal"]),
        ("Non-CNS ACEi vs ARB: Age ≥65 HCP", r9[("HF_ACEi_NonCNS_vs_ARB", "Age65plus_HCP_dedup", "Strict_Dementia_AD")], PALETTE["teal"]),
        ("Non-CNS ACEi vs ARB: Role-1 HCP", r9[("HF_ACEi_NonCNS_vs_ARB", "Role1_HCP_dedup", "Strict_Dementia_AD")], PALETTE["teal"]),
        ("CNS-ACEi vs ARB: HCP Dedup*", r9[("HF_ACEi_CNS_Penetrating_vs_ARB", "HCP_dedup", "Strict_Dementia_AD")], PALETTE["rose"]),
        ("CNS-ACEi vs ARB: Age ≥65 HCP*", r9[("HF_ACEi_CNS_Penetrating_vs_ARB", "Age65plus_HCP_dedup", "Strict_Dementia_AD")], PALETTE["rose"]),
        ("CNS-ACEi vs ARB: Role-1 HCP*", r9[("HF_ACEi_CNS_Penetrating_vs_ARB", "Role1_HCP_dedup", "Strict_Dementia_AD")], PALETTE["rose"]),
    ]
    y1 = np.arange(len(hf_items))
    ax1.axvline(1.0, color=PALETTE["slate"], linestyle="--", linewidth=1.1)
    for i, (lbl, row, col) in enumerate(hf_items):
        ror, lo, hi = row["ror"], max(row["ci_lo"], 0.05), row["ci_hi"]
        ax1.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt="o", color=col, ecolor=col, elinewidth=1.9, capsize=3.5, markersize=5.8)
        ax1.text(hi * 1.12, i, f"{ror:.2f} [{row['ci_lo']:.2f}–{hi:.2f}]", va="center", ha="left", fontsize=7.6, color=col,
                 fontweight="bold" if col == PALETTE["rose"] else "normal")

    ax1.set_xscale("log")
    ax1.set_xlim(0.05, 190)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([x[0] for x in hf_items], fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlabel("Strict Dementia / AD Reporting Odds Ratio vs. HF ARB (Log Scale)")
    ax1.set_title("A. HF Amyloid-Enzyme Inhibitors vs. ARB (*Unmasked in Panel B)")
    ax1.grid(True, axis="x", linestyle=":", alpha=0.35)

    # Panel B: Gate 7 Forensic Dissection of the 39 CNS-ACEi Strict Dementia Cases
    cases = ramipril_forensics["cases"]
    n_tot = len(cases)
    n_pl = sum(1 for c in cases if c.get("country") == "PL")
    n_eu = sum(1 for c in cases if c.get("country") == "EU")
    n_other = n_tot - n_pl - n_eu
    n_golonko = sum(
        1 for c in cases
        if "golonko" in (c.get("literaturereference") or "").lower()
        or "falls in an elderly person" in (c.get("literaturereference") or "").lower()
        or "upadki u starszej" in (c.get("literaturereference") or "").lower()
    )
    n_lit_any = sum(1 for c in cases if (c.get("literaturereference") or "").strip())
    n_dec2021 = sum(1 for c in cases if str(c.get("receivedate") or "").startswith("202112"))
    n_2021_22 = sum(1 for c in cases if str(c.get("receivedate") or "")[:4] in ("2021", "2022"))
    distinct_mfr_golonko = len({
        str(c.get("companynumb") or "")[:10]
        for c in cases
        if "golonko" in (c.get("literaturereference") or "").lower()
        or "falls in an elderly person" in (c.get("literaturereference") or "").lower()
        or "upadki u starszej" in (c.get("literaturereference") or "").lower()
    })

    cats = [
        f"Total HF CNS-ACEi\nDementia Cases",
        f"Poland (PL) +\nGeneric EU",
        f"2021–2022\nArrival Cluster",
        f"Explicit Literature\nReports",
        f"Single Case Report:\nGolonko & Bien (2021)",
        f"Single Month:\nDec 2021 (202112)",
    ]
    counts = [n_tot, n_pl + n_eu, n_2021_22, n_lit_any, n_golonko, n_dec2021]
    colors = [PALETTE["navy"], PALETTE["rose"], PALETTE["amber"], PALETTE["amber"], PALETTE["red"], PALETTE["red"]]

    y2 = np.arange(len(cats))
    bars = ax2.barh(y2, counts, color=colors, height=0.58)
    for b, cnt in zip(bars, counts):
        pct = 100.0 * cnt / n_tot if n_tot else 0.0
        ax2.text(cnt + 0.7, b.get_y() + b.get_height() / 2, f"{cnt}/{n_tot} ({pct:.0f}%)", va="center", ha="left", fontsize=8.3, fontweight="bold")

    ax2.set_yticks(y2)
    ax2.set_yticklabels(cats, fontsize=8.2)
    ax2.invert_yaxis()
    ax2.set_xlim(0, n_tot * 1.32)
    ax2.set_xlabel("Number of Deduplicated FAERS Case Reports")
    ax2.set_title("B. Gate 7: Cross-Manufacturer Literature Multiplication")

    box_txt = (
        f"Forensic finding:\n"
        f"1 Polish geriatric paper translated under ≥4 journal names\n"
        f"syndicated across {distinct_mfr_golonko} distinct companynumb prefixes,\n"
        f"bypassing standard date & cross-mfr dedup."
    )
    ax2.text(0.98, 0.06, box_txt, transform=ax2.transAxes, ha="right", va="bottom",
             fontsize=7.6, bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF2F2", edgecolor=PALETTE["rose"]))

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig4_gate7_ramipril_literature_forensics.{ext}")
    plt.close(fig)
    return {
        "file": "fig4_gate7_ramipril_literature_forensics.png",
        "n_tot": n_tot, "n_pl": n_pl, "n_eu": n_eu, "n_other": n_other,
        "n_lit_any": n_lit_any, "n_golonko": n_golonko, "n_dec2021": n_dec2021,
        "distinct_mfr_golonko": distinct_mfr_golonko,
    }


def main():
    m_uni = load_json("v1_01_universe_manifest.json")
    m_cis = load_json("v1_05_atlas_manifest.json")
    m_tri = load_json("v1_06_triage_manifest.json")
    faers8 = load_json("v1_08_faers_negctrl_hcp_audit.json")
    faers9 = load_json("v1_09_v4_grade_faers_streaming.json")
    ram_for = load_json("v1_11_ramipril_cluster_forensics.json")
    coloc_comb = load_json("v1_12_untruncated_coloc_grid_combined.json")

    f1 = build_figure_1(m_uni, m_cis, m_tri)
    f2 = build_figure_2(coloc_comb)
    f3 = build_figure_3(faers8, faers9)
    f4 = build_figure_4(faers9, ram_for)

    con = duckdb.connect()
    t2_gold = pd.read_csv(AUDIT_DIR / "v1_06_tier2_gold_shortlist.csv")
    overlap_df = pd.read_csv(AUDIT_DIR / "v1_11_flagship_cohort_overlap_audit.csv")

    lines = []
    lines.append("=" * 88)
    lines.append("PAN-DRUG GENETIC & PHARMACOVIGILANCE ATLAS — MASTER AUDIT BUNDLE (v1_13)")
    lines.append("=" * 88)

    lines.append("\n[1] UNIVERSE & STRICT CIS-GATE ATTRITION (v1_01, v1_05, v1_06)")
    lines.append(f"  Open Targets Release          : {m_uni['opentargets_release']}")
    lines.append(f"  Approved Drugs Screened       : {m_uni['n_approved_drugs_with_human_target']:,}")
    lines.append(f"  Unique Human Drug Targets     : {m_uni['n_unique_human_drug_targets']:,}")
    lines.append(f"  Clinical Diseases Screened    : 214 (32 nodes mapped to 16 Tier-2 Silent Killer slots)")
    lines.append(f"  Raw Coloc Rows (H4 >= 0.70)   : {m_cis['n_raw_coloc_rows']:,}")
    lines.append(f"  Strict Cis Rows (±500 kb)     : {m_cis['n_strict_cis_coloc_rows']:,}")
    for row in m_cis["cis_gate_by_modality"]:
        lines.append(f"    - {row['qtl_type']:6s}: raw={row['raw']:7,} | cis={row['cis']:7,} | purged={row['trans_purged']:6,} ({row['pct_purged']:5.1f}%)")
    lines.append(f"  Unique Cis Gene-Disease Pairs : {m_cis['n_unique_cis_gene_disease_pairs']:,} ({m_cis['n_unique_cis_genes_hit']} genes x {m_cis['n_unique_cis_diseases_hit']} diseases)")
    lines.append(f"  Tier-2 L2G Attrition          : {json.dumps(m_tri['tier2_l2g_attrition'])}")
    lines.append(f"  Atlas Polarity Audit          : {json.dumps(m_tri['atlas_polarity_audit'])}")
    lines.append(f"  Tier-2 Gold Silent Killers    : {m_tri['n_tier2_gold_pairs']} (Repurposing={int((t2_gold['predicted_clinical_role']=='REPURPOSING_CANDIDATE').sum())}, Safety={int((t2_gold['predicted_clinical_role']=='ON_TARGET_SAFETY_RISK').sum())})")
    lines.append(f"  Tier-1 Clean L2G Atlas Pairs  : {m_tri['n_tier1_clean_atlas_pairs']}")

    lines.append("\n[2] FLAGSHIP COHORT-OVERLAP INDEPENDENCE AUDIT (v1_11)")
    for (g, d), grp in overlap_df.groupby(["gene_symbol", "disease_name"]):
        n_tot = len(grp)
        n_nonfg = int((grp["independence_status"] == "STRICTLY_NON_FINNGEN").sum())
        n_fg = int((grp["independence_status"] == "PRIMARY_FINNGEN_R12").sum())
        max_cases = int(grp["n_cases"].max())
        max_h4 = float(grp["max_h4"].max())
        lines.append(f"  {g:8s} -> {d:28s} | studies={n_tot:2d} (FG_R12={n_fg}, NonFG={n_nonfg}) | maxCases={max_cases:7,} | maxH4={max_h4:.4f}")

    lines.append("\n[3] UNTRUNCATED ±500 kb OFFICIAL R coloc::coloc.abf 5-POINT PRIOR GRIDS (v1_12 + v1_12c)")
    for loc in coloc_comb["loci"]:
        if loc.get("status") != "OK":
            lines.append(f"  {loc['locus']:26s} | status={loc.get('status')} | nSNPs={loc.get('n_snps', 0)}")
            continue
        g_map = {f"{x['p12']:.0e}": x for x in loc["prior_grid"]}
        iv = loc["lead_iv"]
        bf = loc["prior_grid"][0]["BF_H4_H3"]
        lines.append(
            f"  {loc['locus']:26s} | {loc['fg_code']} x {loc['qtd']} | nSNPs={loc['n_snps']:4d} | "
            f"H4(1e-5)={g_map['1e-05']['PP_H4']:.4f} | H4(1e-6)={g_map['1e-06']['PP_H4']:.4f} | "
            f"H4(5e-7)={g_map['5e-07']['PP_H4']:.4f} | BF={bf:6.2f} | "
            f"IV={iv['rsid']} (F={iv['f_stat']:.1f}) OR={iv['wald_or']:.3f} [{iv['wald_ci2_lo']:.3f}-{iv['wald_ci2_hi']:.3f}]"
        )

    lines.append("\n[4] V4-GRADE STREAMED FAERS KEY CONTRASTS (v1_09 + v1_11 GATE 7)")
    lines.append("  Demographics:")
    for arm, d in faers9["demographics"].items():
        lines.append(f"    {arm:20s}: N={d['n']:5,}, medAge={d['median_age']}, %F={d['pct_female']}, %HCP={d['pct_hcp']}, %Role1={d['pct_role1']}")

    key_rows = [
        ("HF_Sacubitril_vs_ARB", "ALL_dedup", "Strict_Dementia_AD"),
        ("HF_Sacubitril_vs_ARB", "HCP_dedup", "Strict_Dementia_AD"),
        ("HF_Sacubitril_vs_ARB", "Age65plus_HCP_dedup", "Strict_Dementia_AD"),
        ("HF_Sacubitril_vs_ARB", "Role1_dedup", "Strict_Dementia_AD"),
        ("HF_Sacubitril_vs_ARB", "Role1_HCP_dedup", "Broad_Cognitive"),
        ("HF_ACEi_NonCNS_vs_ARB", "ALL_dedup", "Strict_Dementia_AD"),
        ("HF_ACEi_NonCNS_vs_ARB", "Age65plus_HCP_dedup", "Strict_Dementia_AD"),
        ("HF_ACEi_NonCNS_vs_ARB", "Role1_HCP_dedup", "Strict_Dementia_AD"),
        ("HF_ACEi_CNS_Penetrating_vs_ARB", "HCP_dedup", "Strict_Dementia_AD"),
        ("HF_ACEi_CNS_Penetrating_vs_ARB", "Age65plus_HCP_dedup", "Strict_Dementia_AD"),
        ("HF_ACEi_CNS_Penetrating_vs_ARB", "Role1_HCP_dedup", "Strict_Dementia_AD"),
        ("HF_ACEi_CNS_vs_NonCNS_Direct", "Role1_HCP_dedup", "Strict_Dementia_AD"),
        ("Acro_PegvPlusSSA_vs_SSAOnly", "ALL_dedup", "AFib_Flutter"),
        ("Acro_PegvPlusSSA_vs_SSAOnly", "HCP_dedup", "AFib_Flutter"),
        ("Acro_PegvPlusSSA_vs_SSAOnly", "Role1_dedup", "AFib_Flutter"),
        ("Acro_PegvPlusSSA_vs_SSAOnly", "Role1_HCP_dedup", "AFib_Flutter"),
        ("Acro_PegvOnly_vs_SSAOnly", "Role1_dedup", "AFib_Flutter"),
    ]
    r9_idx = {(x["comparison"], x["stratum"], x["outcome"]): x for x in faers9["results"]}
    lines.append("  Key ROR Contrasts:")
    for k in key_rows:
        x = r9_idx[k]
        lines.append(
            f"    {k[0]:32s} | {k[1]:19s} | {k[2]:18s} | {x['a']:3d}/{x['n1']:5d} vs {x['c']:3d}/{x['n0']:5d} | "
            f"ROR={x['ror']:5.2f} [{x['ci_lo']:.2f}-{x['ci_hi']:.2f}] p={x['p']:.2e}"
        )

    lines.append("\n[5] GATE 7 EXACT FORENSIC COUNTS (HF CNS-ACEi STRICT DEMENTIA)")
    lines.append(
        f"  Total={f4['n_tot']} | Poland(PL)={f4['n_pl']} | Generic EU={f4['n_eu']} | Other={f4['n_other']} | "
        f"AnyLitRef={f4['n_lit_any']} | Golonko&Bien2021={f4['n_golonko']} | Dec2021={f4['n_dec2021']} | "
        f"DistinctCompanyPrefixes(Golonko)={f4['distinct_mfr_golonko']}"
    )

    lines.append("\n[6] GENERATED PUBLICATION FIGURES (300 DPI PNG + PDF)")
    for fig_path in sorted(FIG_DIR.glob("fig*.png")):
        lines.append(f"  {fig_path.name:46s} | {fig_path.stat().st_size / 1024:6.1f} KB")

    bundle_path = AUDIT_DIR / "v1_13_master_audit_bundle.txt"
    bundle_path.write_text("\n".join(lines) + "\n")
    print(f"Generated 4 publication figures in {FIG_DIR}/")
    print(f"Saved master audit bundle to {bundle_path} ({bundle_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
