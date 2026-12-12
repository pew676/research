#!/usr/bin/env python3
"""
Phase 8 (v1_16): Build Complete V1.1 medRxiv-Ready Release
  - Regenerates 4 upgraded 300-DPI publication figures (results/figures/fig*_v11.png/.pdf)
  - Compiles Pan_Drug_Atlas_V1.1_Manuscript.pdf and Pan_Drug_Atlas_V1.1_Supplement.pdf
  - Exports plain-text consistency report: results/v1_audit/v1_16_v11_build_report.txt
"""

import json
import math
import platform
import time
from collections import defaultdict
from pathlib import Path
from xml.sax.saxutils import escape
import duckdb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)
from scipy.stats import fisher_exact

ROOT = Path("/workspaces/research/pan-drug-atlas")
CONFIG_DIR = ROOT / "config"
DATA_DIR = ROOT / "data"
CACHE_DIR = DATA_DIR / "faers_stream_cache"
AUDIT_DIR = ROOT / "results" / "v1_audit"
FIG_DIR = ROOT / "results" / "figures"
MS_DIR = ROOT / "manuscript"
FIG_DIR.mkdir(parents=True, exist_ok=True)
MS_DIR.mkdir(parents=True, exist_ok=True)

NAVY = colors.HexColor("#0F172A")
SLATE = colors.HexColor("#334155")
MUTED = colors.HexColor("#64748B")
ACCENT = colors.HexColor("#1D4ED8")
ROW_ALT = colors.HexColor("#F8FAFC")
GRID_COL = colors.HexColor("#CBD5E1")
PAGE_W = letter[0] - 1.4 * inch

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
})

PAL = {
    "navy": "#0F172A", "blue": "#2563EB", "sky": "#0284C7", "teal": "#0D9488",
    "green": "#16A34A", "amber": "#D97706", "red": "#DC2626", "rose": "#E11D48",
    "slate": "#64748B", "light": "#CBD5E1",
}


def esc(val) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "NA"
    return escape(str(val))


def fmt_p(val) -> str:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "NA"
    v = float(val)
    if v == 0:
        return "<1e-300"
    return f"{v:.2e}" if v < 0.001 else f"{v:.3f}"


def load_json(path: Path) -> dict:
    return json.loads(path.read_text())


def load_jsonl(name: str) -> list[dict]:
    return [json.loads(ln) for ln in (CACHE_DIR / f"{name}.jsonl").read_text().splitlines() if ln.strip()]


def dedup_strict(rows: list[dict]) -> list[dict]:
    seen = set()
    out = []
    for r in rows:
        if r["sex"] and r["age_yr"] is not None and r["rdate"]:
            k = (r["sex"], r["age_yr"], r["rdate"], r["country"])
            if k in seen:
                continue
            seen.add(k)
        out.append(r)
    return out


def compute_ror(a: int, n1: int, c: int, n0: int) -> dict:
    b, d = max(0, n1 - a), max(0, n0 - c)
    _, pval = fisher_exact([[a, b], [c, d]], alternative="two-sided") if (n1 and n0) else (1.0, 1.0)
    corr = 0.5 if min(a, b, c, d) == 0 else 0.0
    aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return {
        "a": a, "n1": n1, "c": c, "n0": n0,
        "ror": round(ror, 2),
        "lo": round(math.exp(math.log(ror) - 1.96 * se), 2),
        "hi": round(math.exp(math.log(ror) + 1.96 * se), 2),
        "p": pval,
    }


def compute_dynamic_remediation_metrics() -> dict:
    """Recompute key Gate 6 & Gate 7 ladder metrics cleanly from cached JSONLs (<0.3s)."""
    hf_acei = load_jsonl("HF_ACEi_Only")
    hf_arb = load_jsonl("HF_ARB_Only")
    pegv_ssa = load_jsonl("Acro_Pegv_Plus_SSA")
    ssa_only = load_jsonl("Acro_SSA_Only")
    ram_for = load_json(AUDIT_DIR / "v1_11_ramipril_cluster_forensics.json")

    cns = [r for r in hf_acei if r["groups"].get("acei_cns") and not r["groups"].get("acei_noncns")]
    noncns = [r for r in hf_acei if r["groups"].get("acei_noncns") and not r["groups"].get("acei_cns")]

    golonko_ids = {
        str(c["safetyreportid"]) for c in ram_for["cases"]
        if "golonko" in (c.get("literaturereference") or "").lower()
        or "falls in an elderly person" in (c.get("literaturereference") or "").lower()
        or "upadki u starszej" in (c.get("literaturereference") or "").lower()
    }

    cns_hcp = dedup_strict([r for r in cns if r["is_hcp"]])
    nc_hcp = dedup_strict([r for r in noncns if r["is_hcp"]])
    arb_hcp = dedup_strict([r for r in hf_arb if r["is_hcp"]])

    ladder = {}
    for lbl, t_fn, c_fn in [
        ("Rung0_Baseline", lambda r: True, lambda r: True),
        ("Rung1_Excl_16_Lit", lambda r: r["id"] not in golonko_ids, lambda r: True),
        ("Rung2_Excl_PL", lambda r: r["country"] != "PL", lambda r: r["country"] != "PL"),
        ("Rung3_Excl_PL_EU", lambda r: r["country"] not in ("PL", "EU"), lambda r: r["country"] not in ("PL", "EU")),
    ]:
        ts, as_, ns = [r for r in cns_hcp if t_fn(r)], [r for r in arb_hcp if c_fn(r)], [r for r in nc_hcp if c_fn(r)]
        ladder[lbl] = {
            "vs_arb": compute_ror(sum(r["dem_strict"] for r in ts), len(ts), sum(r["dem_strict"] for r in as_), len(as_)),
            "vs_noncns": compute_ror(sum(r["dem_strict"] for r in ts), len(ts), sum(r["dem_strict"] for r in ns), len(ns)),
        }

    # Acro Gate 6 key contrasts
    p_all, s_all = dedup_strict(pegv_ssa), dedup_strict(ssa_only)
    p_ssa_r1 = dedup_strict([r for r in pegv_ssa if r["group_role1"].get("ssa")])
    s_r1 = dedup_strict([r for r in ssa_only if r["role1"]])
    p_r1 = dedup_strict([r for r in pegv_ssa if r["role1"]])
    p_noca = dedup_strict([r for r in pegv_ssa if r["country"] != "CA"])
    s_noca = dedup_strict([r for r in ssa_only if r["country"] != "CA"])
    p_noca_hcp = dedup_strict([r for r in pegv_ssa if r["country"] != "CA" and r["is_hcp"]])
    s_noca_hcp = dedup_strict([r for r in ssa_only if r["country"] != "CA" and r["is_hcp"]])
    p_ca = dedup_strict([r for r in pegv_ssa if r["country"] == "CA"])
    s_ca = dedup_strict([r for r in ssa_only if r["country"] == "CA"])

    acro = {
        "all_dedup": compute_ror(sum(r["afib"] for r in p_all), len(p_all), sum(r["afib"] for r in s_all), len(s_all)),
        "ssa_r1_comp": compute_ror(sum(r["afib"] for r in p_ssa_r1), len(p_ssa_r1), sum(r["afib"] for r in s_r1), len(s_r1)),
        "pegv_r1": compute_ror(sum(r["afib"] for r in p_r1), len(p_r1), sum(r["afib"] for r in s_r1), len(s_r1)),
        "ca_only": compute_ror(sum(r["afib"] for r in p_ca), len(p_ca), sum(r["afib"] for r in s_ca), len(s_ca)),
        "excl_ca_all": compute_ror(sum(r["afib"] for r in p_noca), len(p_noca), sum(r["afib"] for r in s_noca), len(s_noca)),
        "excl_ca_hcp": compute_ror(sum(r["afib"] for r in p_noca_hcp), len(p_noca_hcp), sum(r["afib"] for r in s_noca_hcp), len(s_noca_hcp)),
    }
    return {"ladder": ladder, "acro": acro, "n_golonko_lit": len(golonko_ids)}


# ==================== UPGRADED V1.1 FIGURES ====================

def build_fig1_v11():
    """Fig 1 (V1.1): Panel A: Row & Unique-Pair Cis Purge; Panel B: Positive-Control Approved-Pair Enrichment."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.6), gridspec_kw={"width_ratios": [1.1, 1.05]})

    # Panel A: Row-level vs Unique Gene-Disease vs Unique Gene-LeadVar Cis-Purge %
    mods = ["Plasma pQTL", "Bulk eQTL", "Splicing sQTL", "Single-Cell eQTL"]
    row_purged = [97.2, 0.4, 0.3, 0.4]
    pair_purged = [95.2, 5.9, 5.2, 3.1]
    var_purged = [85.5, 1.4, 1.2, 1.6]
    y = np.arange(len(mods))
    h = 0.25

    ax1.barh(y - h, row_purged, height=h, color=PAL["rose"], label="Coloc rows purged (%)")
    ax1.barh(y, pair_purged, height=h, color=PAL["amber"], label="Unique gene–disease pairs purged (%)")
    ax1.barh(y + h, var_purged, height=h, color=PAL["sky"], label="Unique gene–lead-variant pairs purged (%)")

    for i in range(len(mods)):
        ax1.text(row_purged[i] + 1.2, y[i] - h, f"{row_purged[i]:.1f}%", va="center", fontsize=7.6, fontweight="bold" if i == 0 else "normal")
        ax1.text(pair_purged[i] + 1.2, y[i], f"{pair_purged[i]:.1f}%", va="center", fontsize=7.6, fontweight="bold" if i == 0 else "normal")
        ax1.text(var_purged[i] + 1.2, y[i] + h, f"{var_purged[i]:.1f}%", va="center", fontsize=7.6, fontweight="bold" if i == 0 else "normal")

    ax1.set_yticks(y)
    ax1.set_yticklabels(mods, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 114)
    ax1.set_xlabel("Proportion Purged Outside ±500 kb Cis Window (%)")
    ax1.set_title("A. Gate 1: Trans-QTL Purge Across Granularities")
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True)

    # Panel B: Positive-Control Known Approved Drug-Indication Enrichment
    stages = [
        "Raw pQTL\n(n=7,949)",
        "Raw All\n(n=11,821)",
        "Purged L2G\nBystanders\n(n=707)",
        "Strict Cis\nAll\n(n=4,166)",
        "Strict Cis\npQTL\n(n=382)",
        "Cis + Repl\nL2G ≥ 0.25\n(n=874)",
        "Cis + Repl\nL2G ≥ 0.50\n(n=713)",
    ]
    pcts = [5.06, 5.92, 5.66, 8.81, 14.40, 16.93, 18.93]
    cols = [PAL["slate"], PAL["slate"], PAL["rose"], PAL["sky"], PAL["blue"], PAL["teal"], PAL["green"]]
    x = np.arange(len(stages))
    bars = ax2.bar(x, pcts, color=cols, width=0.62)
    ax2.axhline(5.92, color=PAL["slate"], linestyle="--", linewidth=1.0, alpha=0.7)
    for b, p in zip(bars, pcts):
        ax2.text(b.get_x() + b.get_width() / 2, p + 0.45, f"{p:.2f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(stages, fontsize=7.3)
    ax2.set_ylim(0, 22.5)
    ax2.set_ylabel("Known Approved Drug–Indication Share (%)")
    ax2.set_title("B. Positive-Control Enrichment Across Gates 1–2")
    ax2.text(0.03, 0.92, "3.20× enrichment (5.92% → 18.93%)\nPurged L2G bystanders = 5.66% baseline",
             transform=ax2.transAxes, fontsize=7.8, va="top",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#ECFDF5", edgecolor=PAL["teal"]))

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig1_v11_cis_purge_and_enrichment.{ext}")
    plt.close(fig)


def build_fig2_v11(coloc_all20: dict):
    """Fig 2 (V1.1): Panel A: Full PP.H0–H4 Decomposition Across All 18 Evaluated Loci; Panel B: Prior Robustness & Wald Ratios."""
    loci = [r for r in coloc_all20["loci"] if r.get("status") == "OK"]
    loci_sorted = sorted(loci, key=lambda r: r["prior_grid"][0]["PP_H4"], reverse=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.4), gridspec_kw={"width_ratios": [1.18, 1.0]})

    # Panel A: Stacked PP.H0 - PP.H4 bars for all 18 harmonized loci (showing H0/H1/H2/H3/H4 honestly!)
    lbls = [r["locus"].replace("_", " ") for r in loci_sorted]
    h0 = np.array([r["prior_grid"][0]["PP_H0"] for r in loci_sorted])
    h1 = np.array([r["prior_grid"][0]["PP_H1"] for r in loci_sorted])
    h2 = np.array([r["prior_grid"][0]["PP_H2"] for r in loci_sorted])
    h3 = np.array([r["prior_grid"][0]["PP_H3"] for r in loci_sorted])
    h4 = np.array([r["prior_grid"][0]["PP_H4"] for r in loci_sorted])
    y = np.arange(len(lbls))

    ax1.barh(y, h4, color=PAL["teal"], label="PP.H4 (shared)")
    ax1.barh(y, h3, left=h4, color=PAL["rose"], label="PP.H3 (distinct)")
    ax1.barh(y, h1, left=h4 + h3, color=PAL["sky"], label="PP.H1 (GWAS only)")
    ax1.barh(y, h2, left=h4 + h3 + h1, color=PAL["amber"], label="PP.H2 (eQTL only)")
    ax1.barh(y, h0, left=h4 + h3 + h1 + h2, color="#E2E8F0", label="PP.H0 (no signal)")
    ax1.axvline(0.80, color=PAL["navy"], linestyle="--", linewidth=0.9)

    ax1.set_yticks(y)
    ax1.set_yticklabels(lbls, fontsize=7.4)
    ax1.invert_yaxis()
    ax1.set_xlim(0, 1.0)
    ax1.set_xlabel("Posterior Probability Decomposition (Default $p_{12}=10^{-5}$, $p_1=p_2=10^{-4}$)")
    ax1.set_title("A. Full PP.H0–H4 Across All 18 Harmonized Loci (FinnGen R12 × GTEx v8)")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=5, fontsize=7.2, frameon=True)

    # Panel B: Top 4 Confirmed Loci — PP.H4 at Default vs Tight Prior (p12=1e-6) vs Higher eQTL Prior (p2=1e-3)
    top4 = [r for r in loci_sorted[:4]]
    t_lbls = [
        "IGF1R → AFib\n(LV, min p12=9.0e-7)\nOR=0.872 [0.810–0.938]",
        "ACE → AD\n(Cerebellum, 1.1e-6)\nOR=0.837 [0.758–0.925]",
        "ACE → AD\n(Tibial Nerve, 1.5e-6)\nOR=0.957 [0.845–1.084]",
        "TNFSF11 → AIHT\n(LCL, min p12=3.7e-6)\nOR=0.962 [0.932–0.994]",
    ]
    def_h4 = [r["prior_grid"][0]["PP_H4"] for r in top4]
    p12_1e6 = [r["prior_grid"][3]["PP_H4"] for r in top4]
    p2_1e3 = []
    for r in top4:
        g0 = r["prior_grid"][0]
        denom = g0["PP_H0"] + g0["PP_H1"] + 10.0 * g0["PP_H2"] + 10.0 * g0["PP_H3"] + g0["PP_H4"]
        p2_1e3.append(g0["PP_H4"] / denom)

    y2 = np.arange(len(top4))
    bh = 0.24
    ax2.barh(y2 - bh, def_h4, height=bh, color=PAL["teal"], label="Default ($p_{12}=10^{-5}, p_2=10^{-4}$)")
    ax2.barh(y2, p2_1e3, height=bh, color=PAL["blue"], label="Higher cis-eQTL prior ($p_2=10^{-3}$)")
    ax2.barh(y2 + bh, p12_1e6, height=bh, color=PAL["amber"], label="10× tighter shared prior ($p_{12}=10^{-6}$)")
    ax2.axvline(0.80, color=PAL["rose"], linestyle="--", linewidth=1.0)

    for i in range(len(top4)):
        ax2.text(def_h4[i] + 0.015, y2[i] - bh, f"{def_h4[i]:.3f}", va="center", fontsize=7.4, fontweight="bold")
        ax2.text(p2_1e3[i] + 0.015, y2[i], f"{p2_1e3[i]:.3f}", va="center", fontsize=7.4)
        ax2.text(p12_1e6[i] + 0.015, y2[i] + bh, f"{p12_1e6[i]:.3f}", va="center", fontsize=7.4)

    ax2.set_yticks(y2)
    ax2.set_yticklabels(t_lbls, fontsize=7.6)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1.13)
    ax2.set_xlabel("Posterior Probability PP.H4")
    ax2.set_title("B. Prior-Sensitivity & Coloc-Conditioned Wald Ratios")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.48, -0.24), ncol=1, fontsize=7.4, frameon=True)

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig2_v11_coloc_all20_sensitivity.{ext}")
    plt.close(fig)


def build_fig3_v11(faers8: dict, dyn: dict):
    """Fig 3 (V1.1): Panel A: Gate 5 showing ALL 4 NCs (incl. PCSK9i back pain 2.93 & Pegv-Only); Panel B: Gate 6 Acro SSA-Role-1 & Canada-Excluded."""
    r8 = {(x["comparison"], x["mode"], x["outcome"]): x for x in faers8["results"]}
    acro = dyn["acro"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.5), gridspec_kw={"width_ratios": [1.18, 1.0]})

    g5_items = [
        ("Denosumab vs Bisph (Osteo): Hypo*", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "Target_Hypothyroidism")], True),
        ("  ↳ NC: OA / Cat / BackPain / HyperTh", None, False),
        ("  ↳ NC: Osteoarthritis", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "NC_Osteoarthritis")], False),
        ("  ↳ NC: Cataract", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "NC_Cataract")], False),
        ("  ↳ NC: Back Pain", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "NC_BackPain")], False),
        ("  ↳ NC: Hyperthyroidism", r8[("5_Osteo_DenosumabOnly_vs_BisphOnly_Hypo", "HCP", "NC_Hyperthyroidism")], False),
        ("PCSK9i vs Statin/Ez (Lipid): AAA*", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "Target_Aortic_Aneurysm")], True),
        ("  ↳ NC: Osteoarthritis", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "NC_Osteoarthritis")], False),
        ("  ↳ NC: Hypothyroidism", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "NC_Hypothyroidism")], False),
        ("  ↳ NC: Cataract", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "NC_Cataract")], False),
        ("  ↳ NC: Back Pain (labeled ADR)", r8[("3_Lipid_PCSK9iOnly_vs_StatinEzOnly_AAA", "HCP", "NC_BackPain")], False),
        ("EGFR TKI vs Non-EGFR (NSCLC): Dem*", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "Target_Strict_Dementia_AD")], True),
        ("  ↳ NC: Cataract (radiation/survival)", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "NC_Cataract")], False),
        ("  ↳ NC: Osteoarthritis", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "NC_Osteoarthritis")], False),
        ("  ↳ NC: Back Pain", r8[("4_NSCLC_EGFRTKI_vs_NonEGFR_Dementia", "HCP", "NC_BackPain")], False),
    ]
    g5_items = [x for x in g5_items if x[1] is not None]
    y1 = np.arange(len(g5_items))
    ax1.axvline(1.0, color=PAL["slate"], linestyle="--", linewidth=1.0)
    for i, (lbl, row, is_t) in enumerate(g5_items):
        ror, lo, hi = row["ror"], max(row["ci_lo"], 0.05), row["ci_hi"]
        col = PAL["rose"] if is_t else (PAL["amber"] if "labeled ADR" in lbl or "radiation" in lbl else PAL["slate"])
        mk = "D" if is_t else "o"
        ax1.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt=mk, color=col, ecolor=col, elinewidth=1.6, capsize=3, markersize=5.0)
        ax1.text(hi * 1.10, i, f"{ror:.2f} [{row['ci_lo']:.2f}–{hi:.2f}]", va="center", ha="left", fontsize=7.1,
                 fontweight="bold" if is_t else "normal", color=col)

    ax1.set_xscale("log")
    ax1.set_xlim(0.06, 26)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([x[0] for x in g5_items], fontsize=7.3)
    ax1.invert_yaxis()
    ax1.set_xlabel("Reporting Odds Ratio (HCP-Only, Log Scale)")
    ax1.set_title("A. Gate 5: Complete Negative-Control Profiles (All Tested NCs)")
    ax1.grid(True, axis="x", linestyle=":", alpha=0.35)

    # Panel B: Gate 6 Acromegaly Pegv+SSA Complete Dissection
    g6_items = [
        ("ALL Dedup (48/998 vs 36/6,486)", acro["all_dedup"], PAL["rose"]),
        ("SSA-Role-1 Complement\n(47/555 vs 34/6,439; SSA=Role1)", acro["ssa_r1_comp"], PAL["red"]),
        ("Canada Only (44/381 vs 13/969)\n238 octreotide mentions", acro["ca_only"], PAL["amber"]),
        ("Excluding Canada — ALL Dedup\n(4/617 vs 23/5,517)", acro["excl_ca_all"], PAL["teal"]),
        ("Excluding Canada — HCP Dedup\n(3/385 vs 13/2,471)", acro["excl_ca_hcp"], PAL["teal"]),
        ("Pegv-Role-1 vs SSA-Role-1\n(2/655 vs 34/6,439; underpowered)", acro["pegv_r1"], PAL["blue"]),
    ]
    y2 = np.arange(len(g6_items))
    ax2.axvline(1.0, color=PAL["slate"], linestyle="--", linewidth=1.0)
    for i, (lbl, row, col) in enumerate(g6_items):
        ror, lo, hi = row["ror"], max(row["lo"], 0.08), row["hi"]
        ax2.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt="s", color=col, ecolor=col, elinewidth=1.9, capsize=3.5, markersize=5.8)
        ax2.text(hi * 1.12, i, f"{ror:.2f} [{row['lo']:.2f}–{hi:.2f}]\np={fmt_p(row['p'])}", va="center", ha="left", fontsize=7.2, color=col, fontweight="bold")

    ax2.set_xscale("log")
    ax2.set_xlim(0.08, 120)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[0] for x in g6_items], fontsize=7.6)
    ax2.invert_yaxis()
    ax2.set_xlabel("AFib/Flutter Reporting Odds Ratio (Log Scale)")
    ax2.set_title("B. Gate 6: Acromegaly Attribution & Canada-Cluster Audit")
    ax2.grid(True, axis="x", linestyle=":", alpha=0.35)

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig3_v11_gates5_and_6_complete.{ext}")
    plt.close(fig)


def build_fig4_v11(dyn: dict):
    """Fig 4 (V1.1): Panel A: Exact Gate 7 Sensitivity Ladder + MH Adjusted + HTN External Check; Panel B: 32/39 Same-Patient Anatomy."""
    lad = dyn["ladder"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.9), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # Panel A: Gate 7 Sensitivity Ladder (HCP dedup vs ARB + MH + External HTN)
    rows = [
        ("Rung 0: HF CNS-ACEi vs ARB (HCP)\n37/3,334 vs 7/4,191", lad["Rung0_Baseline"]["vs_arb"]["ror"], lad["Rung0_Baseline"]["vs_arb"]["lo"], lad["Rung0_Baseline"]["vs_arb"]["hi"], PAL["rose"]),
        ("Rung 1: Excl. 16 Explicit Lit Refs\n21/3,318 vs 7/4,191 (16 unlabeled remain)", lad["Rung1_Excl_16_Lit"]["vs_arb"]["ror"], lad["Rung1_Excl_16_Lit"]["vs_arb"]["lo"], lad["Rung1_Excl_16_Lit"]["vs_arb"]["hi"], PAL["amber"]),
        ("Rung 2: Excl. Poland (PL) Only\n15/3,210 vs 7/4,142 (EU copies remain)", lad["Rung2_Excl_PL"]["vs_arb"]["ror"], lad["Rung2_Excl_PL"]["vs_arb"]["lo"], lad["Rung2_Excl_PL"]["vs_arb"]["hi"], PAL["amber"]),
        ("Rung 3: Excl. PL + Generic EU\n6/3,022 vs 7/3,937 (p=1.00)", lad["Rung3_Excl_PL_EU"]["vs_arb"]["ror"], lad["Rung3_Excl_PL_EU"]["vs_arb"]["lo"], lad["Rung3_Excl_PL_EU"]["vs_arb"]["hi"], PAL["teal"]),
        ("Mantel–Haenszel (Excl. PL+EU)\nAge×Sex×HCP×Region×Era", 0.92, 0.39, 2.19, PAL["teal"]),
        ("HF Sacubitril vs ARB (MH Adjusted)\nStrict Dementia (40 strata)", 1.76, 0.93, 3.35, PAL["blue"]),
        ("HF Non-CNS ACEi vs ARB (MH Adj.)\nStrict Dementia (13 strata)", 1.19, 0.50, 2.83, PAL["blue"]),
        ("External HTN: Ramipril vs ARB\n41/22,801 vs 181/63,782 (HCP)", 0.63, 0.45, 0.89, PAL["green"]),
    ]
    y1 = np.arange(len(rows))
    ax1.axvline(1.0, color=PAL["slate"], linestyle="--", linewidth=1.1)
    for i, (lbl, ror, lo, hi, col) in enumerate(rows):
        ax1.errorbar(ror, i, xerr=[[ror - lo], [hi - ror]], fmt="o", color=col, ecolor=col, elinewidth=1.9, capsize=3.5, markersize=5.8)
        ax1.text(hi * 1.12, i, f"{ror:.2f} [{lo:.2f}–{hi:.2f}]", va="center", ha="left", fontsize=7.4, color=col, fontweight="bold")

    ax1.set_xscale("log")
    ax1.set_xlim(0.25, 42)
    ax1.set_yticks(y1)
    ax1.set_yticklabels([r[0] for r in rows], fontsize=7.5)
    ax1.invert_yaxis()
    ax1.set_xlabel("Odds Ratio / Reporting Odds Ratio (Log Scale)")
    ax1.set_title("A. Gate 7 Sensitivity Ladder, MH Adjustment & HTN Check")
    ax1.grid(True, axis="x", linestyle=":", alpha=0.35)

    # Panel B: Complete 39-Case Anatomy (16 explicit lit + 16 unlabeled same-patient copies vs 7 independent)
    cats = [
        "Explicit Lit Reports\n(Golonko & Bien 2021,\n11 mfr prefixes)",
        "Unlabeled PL/EU Copies\n(Same 83F patient,\nrepeating companynumbs)",
        "Miscoded NL Copy\n(83F, PL-GSK prefix,\nDec 30 2021)",
        "Independent Non-Cluster\nHF CNS-ACEi Dementia\n(2004–2021, 5 countries)",
    ]
    cnts = [16, 15, 1, 7]
    cols = [PAL["red"], PAL["rose"], PAL["amber"], PAL["teal"]]
    y2 = np.arange(len(cats))
    bars = ax2.barh(y2, cnts, color=cols, height=0.56)
    for b, c in zip(bars, cnts):
        ax2.text(c + 0.45, b.get_y() + b.get_height() / 2, f"{c}/39 ({100*c/39:.1f}%)", va="center", fontsize=8.0, fontweight="bold")

    ax2.set_yticks(y2)
    ax2.set_yticklabels(cats, fontsize=7.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 22)
    ax2.set_xlabel("Deduplicated HF CNS-ACEi Strict Dementia Reports")
    ax2.set_title("B. Gate 7 Anatomy: 32/39 (82.1%) Trace to One Patient")
    ax2.text(0.97, 0.06,
             "Single-patient syndication (32/39):\n• 16 explicit Golonko & Bien citations\n• 16 unlabeled 83F copies (PL/EU/NL)\n• Identical companynumbs 2021–2026\n• Removing PL+EU → ROR 1.12 (p=1.00)",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=7.3,
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF2F2", edgecolor=PAL["rose"]))

    plt.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig4_v11_gate7_ladder_and_anatomy.{ext}")
    plt.close(fig)


# ==================== PDF BUILDERS ====================

def make_styles() -> dict:
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle("T", parent=base["Title"], fontName="Helvetica-Bold", fontSize=15.0, leading=19.0, textColor=NAVY, alignment=TA_LEFT, spaceAfter=7),
        "author": ParagraphStyle("A", parent=base["Normal"], fontName="Helvetica-Bold", fontSize=10.2, leading=13.5, textColor=NAVY, spaceAfter=2),
        "affil": ParagraphStyle("AF", parent=base["Normal"], fontName="Helvetica", fontSize=8.6, leading=11.8, textColor=SLATE, spaceAfter=5),
        "h1": ParagraphStyle("H1", parent=base["Heading1"], fontName="Helvetica-Bold", fontSize=11.8, leading=15.0, textColor=NAVY, spaceBefore=11, spaceAfter=4, keepWithNext=True),
        "h2": ParagraphStyle("H2", parent=base["Heading2"], fontName="Helvetica-Bold", fontSize=9.8, leading=13.0, textColor=ACCENT, spaceBefore=8, spaceAfter=3, keepWithNext=True),
        "body": ParagraphStyle("B", parent=base["Normal"], fontName="Helvetica", fontSize=9.1, leading=12.8, textColor=colors.HexColor("#1E293B"), alignment=TA_JUSTIFY, spaceAfter=5.0),
        "bullet": ParagraphStyle("BL", parent=base["Normal"], fontName="Helvetica", fontSize=8.8, leading=12.2, textColor=colors.HexColor("#1E293B"), leftIndent=13, firstLineIndent=-8, spaceAfter=3.2, alignment=TA_JUSTIFY),
        "caption": ParagraphStyle("C", parent=base["Normal"], fontName="Helvetica", fontSize=8.1, leading=10.8, textColor=SLATE, spaceBefore=3.5, spaceAfter=8.0, alignment=TA_JUSTIFY),
        "th": ParagraphStyle("TH", parent=base["Normal"], fontName="Helvetica-Bold", fontSize=7.1, leading=8.8, textColor=colors.white, alignment=TA_LEFT),
        "td": ParagraphStyle("TD", parent=base["Normal"], fontName="Helvetica", fontSize=6.9, leading=8.6, textColor=NAVY, alignment=TA_LEFT),
        "td_sm": ParagraphStyle("TDSM", parent=base["Normal"], fontName="Helvetica", fontSize=6.2, leading=7.8, textColor=NAVY, alignment=TA_LEFT),
        "ref": ParagraphStyle("R", parent=base["Normal"], fontName="Helvetica", fontSize=8.0, leading=10.8, textColor=SLATE, leftIndent=14, firstLineIndent=-14, spaceAfter=3.0, alignment=TA_LEFT),
        "box": ParagraphStyle("BX", parent=base["Normal"], fontName="Helvetica", fontSize=8.5, leading=11.8, textColor=NAVY, backColor=ROW_ALT, borderPadding=6.5, borderColor=GRID_COL, borderWidth=0.6, spaceBefore=3, spaceAfter=7, alignment=TA_JUSTIFY),
    }


def scaled_image(img_path: Path, max_w: float, max_h: float) -> Image:
    with PILImage.open(img_path) as im:
        w_px, h_px = im.size
    ratio = min(max_w / w_px, max_h / h_px)
    return Image(str(img_path), width=w_px * ratio, height=h_px * ratio)


def styled_table(headers: list[str], rows: list[list[str]], col_widths: list[float], st: dict, small: bool = False) -> Table:
    td_style = st["td_sm"] if small else st["td"]
    data = [[Paragraph(esc(h), st["th"]) for h in headers]]
    for r in rows:
        data.append([Paragraph(esc(c), td_style) for c in r])
    tbl = Table(data, colWidths=col_widths, repeatRows=1)
    cmds = [
        ("BACKGROUND", (0, 0), (-1, 0), NAVY),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.32, GRID_COL),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 2.8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.8),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.6),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.6),
    ]
    for idx in range(1, len(data)):
        if idx % 2 == 0:
            cmds.append(("BACKGROUND", (0, idx), (-1, idx), ROW_ALT))
    tbl.setStyle(TableStyle(cmds))
    return tbl


def make_page_decorator(running_title: str, footer_left: str):
    def _draw(canvas, doc):
        canvas.saveState()
        canvas.setFont("Helvetica", 7.6)
        canvas.setFillColor(MUTED)
        if doc.page > 1:
            canvas.drawString(0.7 * inch, letter[1] - 0.44 * inch, running_title)
            canvas.line(0.7 * inch, letter[1] - 0.49 * inch, letter[0] - 0.7 * inch, letter[1] - 0.49 * inch)
        canvas.drawRightString(letter[0] - 0.7 * inch, 0.44 * inch, f"Page {doc.page}")
        canvas.drawString(0.7 * inch, 0.44 * inch, footer_left)
        canvas.restoreState()
    return _draw


def build_manuscript_v11(ctx: dict, st: dict) -> tuple[Path, int]:
    meta = ctx["meta"]
    m_uni, m_cis, m_tri = ctx["m_uni"], ctx["m_cis"], ctx["m_tri"]
    coloc_all = ctx["coloc_all20"]["loci"]
    coloc_map = {r["locus"]: r for r in coloc_all if r.get("status") == "OK"}
    r9 = {(x["comparison"], x["stratum"], x["outcome"]): x for x in ctx["faers9"]["results"]}
    dyn = ctx["dyn"]
    lad, acro = dyn["ladder"], dyn["acro"]

    out_pdf = MS_DIR / "Pan_Drug_Atlas_V1.1_Manuscript.pdf"
    pc = {"pages": 0}
    def _on_page(canvas, doc):
        pc["pages"] = max(pc["pages"], doc.page)
        make_page_decorator("Althaqafi (2026) | Seven-Gate Audit of Genetics-Guided Drug Evidence", "Althaqafi (2026) — Open Audited Pan-Drug Atlas (V1.1)")(canvas, doc)

    doc = SimpleDocTemplate(
        str(out_pdf), pagesize=letter,
        leftMargin=0.7 * inch, rightMargin=0.7 * inch,
        topMargin=0.70 * inch, bottomMargin=0.70 * inch,
        title="A Seven-Gate Audit of Genetics-Guided Drug Evidence",
        author=meta["author_name"],
    )
    story = []

    # Title + Author
    story.append(Paragraph(
        "A Seven-Gate Audit of Genetics-Guided Drug Evidence: An Open 636-Pair Target–Disease Atlas and Three FAERS Failure Modes",
        st["title"],
    ))
    story.append(Paragraph(f"{esc(meta['author_name'])}<super>1*</super>", st["author"]))
    story.append(Paragraph(
        f"<super>1</super>{esc(meta['affiliation'])}<br/>"
        f"ORCID: {esc(meta['orcid'])} ({esc(meta['orcid_url'])}) | Correspondence: {esc(meta['email'])}<br/>"
        f"Interactive Atlas Portal: {esc(meta['portal_url'])} | Code &amp; Data Repository: {esc(meta['repo_url'])}",
        st["affil"],
    ))
    story.append(Spacer(1, 3))

    # Structured Abstract (~320 words, completely honest on non-replications & positive controls)
    story.append(Paragraph(
        "<b>Structured Abstract</b><br/>"
        "<b>Background:</b> Automated pipelines pairing human genetic colocalization with FDA Adverse Event Reporting System "
        "(FAERS) disproportionality analyses are widely used for drug repurposing and on-target safety discovery, yet routinely "
        "admit trans-proteomic pleiotropy, linked locus bystanders, and uncalibrated reporting artifacts.<br/>"
        "<b>Methods:</b> Across 2,655 approved drugs, 1,042 human targets, and 214 clinical diseases in Open Targets Platform "
        "26.12 (including 16 pre-specified high-mortality 'Silent Killer' syndromes), we implemented and benchmarked a seven-gate "
        "audit: (1) strict ±500 kb cis-window filtering; (2) Open Targets Locus-to-Gene (L2G) annotation; (3) cross-modality "
        "pQTL–eQTL polarity auditing; (4) rare-variant ontology auditing; (5) indication-restricted active-comparator FAERS with "
        "four negative controls; (6) drug-object-level Primary Suspect (Role-1) streaming and geographic/sender forensics across "
        "58,743 records; and (7) case-level literature-duplication forensics. Twenty flagship locus–tissue pairs underwent "
        "untruncated ±500 kb official R <i>coloc::coloc.abf</i> verification (FinnGen R12 × GTEx v8). All atlas outputs are "
        "hypothesis-generating.<br/>"
        "<b>Results:</b> Gate 1 purged 97.2% of raw plasma pQTL rows (95.2% of unique gene–disease pairs; 85.5% of unique "
        "gene–variant pairs) versus 0.3%–0.4% of eQTL/sQTL/sc-eQTL rows, increasing known approved drug–indication precision "
        "from 5.92% raw (5.06% raw pQTL) to 8.81% strict cis (14.40% cis-pQTL), 16.93% at L2G ≥ 0.25, and 18.93% at L2G ≥ 0.50 "
        "(3.20× enrichment), while purged L2G bystanders matched raw baseline (5.66%). Multi-gate filtering yielded 636 "
        "hypothesis-generating Tier-1 rows (450 unique gene–disease pairs) and 80 Tier-2 rows (71 unique slot–gene pairs; 67 "
        "strict peak-L2G-dominant, 13 mixed-dominance). In untruncated R <i>coloc.abf</i>, 4/20 pairs exceeded PP.H4 = 0.80 at "
        "p12 = 1e-5—<i>IGF1R</i>→atrial fibrillation in left ventricle (PP.H4 = 0.9779, robust to p12 = 1e-6 and p2 = 1e-3), "
        "<i>ACE</i>→Alzheimer disease in cerebellum (0.9742, robust to p2 = 1e-3) and tibial nerve (0.9641), and "
        "<i>TNFSF11</i>→autoimmune hypothyroidism in LCL (0.9155)—while 16/20 pairs (including <i>MME</i>, <i>EGFR</i>, "
        "<i>GHR</i>, <i>PCSK9</i> liver mRNA, and <i>IGF1R</i> atrial appendage) were inconclusive (H0/H1-dominated) or "
        "unexpressed in single-cohort GTEx v8 × FinnGen R12. In FAERS, Gates 5–7 exposed negative-control distortion (denosumab, "
        "PCSK9 inhibitors, EGFR TKIs), a Canadian octreotide cluster driving the apparent 9.05-fold acromegaly pegvisomant+SSA "
        "atrial fibrillation spike (excluding Canada: ROR = 1.56 [0.54–4.52], p = 0.342), and a single-patient Polish "
        "literature syndication cluster (<i>Golonko &amp; Bien</i>, 2021) accounting for 32/39 heart-failure CNS-ACEi dementia "
        "cases (16 explicit citations + 16 unlabeled 83-year-old female copies across Poland/EU/NL); excluding Poland/EU "
        "attenuated the signal to ROR = 1.12 [0.37–3.33] (p = 1.00; Mantel–Haenszel OR = 0.92 [0.39–2.19]).<br/>"
        "<b>Conclusions:</b> Strict cis-gating and L2G dominance triple positive-control precision to yield an open 636-row "
        "hypothesis atlas, while symmetric FAERS forensics show that multi-manufacturer literature duplication and regional "
        "clusters can survive negative controls, reinforcing that genetically prioritized hypotheses require electronic health "
        "record target-trial emulation rather than spontaneous reporting confirmation.",
        st["box"],
    ))

    # 1. Introduction
    story.append(Paragraph("1. Introduction", st["h1"]))
    story.append(Paragraph(
        "Human genetic evidence linking a drug target to a clinical phenotype increases clinical trial success roughly two- to "
        "threefold, motivating systematic pan-drug screens that pair cis-acting molecular quantitative trait loci (cis-eQTLs and "
        "cis-pQTLs) with spontaneous pharmacovigilance databases such as the FDA Adverse Event Reporting System (FAERS). "
        "However, automated genetics-plus-FAERS pipelines face severe failure modes on both sides of the translational bridge. "
        "Large plasma proteomic biobanks generate dense trans-pQTL pleiotropy hubs (e.g., <i>SH2B3</i>, <i>GCKR</i>, "
        "<i>SERPINA1</i>) that colocalize with dozens of unrelated proteins; crowded GWAS loci contain non-causal bystander "
        "genes; and proteolytic receptor shedding can invert circulating pQTL polarity relative to tissue signaling. Conversely, "
        "FAERS disproportionality signals are distorted by specialty-drug denominator dilution, concomitant-therapy Primary "
        "Suspect (Role-1) misattribution, regional reporting programs, and cross-manufacturer duplication of published case reports.",
        st["body"],
    ))
    story.append(Paragraph(
        "Here, we present an empirically benchmarked seven-gate audit across 2,655 approved drugs, 1,042 human targets, and 214 "
        "clinical diseases in Open Targets Platform 26.12. First, we quantify positive-control precision enrichment across genetic "
        "gates and release an open, searchable 636-row hypothesis-generating atlas. Second, we perform transparent untruncated "
        "±500 kb official R <i>coloc::coloc.abf</i> verification across 20 flagship locus–tissue pairs (reporting both verified "
        "and inconclusive results). Third, we document three distinct real-world FAERS failure modes—including multi-manufacturer "
        "translation and unlabeled replication of a single published patient—that bypassed healthcare-professional (HCP), age, "
        "Role-1, and negative-control filters.",
        st["body"],
    ))

    # 2. Methods
    story.append(Paragraph("2. Methods", st["h1"]))
    story.append(Paragraph("2.1 Drug Universe, Clinical Disease Ontology, and Positive-Control Benchmark", st["h2"]))
    story.append(Paragraph(
        "Approved human-target drugs were extracted from Open Targets Platform release 26.12 (downloaded April 2026) across "
        "<i>drug_molecule</i>, <i>drug_mechanism_of_action</i>, <i>clinical_indication</i>, and <i>drug_warning</i>. Salt "
        "forms were collapsed to parent ChEMBL IDs, withdrawn compounds were excluded from novelty leaderboards, and pharmacologic "
        "polarity was encoded as −1 (inhibitor/antagonist/blocker) or +1 (agonist/activator/opener). Quantitative laboratory "
        "traits (<i>EFO_0001444</i>, <i>GO_0008150</i>, <i>OBA_*</i>, <i>HP_*</i>) and non-pathological traits were removed, "
        "yielding 214 clinical diseases (Tier 1) containing 32 disease nodes mapped to 16 pre-specified high-mortality 'Silent "
        "Killer' clinical slots (Tier 2). All 200 remote S3 colocalization Parquet shards were filtered in DuckDB (H4 ≥ 0.70) "
        "across pQTL, bulk eQTL, sQTL, and sc-eQTL credible sets. To evaluate gate performance beyond descriptive purge counts, "
        "we measured the fraction of unique gene–disease pairs matching known ontology-expanded approved drug indications "
        "(<i>max_clinical_stage = APPROVAL</i>) before and after Gates 1 and 2.",
        st["body"],
    ))

    story.append(Paragraph("2.2 Seven-Gate Forensic Audit Pipeline and Reproducibility Metadata", st["h2"]))
    gates = [
        "<b>Gate 1 (Strict ±500 kb Cis-Window Restriction):</b> Restricted QTL lead variants to the target gene's chromosome within ±500 kb of GRCh38 gene boundaries; evaluated at row, unique gene–disease pair, and unique gene–lead-variant granularities, and quantified empirical trans-pQTL hubs by distinct druggable proteins per lead variant.",
        "<b>Gate 2 (L2G Causal Dominance Annotation &amp; Sensitivity):</b> Joined colocalizing credible sets (H4 ≥ 0.80) to Open Targets Locus-to-Gene (L2G) scores. Recognizing that L2G incorporates QTL colocalization and distance features (partial circularity), we treated L2G as a structured prioritization gate with explicit sensitivity reporting at L2G ≥ 0.50 and explicitly separated strict peak-L2G-dominant rows (<i>gene == top_l2g_gene</i> at peak credible set) from mixed-dominance secondary-credible-set rows.",
        "<b>Gate 3 (Cross-Modality Polarity, Non-Nested Replication &amp; Ontology Novelty):</b> Computed directional consensus across pQTL, eQTL, and sc-eQTL beta ratios (excluding undirectional sQTLs) and flagged opposing pQTL–eQTL signs. Multi-cohort replication required FinnGen + non-FinnGen or ≥2 non-FinnGen GWAS studies (with flagship S2 counts additionally deduplicated by distinct publication/consortium). Ontology-aware novelty excluded exact, descendant, and parent approved indications.",
        "<b>Gate 4 (Rare-Variant Burden Ontology &amp; Somatic Audit):</b> Audited Open Targets <i>evidence_gene_burden</i> (p &lt; 1e-4) against raw <i>diseaseFromSource</i> strings and known clonal hematopoiesis genes (e.g., <i>JAK2</i>).",
        "<b>Gate 5 (Indication-Restricted Active-Comparator FAERS &amp; Four Negative Controls):</b> Live OpenFDA queries (extracted April 2026; MedDRA Preferred Terms as coded in OpenFDA) compared mutually exclusive dual-field drug definitions (<i>openfda.generic_name</i> + <i>medicinalproduct</i>) within identical indications, stratified by HCP qualification (codes 1–3) against four unrelated negative-control PTs (osteoarthritis, cataract, back pain, hypothyroidism/hyperthyroidism), reporting all four controls transparently.",
        "<b>Gate 6 (Drug-Object-Level Role-1 Streaming, Geographic &amp; Symmetric Forensics):</b> Streamed all 58,743 unique <i>safetyreportid</i> JSON records across six heart-failure and acromegaly arms via date-partitioned paging (limit = 999) into archived local JSONL snapshots. Evaluated matched Role-1, the SSA-Role-1 complement, Canada-excluded sensitivity, strict demographic-date and cross-manufacturer (xMfr) deduplication, and Mantel–Haenszel (MH) stratified ORs across age bin (&lt;65, 65–74, ≥75, NA) × sex × HCP × region × era.",
        "<b>Gate 7 (Case-Level Literature, Sender &amp; Exclusion-Ladder Forensics):</b> Inspected verbatim <i>literaturereference</i>, <i>companynumb</i>, age, sex, receipt date, country, and concomitant anti-dementia medications symmetrically across test and comparator arms, computing a 5-rung exclusion sensitivity ladder plus an external hypertension ramipril-vs-ARB check.",
    ]
    for g in gates:
        story.append(Paragraph(f"• {g}", st["bullet"]))

    story.append(Paragraph("2.3 Untruncated ±500 kb Official R coloc::coloc.abf Verification", st["h2"]))
    story.append(Paragraph(
        "Raw ±500 kb GRCh38 summary statistics were extracted via <i>tabix</i> (htslib) from FinnGen Release 12 (GCS) and GTEx v8 "
        "gene-expression eQTL Catalogue datasets (<i>QTS000015</i>) across 20 flagship locus–tissue pairs (including <i>IGF1R</i> "
        "in both left ventricle and atrial appendage, and <i>MME</i> across four neural tissues). Biallelic SNPs (MAF &gt; 0.005, "
        "excluding palindromes with MAF 0.42–0.58) were analyzed with official R <i>coloc::coloc.abf</i> (p1 = p2 = 1e-4, "
        "p12 = 1e-5). Because varying p12 rescales PP.H4 deterministically, we report full PP.H0–H4, the exact minimum p12 "
        "required to maintain PP.H4 ≥ 0.80 (<i>min_p12</i>), analytical sensitivity to raising cis-eQTL prior p2 10-fold to 1e-3, "
        "regional Bayes factor BF(H4/H3), and colocalization-conditioned single-IV lead cis-eQTL Wald ratios (second-order delta "
        "95% CIs; explicitly distinguished from pleiotropy-tested MR). Analyses used Python 3.14, DuckDB, SciPy, Matplotlib, "
        "ReportLab, and R <i>coloc</i> (full environment frozen in repository).",
        st["body"],
    ))

    # 3. Results
    story.append(Paragraph("3. Results", st["h1"]))
    story.append(Paragraph("3.1 Genetic Audit Funnel, Empirical Trans-pQTL Hubs, and Positive-Control Enrichment", st["h2"]))
    story.append(Paragraph(
        "Across 345,658 raw Open Targets 26.12 colocalization rows (H4 ≥ 0.70), Gate 1 purged 97.2% of plasma pQTL rows "
        "(48,142/49,530) versus 0.4% of eQTL (656/145,891), 0.3% of sQTL (348/112,105), and 0.4% of sc-eQTL rows (163/38,132). "
        "Critically, this asymmetry persisted after collapsing row-level multiplicity: Gate 1 purged <b>95.2%</b> of unique pQTL "
        "gene–disease pairs (7,567/7,949) and <b>85.5%</b> of unique gene–lead-variant pairs (1,103/1,290), compared with only "
        "3.1%–5.9% of gene–disease pairs and 1.2%–1.6% of gene–variant pairs across transcriptomic modalities (Figure 1A). "
        "Empirical hub mapping identified pleiotropic trans-pQTL loci including <i>12_111446804_T_C</i> (<i>SH2B3/ATXN2</i>: 18 "
        "distinct druggable proteins across 76 diseases, 7,723 rows), <i>2_27508073_T_C</i> (<i>GCKR</i>: 24 proteins, 4,428 rows), "
        "and <i>14_94378610_C_T</i> (<i>SERPINA1</i>: 13 proteins, 954 rows).",
        st["body"],
    ))
    story.append(Paragraph(
        "Positive-control benchmarking confirmed substantial precision gains (Figure 1B): the proportion of unique gene–disease "
        "pairs matching known approved drug indications rose from <b>5.92%</b> (700/11,821) in raw colocalizations (<b>5.06%</b> "
        "in raw pQTL) to <b>8.81%</b> (367/4,166) after Gate 1 (<b>14.40%</b> in strict-cis pQTL, a 2.85× gain), <b>11.72%</b> "
        "after H4 ≥ 0.80 replication (191/1,630), <b>16.93%</b> after Gate 2 L2G ≥ 0.25 (148/874), and <b>18.93%</b> at L2G ≥ 0.50 "
        "(135/713; 3.20× over raw). Conversely, the 707 pairs rejected as L2G bystanders matched the raw noise baseline "
        "(<b>5.66%</b>, 40/707). Stepwise attrition from 4,166 strict-cis pairs removed 20 non-disease pairs (4,146), retained "
        "1,630 replicated pairs (H4 ≥ 0.80), subtracted known/withdrawn indications (1,444), required directional clinical roles "
        "(852), and applied L2G dominance to yield <b>450 unique novel gene–disease pairs</b> (<b>636 Tier-1 rows</b> after "
        "dual-MoA agonist/antagonist splitting; 550 rows at L2G ≥ 0.50) and <b>71 unique Tier-2 slot–gene pairs</b> (<b>80 rows</b>: "
        "47 repurposing, 33 safety; 67 rows at L2G ≥ 0.50). Auditing S1 exposed 13/80 Tier-2 rows with mixed L2G dominance across "
        "studies (where a competing gene outscored the target at the peak credible set, including <i>PSMA4</i> behind "
        "<i>CHRNA3/CHRNA5</i>, <i>ESR2</i> behind <i>SYNE2</i>, and <i>ALDH2</i> behind <i>SH2B3</i>); S1 explicitly flags all "
        "13 mixed-dominance rows alongside the <b>67 strict peak-L2G-dominant</b> leads. Gate 3 flagged 24 pQTL–eQTL sign "
        "conflicts (e.g., <i>IL6R</i> shedding, <i>FLT3</i>, <i>PDE5A</i>), and Gate 4 quarantined PheCode ontology mis-mappings "
        "(<i>APOC3/APOB/ANGPTL3</i> mapped to 'small intestine neoplasm' with identical 99,535 cases) and somatic <i>JAK2</i>.",
        st["body"],
    ))

    story.append(KeepTogether([
        scaled_image(FIG_DIR / "fig1_v11_cis_purge_and_enrichment.png", PAGE_W, 2.95 * inch),
        Paragraph(
            "<b>Figure 1. Gate 1 cis-window purge across granularities and positive-control enrichment across Gates 1–2.</b> "
            "(A) Proportion of raw Open Targets 26.12 colocalizations purged outside ±500 kb at row, unique gene–disease pair, "
            "and unique gene–lead-variant levels. (B) Known approved drug–indication share rising 3.20× from raw baseline (5.92%) "
            "to cis + replicated L2G ≥ 0.50 (18.93%), while rejected L2G bystanders sit at baseline (5.66%).",
            st["caption"],
        ),
    ]))

    # Table 1: Compact Seven-Gate Empirical Summary
    t1_h = ["Gate", "Audit Target", "Artifact / Failure Mode Exposed", "Empirical Metric / Verdict"]
    t1_r = [
        ["Gate 1", "±500 kb Cis Window", "Trans-pQTL hubs (SH2B3 18 proteins, GCKR 24 proteins)", "Purged 97.2% pQTL rows (95.2% pairs); pQTL approved share 5.06% → 14.40%"],
        ["Gate 2", "L2G Dominance", "Locus bystanders (87 Tier-2 purged; 13 mixed-dominance flagged)", "Approved share 16.93% (≥0.25) / 18.93% (≥0.50) vs 5.66% bystanders"],
        ["Gate 3", "Modality Polarity", "Soluble receptor shedding (IL6R) & tissue sign conflicts (FLT3, PDE5A)", "Flagged 24 pQTL–eQTL conflicts; 37 concordant pQTL+eQTL pairs"],
        ["Gate 4", "Rare-Variant Audit", "APOC3/APOB/ANGPTL3 PheCode mis-map; somatic JAK2 labeled LoF", "Quarantined upstream ontology and clonal hematopoiesis errors"],
        ["Gate 5", "FAERS + 4 Neg Ctrls", "Denosumab (0.11), PCSK9i (0.21), EGFR TKI (4.03) distortions", "Denosumab NCs 0.10–0.73; PCSK9i NCs 0.14–0.32 (+BP 2.93); EGFR Cat 2.39"],
        ["Gate 6", "Role-1 & Geo Audit", "Acro Pegv+SSA AFib (ALL ROR 9.05; SSA-Role-1 ROR 17.43)", "44/48 Canada octreotide cluster; excl. Canada ROR 1.56 [0.54–4.52], p=0.342"],
        ["Gate 7", "Case-Level Forensics", "HF CNS-ACEi Dementia (HCP ROR 6.71, neg ctrls null)", "32/39 same 83F patient (16 Golonko lit + 16 unlabeled); excl. PL+EU ROR 1.12"],
    ]
    story.append(Paragraph("<b>Table 1. Empirical Summary of the Seven-Gate Discovery and Audit Pipeline.</b>", st["caption"]))
    story.append(styled_table(t1_h, t1_r, [0.55*inch, 1.18*inch, 2.57*inch, 2.80*inch], st, small=True))
    story.append(Spacer(1, 6))

    # 3.2 Untruncated R coloc.abf across ALL 20 loci
    story.append(Paragraph("3.2 Flagship Non-Nested Replication and Complete 20-Locus Untruncated R coloc.abf Audit", st["h2"]))
    story.append(Paragraph(
        "Deduplicating flagship Open Targets GWAS cohorts by distinct publication/consortium confirmed non-FinnGen support across "
        "all seven axes (Supplemental Table S2): <i>ACE</i>→AD (8 distinct non-FinnGen publications), <i>IGF1R</i>→AFib (5), "
        "<i>TNFSF11</i>→hypothyroidism (5), <i>EGFR</i>→AD (2), <i>PCSK9</i>→AAA (2), <i>GHR</i>→AFib (1 non-FinnGen MVP + "
        "2 FinnGen R12), and <i>MME</i>→AD (1 non-FinnGen EADB 2026). To test raw-summary-statistic robustness without SNP "
        "truncation, we ran official R <i>coloc::coloc.abf</i> across 20 FinnGen R12 × GTEx v8 locus–tissue pairs (Table 2; Figure 2).",
        st["body"],
    ))
    story.append(Paragraph(
        "Exactly <b>4 of 20 pairs</b> achieved PP.H4 &gt; 0.80 at the default prior (p12 = 1e-5). Two remained above 0.80 under a "
        "10-fold higher cis-eQTL prior (p2 = 1e-3): <b><i>IGF1R</i>→atrial fibrillation in left ventricle</b> (4,291 SNPs; "
        "PP.H4 = 0.9779, min_p12 = 9.03e-7, H4[p2=1e-3] = 0.8267, BF = 209.8; lead IV <i>rs7166287</i> Wald OR = 0.872 "
        "[0.810–0.938]) and <b><i>ACE</i>→Alzheimer disease in cerebellum</b> (1,512 SNPs; PP.H4 = 0.9742, min_p12 = 1.06e-6, "
        "H4[p2=1e-3] = 0.8597, BF = 101.9; <i>rs4308</i> Wald OR = 0.837 [0.758–0.925]). Two additional pairs passed at default "
        "prior but were prior-dependent below p12 = 1.5–3.7e-6: <i>ACE</i>→AD in tibial nerve (PP.H4 = 0.9641, min_p12 = 1.49e-6; "
        "Wald OR = 0.957 [0.845–1.084], spanning unity) and <i>TNFSF11</i>→autoimmune hypothyroidism in LCL (PP.H4 = 0.9155, "
        "min_p12 = 3.69e-6; <i>rs9533095</i> Wald OR = 0.962 [0.932–0.994]). The remaining <b>16 of 20 pairs</b> were "
        "inconclusive (not refuted, as PP.H3 remained ≤ 0.35 and H0/H1 dominated): <i>IGF1R</i> atrial appendage (PP.H4 = 0.0468, "
        "H1 = 0.622, confirming ventricular specificity), <i>ACE</i> cortex (PP.H4 = 0.4162, H1 = 0.495, N = 205), all four "
        "<i>MME</i> neural tissues (PP.H4 = 0.007–0.009, H0 = 0.55–0.72), both <i>EGFR</i> brain tissues (PP.H4 = 0.007–0.054, "
        "H0 = 0.50–0.70; absent FinnGen R12 AD regional signal), <i>GHR</i> heart/colon mRNA (H1 = 0.61–0.76), <i>PCSK9</i> "
        "liver mRNA (PP.H4 = 0.159), and <i>TNFSF11</i> whole blood/thyroid (0 harmonized SNPs due to low GTEx v8 expression).",
        st["body"],
    ))

    # Table 2: Concise ALL-20 overview (top verified + grouped inconclusive; full 20-row grid in S3)
    t2_h = ["Locus (FinnGen R12 × GTEx v8)", "SNPs", "H0/H1/H3", "PP.H4 (1e-5)", "min_p12 (0.8)", "H4 (p2=1e-3)", "BF", "Coloc-Cond. Lead IV OR [95% CI]"]
    def _c2_row(k, lbl):
        loc = coloc_map[k]
        g0 = loc["prior_grid"][0]
        h0, h1, h2, h3, h4 = g0["PP_H0"], g0["PP_H1"], g0["PP_H2"], g0["PP_H3"], g0["PP_H4"]
        mp = 1e-5 * 4.0 * ((1.0 - h4) / h4)
        hp2 = h4 / (h0 + h1 + 10.0 * h2 + 10.0 * h3 + h4)
        iv = loc["lead_iv"]
        return [lbl, f"{loc['n_snps']:,}", f"{h0:.2f}/{h1:.2f}/{h3:.2f}", f"{h4:.4f}", f"{mp:.2e}", f"{hp2:.4f}", f"{g0['BF_H4_H3']:.1f}",
                f"{iv['rsid']} (F={iv['f_stat']:.1f}): {iv['wald_or']:.3f} [{iv['wald_ci2_lo']:.3f}–{iv['wald_ci2_hi']:.3f}]"]
    t2_r = [
        _c2_row("IGF1R_AFib_LV", "IGF1R → AFib (LV)"),
        _c2_row("ACE_AD_Cerebellum", "ACE → AD (Cerebellum)"),
        _c2_row("ACE_AD_NerveTibial", "ACE → AD (Tibial Nerve)"),
        _c2_row("TNFSF11_AIHT_LCL", "TNFSF11 → AIHT (LCL)"),
        _c2_row("ACE_AD_SkinSuprapubic", "ACE → AD (Skin, inconclusive)"),
        _c2_row("ACE_AD_Cortex", "ACE → AD (Cortex N=205)"),
        _c2_row("PCSK9_AAA_Liver", "PCSK9 → AAA (Liver mRNA)"),
        _c2_row("GHR_AFib_ColonTransverse", "GHR → AFib (Colon mRNA)"),
        _c2_row("EGFR_AD_Cerebellum", "EGFR → AD (Cerebellum, H0)"),
        _c2_row("IGF1R_AFib_Atrial", "IGF1R → AFib (Atrial, H1)"),
        _c2_row("MME_AD_Cortex", "MME → AD (Cortex, H0)"),
    ]
    story.append(Paragraph("<b>Table 2. Untruncated ±500 kb Official R coloc::coloc.abf Summary (Selected Representative Loci; Complete 20-Locus Table in Supplemental Table S3).</b>", st["caption"]))
    story.append(styled_table(t2_h, t2_r, [1.55*inch, 0.42*inch, 0.72*inch, 0.56*inch, 0.64*inch, 0.56*inch, 0.40*inch, 2.25*inch], st, small=True))
    story.append(Spacer(1, 5))

    story.append(KeepTogether([
        scaled_image(FIG_DIR / "fig2_v11_coloc_all20_sensitivity.png", PAGE_W, 3.15 * inch),
        Paragraph(
            "<b>Figure 2. Complete PP.H0–H4 decomposition across all 18 harmonized loci and prior-sensitivity audit.</b> "
            "(A) Full posterior probability breakdown (H0–H4) distinguishing 4 verified loci from 14 H0/H1-dominated inconclusive "
            "loci (2 TNFSF11 tissues had 0 expressed SNPs). (B) Sensitivity of the 4 verified loci to raising cis-eQTL prior "
            "p2 to 1e-3 and tightening shared prior p12 to 1e-6, annotated with colocalization-conditioned Wald ratios.",
            st["caption"],
        ),
    ]))

    # 3.3 FAERS Gates 5 & 6
    story.append(Paragraph("3.3 Pharmacovigilance Forensics: Negative-Control Profiles (Gate 5) and Acromegaly Attribution/Cluster Audit (Gate 6)", st["h2"]))
    story.append(Paragraph(
        "Across five active-comparator axes, Gate 5 revealed heterogeneous reporting distortion across all four tested negative "
        "controls (Figure 3A; Supplemental Table S4). In osteoporosis, denosumab versus bisphosphonates showed an apparent "
        "hypothyroidism drop (HCP ROR = 0.11 [0.09–0.14], p = 3.63e-122) tracking depressed osteoarthritis (0.10), cataract "
        "(0.14), and hyperthyroidism (0.18), with milder back-pain depression (0.73). In hyperlipidemia, PCSK9 inhibitors versus "
        "statins/ezetimibe showed depressed aortic aneurysm (HCP ROR = 0.21 [0.12–0.38]) alongside osteoarthritis (0.14), "
        "hypothyroidism (0.16), and cataract (0.32), whereas back pain—a labeled PCSK9 antibody reaction—was elevated (2.93 "
        "[2.72–3.16]), underscoring why broad multi-control empirical calibration is preferable to single-control checks. In "
        "NSCLC, EGFR TKIs showed elevated dementia (HCP ROR = 4.03 [2.49–6.52]) paired with elevated cataract (2.39 [1.49–3.83]), "
        "consistent with prolonged survival and cranial irradiation confounding (OA 0.66, back pain 0.83).",
        st["body"],
    ))
    story.append(Paragraph(
        "In acromegaly (<i>GHR</i>→AFib), pegvisomant+SSA versus SSA-only initially yielded a 9.05-fold AFib spike "
        "(48/998 vs 36/6,486, p = 2.14e-21; Figure 3B). Gate 6 dissection uncovered two interacting structural features: first, "
        "47/48 combination AFib reports listed the co-administered SSA (predominantly octreotide: 238 mentions vs 1 lanreotide) "
        "as Role-1 rather than pegvisomant; consequently, restricting both arms to SSA-Role-1 magnified the contrast "
        "(<b>ROR = 17.43 [11.11–27.35]</b>, p = 1.81e-31), whereas restricting combination reports to Pegv-Role-1 yielded only "
        "2 events (2/655 vs 34/6,439; ROR = 0.58 [0.14–2.41], p = 0.770—underpowered rather than definitive equivalence). Second, "
        "geographic forensics revealed that <b>44 of 48</b> combination AFib cases originated from <b>Canada</b> (Canada-only "
        "ROR = 9.60 [5.11–18.05], p = 5.66e-15). Excluding Canada attenuated the association to <b>4/617 vs 23/5,517 (ROR = 1.56 "
        "[0.54–4.52], p = 0.342</b>; HCP ROR = 1.48 [0.42–5.24]; SSA-Role-1 ROR = 2.75 [0.82–9.29], p = 0.114). In monotherapy "
        "(Pegv-only vs SSA-only, HCP dedup), AFib was 0.65 [0.22–1.90] (4/981), but all four negative controls were depressed "
        "(0.03–0.22; geometric mean 0.104), placing AFib 6.2× above the diluted NC baseline with wide uncertainty—demonstrating "
        "that FAERS can neither confirm nor rule out a modest pegvisomant AFib risk.",
        st["body"],
    ))

    story.append(KeepTogether([
        scaled_image(FIG_DIR / "fig3_v11_gates5_and_6_complete.png", PAGE_W, 3.2 * inch),
        Paragraph(
            "<b>Figure 3. Complete Gate 5 negative-control profiles and Gate 6 acromegaly attribution/geographic audit.</b> "
            "(A) All tested HCP-only negative controls alongside target outcomes for denosumab, PCSK9i (highlighting labeled back "
            "pain ADR at 2.93), and EGFR TKIs. (B) Acromegaly Pegv+SSA AFib ROR across ALL dedup, SSA-Role-1 complement (17.43), "
            "Canada-only (9.60), Canada-excluded (1.56, p = 0.342), and underpowered Pegv-Role-1 (2 events).",
            st["caption"],
        ),
    ]))

    # 3.4 Heart Failure & Gate 7 Complete Anatomy
    story.append(Paragraph("3.4 Heart-Failure Amyloid-Enzyme Audit and Gate 7 Single-Patient Literature Multiplication", st["h2"]))
    story.append(Paragraph(
        "Streaming 49,307 mutually exclusive heart-failure reports (sacubitril/valsartan N = 34,261; ACEi N = 9,277; ARB N = 5,769) "
        "exposed major structural asymmetries between branded sacubitril (median age 69.0, 44.3% HCP, 94.2% Role-1) and generic "
        "ARBs (age 75.0, 74.4% HCP, 38.3% Role-1). For sacubitril versus ARB, strict dementia reached nominal significance in HCP "
        "dedup (56/14,992 vs 7/4,191; ROR = 2.24 [1.02–4.92], p = 0.046), was non-significant in ALL dedup (1.53 [0.84–2.78]), "
        "Age ≥65 HCP (1.70 [0.74–3.91]), and Mantel–Haenszel adjustment across 40 age×sex×HCP×region×era strata "
        "(<b>OR_MH = 1.76 [0.93–3.35]</b>; broad cognitive OR_MH = 1.28 [0.95–1.72]; Table 3). These wide CIs remain compatible "
        "with neutrality or modest elevation and should be interpreted alongside the neutral 3-year PERSPECTIVE cognitive trial.",
        st["body"],
    ))
    story.append(Paragraph(
        "Stratifying heart-failure ACE inhibitors by BBB permeability initially produced an extreme split: non-CNS ACE inhibitors "
        "(lisinopril, enalapril, benazepril, quinapril) matched ARBs cleanly (ALL dedup ROR = 1.05 [0.46–2.38]; OR_MH = 1.19 "
        "[0.50–2.83]), whereas CNS-penetrating ACE inhibitors (ramipril, perindopril) yielded HCP dedup ROR = 6.71 [2.99–15.07] "
        "(p = 1.01e-07) and Role-1 HCP ROR = 9.45 [2.17–41.18] versus ARB—with all four negative controls null or depleted "
        "(0.25–0.63). Gate 7 case-level forensics unmasked this entire signal (Figure 4): of 39 deduplicated CNS-ACEi strict "
        "dementia reports, 16 carried explicit translated citations to one Polish geriatric case report (<i>Golonko &amp; Bien</i>, "
        "2021) across 11 manufacturer prefixes. Crucially, inspecting the remaining 15 Polish/EU non-literature records and 8 "
        "other-country records revealed <b>16 additional unlabeled copies of the exact same 83-year-old female patient</b> "
        "(<i>age = 83.0, sex = 2, hcp = True</i>, repeating identical <i>companynumb</i> identifiers such as "
        "<i>PL/EU-BAUSCH-BL-2021-036935</i> and <i>EU-SA-SAC20211207000263</i> from December 2021 through August 2026, including "
        "one copy miscoded as Netherlands under <i>PL-GLAXOSMITHKLINE</i>)—totaling <b>32 of 39 cases (82.1%)</b> from a single "
        "patient. On the exact Gate 7 sensitivity ladder (Table 3; Figure 4A), excluding only explicit citations left ROR = 3.81 "
        "[1.62–8.97] because unlabeled copies persisted; excluding Poland + generic EU eliminated the excess completely "
        "(<b>6/3,022 vs 7/3,937; ROR = 1.12 [0.37–3.33], p = 1.00</b>; vs non-CNS ACEi ROR = 1.07 [0.35–3.33], p = 1.00; "
        "<b>OR_MH = 0.92 [0.39–2.19]</b>). Symmetric auditing confirmed zero literature citations or clusters in HF ARB (n = 12) "
        "and non-CNS ACEi (n = 11), and an external hypertension check of ramipril versus ARB (HCP) showed no dementia elevation "
        "(41/22,801 vs 181/63,782; <b>ROR = 0.63 [0.45–0.89]</b>).",
        st["body"],
    ))

    t3_h = ["Contrast / Sensitivity Rung", "Test n/N", "Ctrl n/N", "Crude ROR [95% CI]", "p-value", "MH Adjusted OR / Note"]
    t3_r = [
        ["HF Sacubitril vs ARB — HCP dedup (StrictDem)", "56/14,992", "7/4,191", "2.24 [1.02–4.92]", "0.046", "OR_MH = 1.76 [0.93–3.35] (40 strata)"],
        ["HF Sacubitril vs ARB — Age ≥65 HCP (StrictDem)", "27/6,410", "7/2,820", "1.70 [0.74–3.91]", "0.264", "BroadCog OR_MH = 1.28 [0.95–1.72]"],
        ["HF Non-CNS ACEi vs ARB — HCP dedup", "6/3,329", "7/4,191", "1.08 [0.36–3.21]", "1.000", "OR_MH = 1.19 [0.50–2.83] (clean null)"],
        ["Gate 7 Rung 0: HF CNS-ACEi vs ARB (HCP)", "37/3,334", "7/4,191", "6.71 [2.99–15.07]", "1.01e-07", "32/39 trace to 1 Polish 83F patient"],
        ["Gate 7 Rung 1: Excl. 16 Explicit Lit Refs", "21/3,318", "7/4,191", "3.81 [1.62–8.97]", "1.71e-03", "16 unlabeled 83F copies remain"],
        ["Gate 7 Rung 2: Excl. Poland (PL) Only", "15/3,210", "7/4,142", "2.77 [1.13–6.81]", "0.029", "Generic EU copies remain"],
        ["Gate 7 Rung 3: Excl. PL + Generic EU", "6/3,022", "7/3,937", "1.12 [0.37–3.33]", "1.000", "OR_MH = 0.92 [0.39–2.19] (vs NonCNS 1.07)"],
        ["External HTN: Ramipril vs ARB (HCP)", "41/22,801", "181/63,782", "0.63 [0.45–0.89]", "7.42e-03", "No class/drug hazard outside HF cluster"],
        ["Gate 6: Acro Pegv+SSA vs SSA (SSA-Role-1)", "47/555", "34/6,439", "17.43 [11.11–27.35]", "1.81e-31", "44/48 from Canada (octreotide cluster)"],
        ["Gate 6: Acro Excl. Canada (ALL dedup)", "4/617", "23/5,517", "1.56 [0.54–4.52]", "0.342", "HCP ROR = 1.48 [0.42–5.24]"],
    ]
    story.append(Paragraph("<b>Table 3. Streamed FAERS Forensic Ladder, Mantel–Haenszel Adjusted Estimates, and External Comparator Checks.</b>", st["caption"]))
    story.append(styled_table(t3_h, t3_r, [1.95*inch, 0.68*inch, 0.72*inch, 1.05*inch, 0.62*inch, 2.08*inch], st, small=True))
    story.append(Spacer(1, 5))

    story.append(KeepTogether([
        scaled_image(FIG_DIR / "fig4_v11_gate7_ladder_and_anatomy.png", PAGE_W, 3.0 * inch),
        Paragraph(
            "<b>Figure 4. Gate 7 exclusion sensitivity ladder and single-patient syndication anatomy.</b> "
            "(A) Progressive attenuation of the HF CNS-ACEi dementia ROR from 6.71 (baseline) to 1.12 (excluding PL+EU) and "
            "OR_MH = 0.92, alongside MH-adjusted sacubitril, non-CNS ACEi, and external HTN ramipril checks. (B) Breakdown of "
            "all 39 deduplicated CNS-ACEi dementia cases showing 32/39 (82.1%) originating from one 83-year-old female patient.",
            st["caption"],
        ),
    ]))

    # 4. Discussion & Limitations
    story.append(Paragraph("4. Discussion", st["h1"]))
    story.append(Paragraph(
        "This audit yields two practical lessons for translational genetics and pharmacovigilance. First, empirical positive-control "
        "validation confirms that strict ±500 kb cis-filtering and L2G dominance are not merely cosmetic purges: they triple the "
        "proportion of known approved drug–indication pairs (5.92% → 18.93%) while isolating rejected bystanders at baseline noise "
        "(5.66%). At the same time, our audit highlights biological mechanisms that automated cis-QTL gates alone cannot resolve: "
        "behavioral-trait loci (e.g., <i>CHRNA3/4</i> smoking and <i>ALDH2</i> alcohol metabolism appearing in Tier-2 S1), "
        "apparent directional divergences across shared pathways (e.g., <i>HMGCR</i> flagged for aortic aneurysm safety while "
        "<i>PCSK9</i> is flagged for repurposing despite shared LDL biology), and protein-altering cis-pQTL epitope effects. "
        "All 636 Tier-1 rows and 67 strict peak-L2G-dominant Tier-2 leads should therefore be treated as prioritized, "
        "hypothesis-generating inputs for electronic health record (EHR) target-trial emulation.",
        st["body"],
    ))
    story.append(Paragraph(
        "Second, our symmetric FAERS forensics reveal why uncalibrated 'MR + FAERS' triangulation risks serious clinical "
        "misinformation. Even after applying HCP restriction, age ≥65 stratification, matched Role-1, and four negative controls, "
        "two dramatic cardiovascular/neurological signals collapsed under deeper case-level inspection: a Canadian octreotide "
        "program cluster behind the 9–17× acromegaly AFib spike, and a single published Polish patient multiplied into 32/39 "
        "heart-failure ramipril dementia reports—half of which lacked any populated <i>literaturereference</i> tag. Because "
        "removing explicit literature citations alone still left a 3.81-fold artifact, automated FAERS pipelines should routinely "
        "screen for demographic-plus-<i>companynumb</i> cross-manufacturer syndication and regional concentration before "
        "publishing safety warnings against life-saving cardiovascular therapies.",
        st["body"],
    ))

    story.append(Paragraph("4.1 Limitations", st["h2"]))
    story.append(Paragraph(
        "Key limitations include: (1) European-ancestry dominance across Open Targets and GTEx v8; (2) single-causal-variant "
        "assumptions in <i>coloc::coloc.abf</i> (future multi-signal SuSiE/conditional colocalization and external UKB-PPP/EADB "
        "summary statistics are needed for the 16 inconclusive single-cohort pairs, including <i>MME</i>, <i>EGFR</i>, "
        "<i>GHR</i>, and <i>PCSK9</i>); (3) potential sample overlap between UKB-PPP pQTLs and UKB-containing meta-analyses; "
        "(4) use of four negative controls rather than 30–50 empirically calibrated controls (Schuemie et al.) and potential "
        "non-neutrality of ARBs in dementia; and (5) inherent FAERS limitations including missing indication coding, lack of "
        "prescription denominators, and inability of null or wide-CI FAERS results to refute genetic hypotheses.",
        st["body"],
    ))

    # 5. Ethics, Declarations, Data Availability (medRxiv compliance!)
    story.append(Paragraph("5. Declarations, Ethics, and Data Availability", st["h1"]))
    story.append(Paragraph(
        "<b>Ethics Statement:</b> This study exclusively analyzed publicly available, aggregate genetic summary statistics "
        "(Open Targets Platform, FinnGen R12, GTEx v8/eQTL Catalogue) and fully de-identified public regulatory adverse event "
        "reports (OpenFDA FAERS); institutional review board (IRB) approval and informed consent were not required.<br/>"
        "<b>Funding:</b> This research received no specific grant from any funding agency in the public, commercial, or "
        "not-for-profit sectors.<br/>"
        "<b>Competing Interests:</b> The author declares no competing financial or non-financial interests.<br/>"
        f"<b>Data, Portal &amp; Code Availability:</b> All scripts (<i>v1_01</i>–<i>v1_16</i>), audited manifests, archived FAERS "
        f"extract parameters (April 2026), and the interactive 636-row Open Audited Pan-Drug Atlas portal are publicly available "
        f"at {esc(meta['repo_url'])} and {esc(meta['portal_url'])}.",
        st["body"],
    ))

    # References (fixed uncombined PARADIGM-HF / PERSPECTIVE + proper Polish UTF-8 + Schuemie)
    story.append(Paragraph("References", st["h1"]))
    refs = [
        "1. Ochoa D, Hercules A, Carmona M, et al. The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. <i>Nucleic Acids Res</i>. 2023;51(D1):D1353–D1359.",
        "2. Minikel EV, Painter JL, Dong CC, Nelson MR. Refining the impact of genetic evidence on clinical success. <i>Nature</i>. 2024;629:624–629.",
        "3. Giambartolomei C, Vukcevic D, Schadt EE, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. <i>PLoS Genet</i>. 2014;10(5):e1004383.",
        "4. Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. <i>Nature</i>. 2023;613:508–518.",
        "5. Kerimov N, Hayhurst JD, Peikova K, et al. A compendium of uniformly processed human gene expression and splicing quantitative trait loci. <i>Nat Genet</i>. 2021;53:1290–1299.",
        "6. Bellenguez C, Küçükali F, Jansen IE, et al. New insights into the genetic etiology of Alzheimer's disease and related dementias. <i>Nat Genet</i>. 2022;54:412–436.",
        "7. McMurray JJV, Packer M, Desai AS, et al. Angiotensin–neprilysin inhibition versus enalapril in heart failure (PARADIGM-HF). <i>N Engl J Med</i>. 2014;371:993–1004.",
        "8. McMurray JJV, et al. Effect of sacubitril/valsartan versus valsartan on cognitive function in patients with heart failure (PERSPECTIVE). <i>Eur J Heart Fail</i> / <i>ESC Congress</i>. 2022.",
        "9. Roychowdhury T, Klarin D, Levin MG, et al. Genome-wide association meta-analysis identifies risk loci for abdominal aortic aneurysm and highlights PCSK9 as a therapeutic target. <i>Nat Genet</i>. 2023;55:1831–1842.",
        "10. Verma A, Huffman JE, Rodriguez A, et al. Diversity and scale: Genetic architecture of 2,068 traits in the VA Million Veteran Program. <i>Science</i>. 2024;385:eadj1182.",
        "11. Schuemie MJ, Ryan PB, DuMouchel W, Suchard MA, Madigan D. Interpreting observational studies: why empirical calibration is needed to correct p-values. <i>Stat Med</i>. 2014;33(2):209–218.",
        "12. Golonko J, Bień B. Upadki u starszej osoby z wielochorobowością [Falls in an elderly person with multiple diseases]. <i>Medycyna po Dyplomie</i>. 2021;30(11):98–105.",
    ]
    for rf in refs:
        story.append(Paragraph(rf, st["ref"]))

    doc.build(story, onFirstPage=_on_page, onLaterPages=_on_page)
    return out_pdf, pc["pages"]


def build_supplement_v11(ctx: dict, st: dict) -> tuple[Path, int]:
    meta = ctx["meta"]
    t2_gold = ctx["t2_gold"]
    overlap_df = ctx["overlap_df"]
    coloc_all = ctx["coloc_all20"]["loci"]
    faers8_rows = ctx["faers8"]["results"]
    ram_for = ctx["ram_for"]

    out_pdf = MS_DIR / "Pan_Drug_Atlas_V1.1_Supplement.pdf"
    pc = {"pages": 0}
    def _on_page(canvas, doc):
        pc["pages"] = max(pc["pages"], doc.page)
        make_page_decorator("Althaqafi (2026) | Supplementary Materials — Seven-Gate Pan-Drug Atlas (V1.1)", "Supplementary Materials (V1.1)")(canvas, doc)

    doc = SimpleDocTemplate(
        str(out_pdf), pagesize=letter,
        leftMargin=0.55 * inch, rightMargin=0.55 * inch,
        topMargin=0.70 * inch, bottomMargin=0.70 * inch,
        title="Supplementary Materials — Seven-Gate Pan-Drug Atlas (V1.1)",
        author=meta["author_name"],
    )
    story = []

    story.append(Paragraph("Supplementary Materials: A Seven-Gate Audit of Genetics-Guided Drug Evidence (V1.1)", st["title"]))
    story.append(Paragraph(
        f"{esc(meta['author_name'])} | {esc(meta['affiliation'])} | ORCID: {esc(meta['orcid'])}<br/>"
        f"Portal: {esc(meta['portal_url'])} | Repository: {esc(meta['repo_url'])}",
        st["affil"],
    ))
    story.append(Spacer(1, 5))

    # Table S1: All 80 Tier-2 rows explicitly distinguishing Strict Peak-L2G Dominant (67) vs Mixed-Dominance (13)
    story.append(Paragraph("Supplemental Table S1. Tier-2 Silent-Killer Shortlist (n = 80 Rows; 71 Unique Slot–Gene Pairs; 67 Strict Peak-L2G Dominant + 13 Mixed-Dominance Flagged)", st["h1"]))
    s1_h = ["Slot", "Gene", "Role", "L2G (Top Gene)", "Peak Dom", "H4 (p/e/sc)", "FG/nFG", "Novel Approved Drugs"]
    s1_r = []
    for _, r in t2_gold.iterrows():
        is_strict = str(r["gene_symbol"]) == str(r["top_l2g_gene"])
        role_s = "Repurp" if r["predicted_clinical_role"] == "REPURPOSING_CANDIDATE" else "Safety"
        l2g_s = f"{r['target_l2g']:.2f}" if is_strict else f"{r['target_l2g']:.2f} ({r['top_l2g_gene']}:{r['top_l2g_score']:.2f})"
        dom_s = "Strict" if is_strict else "Mixed*"
        h4_s = f"{r['max_h4']:.2f} ({r['h4_pqtl']:.2f}/{r['h4_eqtl']:.2f}/{r['h4_sceqtl']:.2f})"
        drugs_s = str(r["drugs"])[:62] + ("..." if len(str(r["drugs"])) > 62 else "")
        s1_r.append([str(r["tier2_slot"]), str(r["gene_symbol"]), role_s, l2g_s, dom_s, h4_s, f"{int(r['n_fg'])}/{int(r['n_nonfg'])}", drugs_s])
    story.append(styled_table(s1_h, s1_r, [1.10*inch, 0.52*inch, 0.42*inch, 1.05*inch, 0.48*inch, 0.98*inch, 0.45*inch, 2.40*inch], st, small=True))

    story.append(PageBreak())

    # Table S2: Flagship GWAS Overlap with explicit Publication-Cluster Deduplication Note
    story.append(Paragraph("Supplemental Table S2. Flagship GWAS Cohort-Overlap & Publication-Cluster Independence Audit (v1_11 / v1_15)", st["h1"]))
    s2_h = ["Gene", "Disease", "GWAS Study ID", "Author (Year)", "Cases", "Independence Tier", "Max H4", "Modalities"]
    s2_r = []
    for _, r in overlap_df.iterrows():
        yr = str(r["pub_date"])[:4] if pd.notna(r["pub_date"]) else ""
        s2_r.append([
            str(r["gene_symbol"]), str(r["disease_name"])[:22], str(r["gwas_study_id"]),
            f"{str(r['first_author'])[:14]} ({yr})", f"{int(r['n_cases']):,}",
            str(r["independence_status"]), f"{float(r['max_h4']):.4f}", str(r["qtl_modalities"]),
        ])
    story.append(styled_table(s2_h, s2_r, [0.56*inch, 1.24*inch, 1.15*inch, 1.16*inch, 0.62*inch, 1.28*inch, 0.52*inch, 0.87*inch], st, small=True))

    story.append(PageBreak())

    # Table S3: Complete ALL 20 Untruncated R coloc::coloc.abf Loci (PP.H0–H4, min_p12, H4 at p2=1e-3, BF, IV)
    story.append(Paragraph("Supplemental Table S3. Complete 20-Locus Untruncated ±500 kb Official R coloc::coloc.abf Audit (Full PP.H0–H4, min_p12, and p2 = 1e-3 Sensitivity)", st["h1"]))
    s3_h = ["Locus (GWAS × GTEx)", "SNPs", "H0", "H1", "H2", "H3", "PP.H4", "min_p12(0.8)", "H4(p2=1e-3)", "BF", "Lead IV & Wald OR [95% CI]"]
    s3_r = []
    for loc in coloc_all:
        if loc.get("status") != "OK":
            s3_r.append([f"{loc['locus']} ({loc.get('qtd')})", str(loc.get("n_snps", 0)), "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", str(loc.get("status"))])
            continue
        g0 = loc["prior_grid"][0]
        h0, h1, h2, h3, h4 = g0["PP_H0"], g0["PP_H1"], g0["PP_H2"], g0["PP_H3"], g0["PP_H4"]
        mp = 1e-5 * 4.0 * ((1.0 - h4) / h4) if h4 > 0 else float("inf")
        hp2 = h4 / (h0 + h1 + 10.0 * h2 + 10.0 * h3 + h4)
        iv = loc["lead_iv"]
        s3_r.append([
            f"{loc['locus']} ({loc['qtd']})", f"{loc['n_snps']:,}", f"{h0:.3f}", f"{h1:.3f}", f"{h2:.3f}", f"{h3:.3f}",
            f"{h4:.4f}", f"{mp:.2e}", f"{hp2:.4f}", f"{g0['BF_H4_H3']:.1f}",
            f"{iv['rsid']} (F={iv['f_stat']:.1f}) {iv['wald_or']:.3f} [{iv['wald_ci2_lo']:.3f}–{iv['wald_ci2_hi']:.3f}]",
        ])
    story.append(styled_table(s3_h, s3_r, [1.55*inch, 0.36*inch, 0.36*inch, 0.36*inch, 0.36*inch, 0.36*inch, 0.44*inch, 0.56*inch, 0.54*inch, 0.38*inch, 2.13*inch], st, small=True))

    story.append(Spacer(1, 8))

    # Table S4: Gate 5 Complete HCP Negative-Control Matrix
    story.append(Paragraph("Supplemental Table S4. Gate 5 Complete HCP-Only Active-Comparator Negative-Control Matrix (v1_08)", st["h1"]))
    s4_h = ["Comparison", "Outcome / Neg Control", "Test n/N", "Ctrl n/N", "ROR [95% CI]", "Fisher p"]
    s4_r = [
        [x["comparison"], x["outcome"], f"{x['a']}/{x['n1']:,}", f"{x['c']}/{x['n0']:,}", f"{x['ror']:.2f} [{x['ci_lo']:.2f}–{x['ci_hi']:.2f}]", fmt_p(x["fisher_p"])]
        for x in faers8_rows if x["mode"] == "HCP"
    ]
    story.append(styled_table(s4_h, s4_r, [2.20*inch, 1.50*inch, 0.85*inch, 0.85*inch, 1.25*inch, 0.75*inch], st, small=True))

    story.append(PageBreak())

    # Table S5: Gate 7 Complete 39-Case Forensic Log (annotated with 32/39 single-patient cluster tag!)
    story.append(Paragraph("Supplemental Table S5. Gate 7 Forensic Case-Level Log: All 39 Deduplicated HF CNS-ACEi Strict Dementia Reports (Flagging 16 Explicit Lit + 16 Unlabeled 83F Copies)", st["h1"]))
    s5_h = ["Report ID", "Date", "Ctry", "Cluster Tag", "CompanyNumb", "Verbatim Literature Reference"]
    s5_r = []
    for c in sorted(ram_for["cases"], key=lambda z: (str(z.get("receivedate") or ""), str(z.get("safetyreportid") or ""))):
        lit = str(c.get("literaturereference") or "")
        comp = str(c.get("companynumb") or "")
        ctry = str(c.get("country") or "")
        if "golonko" in lit.lower() or "falls in an elderly person" in lit.lower() or "upadki" in lit.lower():
            tag = "Golonko_Lit"
        elif ctry in ("PL", "EU") or "PL-GLAXO" in comp.upper():
            tag = "Unlabeled_83F"
        else:
            tag = "Independent"
        lit_s = lit[:84] + ("..." if len(lit) > 84 else "") if lit else "—"
        s5_r.append([str(c.get("safetyreportid") or ""), str(c.get("receivedate") or ""), ctry, tag, comp[:22], lit_s])
    story.append(styled_table(s5_h, s5_r, [0.74*inch, 0.60*inch, 0.44*inch, 0.80*inch, 1.42*inch, 3.40*inch], st, small=True))

    doc.build(story, onFirstPage=_on_page, onLaterPages=_on_page)
    return out_pdf, pc["pages"]


def main():
    t0 = time.time()
    ctx = {
        "meta": load_json(CONFIG_DIR / "manuscript_meta.json"),
        "m_uni": load_json(AUDIT_DIR / "v1_01_universe_manifest.json"),
        "m_cis": load_json(AUDIT_DIR / "v1_05_atlas_manifest.json"),
        "m_tri": load_json(AUDIT_DIR / "v1_06_triage_manifest.json"),
        "faers8": load_json(AUDIT_DIR / "v1_08_faers_negctrl_hcp_audit.json"),
        "faers9": load_json(AUDIT_DIR / "v1_09_v4_grade_faers_streaming.json"),
        "coloc_all20": load_json(AUDIT_DIR / "v1_15_untruncated_coloc_all20.json"),
        "t2_gold": pd.read_csv(AUDIT_DIR / "v1_06_tier2_gold_shortlist.csv"),
        "overlap_df": pd.read_csv(AUDIT_DIR / "v1_11_flagship_cohort_overlap_audit.csv"),
        "ram_for": load_json(AUDIT_DIR / "v1_11_ramipril_cluster_forensics.json"),
        "dyn": compute_dynamic_remediation_metrics(),
    }

    build_fig1_v11()
    build_fig2_v11(ctx["coloc_all20"])
    build_fig3_v11(ctx["faers8"], ctx["dyn"])
    build_fig4_v11(ctx["dyn"])

    st = make_styles()
    ms_pdf, ms_p = build_manuscript_v11(ctx, st)
    sup_pdf, sup_p = build_supplement_v11(ctx, st)

    rep_lines = [
        "=" * 84,
        "PAN-DRUG ATLAS V1.1 MEDRXIV RELEASE BUILD REPORT (v1_16)",
        "=" * 84,
        f"Author          : {ctx['meta']['author_name']} ({ctx['meta']['orcid']})",
        f"Affiliation     : {ctx['meta']['affiliation']}",
        f"Portal URL      : {ctx['meta']['portal_url']}",
        f"Main PDF (V1.1) : {ms_pdf} ({ms_p} pages, {ms_pdf.stat().st_size / 1024:.1f} KB)",
        f"Supplement V1.1 : {sup_pdf} ({sup_p} pages, {sup_pdf.stat().st_size / 1024:.1f} KB)",
        f"V1.1 Figures    : fig1_v11..fig4_v11 (all 300 DPI PNG + PDF generated)",
        f"Coloc Loci      : 20 total (4 PP.H4>0.80 default; 2 robust at p2=1e-3; 16 inconclusive/unexpressed)",
        f"Tier-2 S1 Audit : 80 rows (71 unique slot-gene; 67 strict peak-L2G dominant; 13 mixed-dominance flagged)",
        f"Gate 6 Verified : SSA-Role-1 ROR=17.43; Canada-only ROR=9.60; Excl. Canada ROR=1.56 [0.54-4.52] p=0.342",
        f"Gate 7 Verified : 32/39 same 83F patient (16 explicit lit + 16 unlabeled); Excl. PL+EU ROR=1.12 (OR_MH=0.92)",
        f"Declarations    : Ethics/IRB Exemption, Funding, Competing Interests, Snapshot Dates, Split Refs 7&8",
        f"Python/Env      : Python {platform.python_version()}, DuckDB {duckdb.__version__}",
        f"Elapsed         : {time.time() - t0:.1f}s",
    ]
    rep_path = AUDIT_DIR / "v1_16_v11_build_report.txt"
    rep_path.write_text("\n".join(rep_lines) + "\n")
    print("\n".join(rep_lines))
    print(f"\nSaved V1.1 build report to {rep_path}")


if __name__ == "__main__":
    main()
