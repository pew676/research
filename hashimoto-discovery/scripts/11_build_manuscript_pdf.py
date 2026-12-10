import os
import argparse
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_JUSTIFY
from reportlab.lib.utils import ImageReader
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle,
    PageBreak, HRFlowable
)

parser = argparse.ArgumentParser(description="Build medRxiv-ready Manuscript & Checklist PDFs")
parser.add_argument("--author", required=True)
parser.add_argument("--email", required=True)
parser.add_argument("--affiliation", default="College of Medicine, Taif University, Taif, Saudi Arabia")
parser.add_argument("--orcid", default="0009-0003-9706-8481")
parser.add_argument("--repo", required=True)
parser.add_argument("--zenodo", required=True)
args = parser.parse_args()

os.makedirs("manuscript", exist_ok=True)

TITLE = (
    "Triangulated Pharmacogenomic, Single-Cell, and Pharmacovigilance Analysis of "
    "Hashimoto's Thyroiditis Identifies Class-Wide Mineralocorticoid Receptor Antagonist "
    "Hypothyroidism Risk and S1PR4-Targeted Repurposing Rationale for Etrasimod"
)

def make_styles():
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle(
            "TitleCustom", parent=base["Heading1"], fontName="Helvetica-Bold",
            fontSize=15, leading=19, spaceAfter=10, alignment=TA_LEFT, textColor=colors.HexColor("#111111")
        ),
        "meta": ParagraphStyle(
            "Meta", parent=base["Normal"], fontName="Helvetica", fontSize=9.5,
            leading=13.5, spaceAfter=4, textColor=colors.HexColor("#333333")
        ),
        "h1": ParagraphStyle(
            "H1Custom", parent=base["Heading1"], fontName="Helvetica-Bold",
            fontSize=12, leading=15, spaceBefore=14, spaceAfter=5, textColor=colors.HexColor("#163a5f")
        ),
        "h2": ParagraphStyle(
            "H2Custom", parent=base["Heading2"], fontName="Helvetica-Bold",
            fontSize=10.5, leading=13.5, spaceBefore=9, spaceAfter=3, textColor=colors.HexColor("#1f4e78")
        ),
        "body": ParagraphStyle(
            "BodyCustom", parent=base["Normal"], fontName="Helvetica", fontSize=10,
            leading=14.2, spaceAfter=7, alignment=TA_JUSTIFY, textColor=colors.HexColor("#1a1a1a")
        ),
        "caption": ParagraphStyle(
            "Caption", parent=base["Normal"], fontName="Helvetica", fontSize=8.8,
            leading=12, spaceBefore=4, spaceAfter=12, alignment=TA_JUSTIFY, textColor=colors.HexColor("#333333")
        ),
        "ref": ParagraphStyle(
            "Ref", parent=base["Normal"], fontName="Helvetica", fontSize=8.6,
            leading=12, leftIndent=14, firstLineIndent=-14, spaceAfter=4, textColor=colors.HexColor("#222222")
        ),
        "cell": ParagraphStyle("Cell", parent=base["Normal"], fontName="Helvetica", fontSize=8.2, leading=10.5),
        "cell_b": ParagraphStyle("CellB", parent=base["Normal"], fontName="Helvetica-Bold", fontSize=8.2, leading=10.5, textColor=colors.white),
    }

def add_page_number(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 8.5)
    canvas.setFillColor(colors.HexColor("#666666"))
    canvas.drawRightString(letter[0] - 0.8 * inch, 0.5 * inch, f"Page {doc.page}")
    canvas.drawString(0.8 * inch, 0.5 * inch, "Preprint Manuscript — Autoimmune Hypothyroidism Pharmacogenomics & Safety")
    canvas.restoreState()

def scaled_image(path, max_w=6.7*inch, max_h=4.2*inch):
    ir = ImageReader(path)
    iw, ih = ir.getSize()
    scale = min(max_w / iw, max_h / ih)
    return Image(path, width=iw * scale, height=ih * scale)

def styled_table(headers, rows, col_widths, st):
    data = [[Paragraph(h, st["cell_b"]) for h in headers]]
    for r in rows:
        data.append([Paragraph(str(c), st["cell"]) for c in r])
    t = Table(data, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#163a5f")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f4f7fa")]),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cccccc")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 4),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
        ("LEFTPADDING", (0, 0), (-1, -1), 5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 5),
    ]))
    return t

def build_manuscript():
    st = make_styles()
    out_pdf = "manuscript/medRxiv_Submission.pdf"
    doc = SimpleDocTemplate(
        out_pdf, pagesize=letter,
        leftMargin=0.85*inch, rightMargin=0.85*inch,
        topMargin=0.8*inch, bottomMargin=0.8*inch,
        title=TITLE, author=args.author
    )
    story = []

    story.append(Paragraph("ORIGINAL INVESTIGATION — PREPRINT", ParagraphStyle(
        "Tag", fontName="Helvetica-Bold", fontSize=8.5, textColor=colors.HexColor("#8e1c1c"), spaceAfter=6
    )))
    story.append(Paragraph(TITLE, st["title"]))
    story.append(Spacer(1, 6))
    story.append(Paragraph(f"<b>Author:</b> {args.author}<super>1*</super>", st["meta"]))
    story.append(Paragraph(f"<b>Affiliation:</b> <super>1</super>{args.affiliation}", st["meta"]))
    story.append(Paragraph(f"<b>ORCID iD:</b> https://orcid.org/{args.orcid}", st["meta"]))
    story.append(Paragraph(f"<b>Corresponding Author:</b> {args.author} ({args.email})", st["meta"]))
    story.append(Paragraph(f"<b>Code &amp; Reproducibility Archive:</b> {args.repo} | Zenodo DOI: {args.zenodo}", st["meta"]))
    story.append(Spacer(1, 8))
    story.append(HRFlowable(width="100%", thickness=1.0, color=colors.HexColor("#163a5f")))
    story.append(Spacer(1, 10))

    story.append(Paragraph("ABSTRACT", st["h1"]))
    story.append(Paragraph(
        "<b>Background:</b> Hashimoto's thyroiditis (HT) is the leading cause of hypothyroidism globally, yet no "
        "disease-modifying therapies exist to halt autoimmune thyroid destruction, and drug-induced thyroid failure "
        "remains under-recognized for widely prescribed cardiovascular medications.", st["body"]
    ))
    story.append(Paragraph(
        "<b>Methods:</b> We implemented a triangulated multi-modal pipeline integrating Open Targets genetic "
        "prioritization (450 genetically associated HT targets; 100 approved drug-target pairs), FinnGen R12 strict "
        "autoimmune hypothyroidism GWAS (54,752 cases) and biobank replications, GTEx v8 thyroid/blood cis-eQTL "
        "Mendelian randomization (MR) with Bayesian colocalization and multi-SNP LD-clumped sensitivity analyses, "
        "human thyroid single-cell RNA sequencing (GSE184362; 50,666 cells), independent bulk HT tissue replication "
        "(GSE138198; 13 HT vs. 3 normal thyroids), and active-comparator, negative-control-audited FDA FAERS "
        "pharmacovigilance across 21,054,159 reports.", st["body"]
    ))
    story.append(Paragraph(
        "<b>Results:</b> Two clinically actionable axes survived cross-modal validation. First, higher thyroid "
        "mineralocorticoid receptor (<i>NR3C2</i>) expression strongly protected against autoimmune hypothyroidism "
        "(3-SNP LD-clumped IVW OR = 0.802 [95% CI, 0.780–0.825], p = 2.00 × 10<super>−54</super>; Cochran's Q = 0.96, "
        "p = 0.619; MR-Egger intercept p = 0.563; PP.H4 = 0.933). In single-cell HT tissue, <i>NR3C2</i> was "
        "selectively expressed in thyrocytes lacking <i>HSD11B2</i> (3.3%), acutely induced 4.61-fold during active "
        "infiltration (p = 1.04 × 10<super>−35</super>) within stressed <i>HLA-DRA+</i>/<i>FAS+</i> thyrocytes, and "
        "depleted per thyrocyte in chronic established HT (GSE138198 <i>NR3C2/PAX8</i> ratio = 0.55×, p = 5.34 × 10<super>−3</super>). "
        "In hypertension/heart-failure FAERS reports excluding amiodarone, lithium, and checkpoint inhibitors, "
        "healthcare-professional reports confirmed elevated hypothyroidism for both spironolactone (ROR = 2.01 "
        "[1.43–2.82], p = 1.54 × 10<super>−4</super>) and the selective MRA eplerenone (ROR = 3.34 [1.95–5.71], "
        "p = 1.21 × 10<super>−4</super>; elevated in both sexes) versus hydrochlorothiazide/furosemide, whereas all "
        "four negative-control outcomes remained &lt;1.0. Second, the damaging coding variant <i>S1PR4</i> p.Arg243Cys "
        "(rs61731111; SIFT 0.0, PolyPhen 0.965, CADD 23.7) protected against autoimmune hypothyroidism (GCST90837324, "
        "81,718 cases: OR = 0.911, p = 3.0 × 10<super>−11</super>), lowered circulating monocytes (p = 4.8 × 10<super>−18</super>) "
        "and non-albumin globulins (p = 3.7 × 10<super>−16</super>), and marked infiltrating <i>S1PR1+</i>/<i>KLF2+</i>/"
        "<i>GZMB+</i> cytotoxic T cells (2.82×, p = 4.52 × 10<super>−8</super>) and <i>FCN1+</i>/<i>IL1B+</i> inflammatory "
        "monocytes (3.11×, p = 1.96 × 10<super>−13</super>) in HT glands, providing direct mechanistic rationale for "
        "repurposing the oral S1PR1/4/5 modulator etrasimod. Conversely, an apparent protective signal for apremilast "
        "was falsified as non-specific reporting dilution using psoriasis-matched negative controls.", st["body"]
    ))
    story.append(Paragraph(
        "<b>Conclusions:</b> Pharmacological <i>NR3C2</i> antagonism represents an unrecognized, class-wide, on-target "
        "risk factor for hypothyroidism warranting prospective thyroid monitoring in patients initiating spironolactone "
        "or eplerenone, while dual S1PR1/S1PR4 modulation via etrasimod merits early-phase clinical evaluation to halt "
        "autoimmune thyroid infiltration.", st["body"]
    ))
    story.append(Paragraph(
        "<b>Keywords:</b> Hashimoto's thyroiditis; autoimmune hypothyroidism; NR3C2; mineralocorticoid receptor "
        "antagonists; spironolactone; eplerenone; S1PR4; etrasimod; Mendelian randomization; single-cell RNA-seq; pharmacovigilance.",
        st["meta"]
    ))
    story.append(PageBreak())

    story.append(Paragraph("1. INTRODUCTION", st["h1"]))
    story.append(Paragraph(
        "Hashimoto's thyroiditis (HT), or chronic lymphocytic thyroiditis, affects approximately 7.5% of the global "
        "population and is the predominant cause of acquired hypothyroidism in iodine-sufficient regions. Despite "
        "substantial advances in thyroid immunology, clinical management remains purely reactive: progressive "
        "lymphocytic infiltration and follicular cell destruction proceed unchecked until irreversible gland failure "
        "necessitates lifelong levothyroxine replacement. No disease-modifying agents are approved to arrest early "
        "autoimmune thyroid destruction.", st["body"]
    ))
    story.append(Paragraph(
        "Human genetics offers a powerful filter for therapeutic discovery and drug safety prediction, as targets "
        "supported by causal genetic variants exhibit substantially higher clinical trial success and accurately "
        "recapitulate on-target adverse drug reactions. However, standalone Mendelian randomization (MR) analyses "
        "relying on single-dataset lookups are prone to linkage disequilibrium (LD) confounding, horizontal pleiotropy, "
        "and misinterpretation of therapeutic directionality. Similarly, standalone pharmacovigilance mining of "
        "spontaneous adverse event databases frequently produces false signals driven by confounding by indication "
        "or reporting dilution.", st["body"]
    ))
    story.append(Paragraph(
        "To identify high-confidence, translationally actionable drug targets and unrecognized drug safety liabilities "
        "in Hashimoto's thyroiditis, we performed a systematic multi-modal triangulation combining: (i) genome-wide "
        "drug-target screening and multi-SNP cis-eQTL MR with Bayesian colocalization in FinnGen R12 strict autoimmune "
        "hypothyroidism; (ii) cell-type-resolved transcriptomics across 50,666 human thyroid cells with independent "
        "bulk HT replication; and (iii) active-comparator, negative-control-audited pharmacovigilance across more than "
        "21 million FDA Adverse Event Reporting System (FAERS) reports.", st["body"]
    ))

    story.append(Paragraph("2. METHODS", st["h1"]))
    story.append(Paragraph("2.1 Genetic Target Screening and Approved Drug Mapping", st["h2"]))
    story.append(Paragraph(
        "Genetically supported targets for Hashimoto's thyroiditis (MONDO_0007699) were retrieved from the Open Targets "
        "Platform v4 GraphQL API (top 500 associated targets ranked by association score, yielding 450 targets with "
        "genetic association evidence). All clinically approved pharmacological agents targeting these 450 genes were "
        "extracted via the Target.drugAndClinicalCandidates endpoint along with mechanism of action and action type "
        "(100 approved drug-target pairs across 28 unique genes, including 87 small-molecule pairs across 21 genes). "
        "Known antithyroid agents (<i>TPO</i>, <i>DIO1</i> inhibitors), cytotoxic oncology kinase inhibitors "
        "(<i>FLT3</i>, <i>AKT1/2</i>, <i>PRKCQ</i>), systemic glucocorticoids (<i>NR3C1</i>), and narrow-therapeutic-index "
        "cardiac glycosides (<i>ATP1B3</i>) were excluded from repurposing prioritization, while <i>JAK1</i>, <i>TYK2</i>, "
        "and <i>ITK</i> were retained as positive immunological benchmarks.", st["body"]
    ))

    story.append(Paragraph("2.2 Human Thyroid Single-Cell RNA-seq and Bulk Tissue Replication", st["h2"]))
    story.append(Paragraph(
        "To eliminate tumor-cell confounding while capturing the spectrum of lymphocytic thyroiditis, we analyzed all "
        "six non-tumor paratumor human thyroid surgical specimens from GSE184362 (GSM5585103, GSM5585105, GSM5585108, "
        "GSM5585113, GSM5585118, GSM5585120) [1]. Cells with 200–6,000 detected genes and &lt;20% mitochondrial counts "
        "were retained (50,666 QC-passed cells across 33,694 genes), normalized to 10,000 counts per cell, and log1p-"
        "transformed. Canonical lineage marker scoring classified thyrocytes (<i>TG</i>, <i>TPO</i>, <i>TSHR</i>, "
        "<i>PAX8</i>, <i>EPCAM</i>, <i>KRT18</i>), T/NK cells (<i>CD3D/E</i>, <i>CD8A</i>, <i>CD4</i>, <i>IL7R</i>, "
        "<i>NKG7</i>), B/plasma cells (<i>MS4A1</i>, <i>CD79A/B</i>, <i>MZB1</i>, <i>IGHG1</i>, <i>IGKC</i>), "
        "myeloid cells (<i>LYZ</i>, <i>CD68</i>, <i>C1QA</i>, <i>S100A8/9</i>, <i>FCER1G</i>), and endothelial/stromal "
        "cells. To eliminate cell-proportion bias, differential expression between active/severe HT glands and the "
        "low-infiltration control gland (Patient 5; 62.5% thyrocytes, 1.1% B/plasma cells) was computed strictly "
        "within each cell lineage using two-sided Mann-Whitney U tests, followed by intra-lineage comparisons of "
        "target-positive versus target-negative HT cells. Independent bulk tissue replication was performed in "
        "GSE138198 (GPL6244; 13 pure HT glands without carcinoma vs. 3 normal thyroid glands) [2], evaluating both "
        "bulk immune effector expression and thyrocyte-normalized <i>NR3C2/PAX8</i> and <i>NR3C2/TG</i> ratios via "
        "Welch's t-test and Mann-Whitney U tests.", st["body"]
    ))

    story.append(Paragraph("2.3 Two-Sample Cis-eQTL Mendelian Randomization, Colocalization, and PheWAS", st["h2"]))
    story.append(Paragraph(
        "Summary statistics for strict autoimmune hypothyroidism (E4_HYTHY_AI_STRICT; 54,752 cases) were obtained "
        "from FinnGen Release 12 [3]. Significant GTEx v8 cis-eQTLs for Thyroid and Whole Blood were retrieved via "
        "the GTEx Portal v2 API [4] and allele-harmonized against FinnGen R12 within ±500 kb of each target gene. "
        "Screening colocalization posterior probabilities (PP.H4) were computed using Wakefield approximate Bayes "
        "factors (priors p1 = 10<super>−4</super>, p2 = 10<super>−4</super>, p12 = 10<super>−5</super>). For formal "
        "multi-SNP causal validation of <i>NR3C2</i> (and positive control <i>PDE8B</i>), GTEx Thyroid cis-eQTLs "
        "were LD-clumped against 1000 Genomes Phase 3 European reference panels via Ensembl REST API at both "
        "r<super>2</super> &lt; 0.10 and r<super>2</super> &lt; 0.01, and evaluated using multiplicative random-effects "
        "inverse-variance weighted (IVW), weighted median (2,000 bootstrap replicates), MR-Egger regression (intercept "
        "test for directional pleiotropy), Cochran's Q heterogeneity test, instrument F-statistics, and leave-one-out "
        "sensitivity analyses in accordance with STROBE-MR guidelines [7]. Variant pathogenicity for coding SNP "
        "<i>S1PR4</i> rs61731111 was annotated via Ensembl VEP (SIFT, PolyPhen-2, CADD), and independent biobank "
        "replications and phenome-wide associations (PheWAS) were queried via Open Targets credible sets.", st["body"]
    ))

    story.append(Paragraph("2.4 Active-Comparator, Negative-Control FDA FAERS Pharmacovigilance", st["h2"]))
    story.append(Paragraph(
        "Real-world adverse event disproportionality was queried via the live OpenFDA FAERS API encompassing "
        "21,054,159 reports (31,964 hypothyroidism reports) following READUS-PV guidelines [8]. To eliminate "
        "confounding by indication (e.g., polycystic ovary syndrome or acne prescribing for spironolactone) and "
        "co-medication confounding, mineralocorticoid receptor antagonists (spironolactone, eplerenone) were compared "
        "head-to-head against pooled active-comparator diuretics (hydrochlorothiazide and furosemide) strictly within "
        "reports listing hypertension or heart failure indications while explicitly excluding co-exposure to "
        "amiodarone, lithium, pembrolizumab, or nivolumab. Specificity was audited across: (i) sex stratification; "
        "(ii) restriction to healthcare-professional-submitted reports (physician, pharmacist, or other health "
        "professional); and (iii) four negative-control outcomes (hyperthyroidism as a directional thyroid control, "
        "plus osteoarthritis, cataract, and back pain). An analogous psoriasis-indication-matched negative-control "
        "audit was applied to apremilast versus pooled methotrexate, adalimumab, and ustekinumab comparators. "
        "Reporting odds ratios (ROR), 95% confidence intervals, and two-sided Fisher's exact p-values were calculated.",
        st["body"]
    ))

    story.append(Paragraph("3. RESULTS", st["h1"]))

    story.append(Paragraph("3.1 Discovery Axis 1: NR3C2 Protects Thyrocytes and Its Pharmacological Blockade Induces Hypothyroidism", st["h2"]))
    story.append(Paragraph(
        "At chromosome 4q31.23, <i>NR3C2</i> is the sole protein-coding gene within 650 kb of the FinnGen R12 strict "
        "autoimmune hypothyroidism peak (rs10009291; chr4:148,732,727, beta = −0.1372, SE = 0.0108, "
        "p = 3.16 × 10<super>−37</super>; nearest neighboring coding gene <i>ARHGAP10</i> lies 659.9 kb away). "
        "This locus replicates strongly across independent thyroid traits, including circulating TSH levels "
        "(GCST90662868, p = 1.0 × 10<super>−94</super>), thyroid disorders (GCST90475276, p = 5.1 × 10<super>−21</super>), "
        "and thyroid medication use (GCST90475277, p = 3.5 × 10<super>−19</super>).", st["body"]
    ))
    story.append(Paragraph(
        "Contrary to an initial hypothesis that blocking mineralocorticoid receptors might suppress thyroid "
        "inflammation, cis-eQTL MR revealed that <b>higher thyroid <i>NR3C2</i> expression causally protects against "
        "autoimmune hypothyroidism</b> (lead Wald ratio rs34334084 [EUR r<super>2</super> = 0.969 with rs10009291]: "
        "OR = 0.809 [0.78–0.84], p = 5.59 × 10<super>−37</super>; screening colocalization PP.H4 = 0.933; Figure 1A). "
        "LD clumping at r<super>2</super> &lt; 0.01 yielded three independent strong thyroid eQTL instruments "
        "(rs11732089, rs17582815, rs4292311; mean F = 116.6; Table 1). Multi-SNP IVW confirmed a highly robust "
        "protective effect (OR = 0.802 [0.780–0.825], p = 2.00 × 10<super>−54</super>) with zero heterogeneity "
        "(Cochran's Q = 0.96, p = 0.619), concordant weighted median estimates (OR = 0.803 [0.780–0.827], "
        "p = 5.43 × 10<super>−50</super>), no directional pleiotropy (MR-Egger OR = 0.821; intercept = −0.0103, "
        "p = 0.563), and tight leave-one-out stability (OR range 0.786–0.805). By contrast, thyroid benchmark "
        "<i>PDE8B</i> (5 independent instruments) exhibited substantial heterogeneity (Q = 134.84, p = 3.60 × 10<super>−28</super>).",
        st["body"]
    ))
    story.append(Paragraph(
        "Single-cell profiling of 50,666 thyroid paratumor cells (GSE184362) captured a clear histological gradient "
        "from near-normal thyroid (Patient 5: 62.5% thyrocytes, 1.1% B/plasma cells) and active mid-stage infiltration "
        "(Patient 8: 35.5% thyrocytes, 54.4% immune cells) to severe lymphocytic destruction (Patients 1, 2, 3, and 9: "
        "93.3–99.8% immune infiltrate). <i>NR3C2</i> was selectively expressed in thyrocytes (12.4% vs. 1.0–1.9% across "
        "immune lineages) and was acutely upregulated 4.61-fold per thyrocyte in active HT glands versus control "
        "(15.2% vs. 4.0%, p = 1.04 × 10<super>−35</super>). Within HT thyrocytes, <i>NR3C2+</i> cells (n = 838) "
        "maintained intact hormone-synthesis identity (<i>TG</i> 99.2%, <i>TPO</i> 97.5%, <i>TSHR</i> 79.5%) while "
        "exhibiting significant enrichment of autoimmune stress and antigen-presentation markers <i>HLA-DRA</i> "
        "(1.32×, p = 2.72 × 10<super>−4</super>), <i>HLA-DPA1</i> (1.29×, p = 1.02 × 10<super>−3</super>), "
        "<i>CD74</i> (1.16×, p = 6.25 × 10<super>−3</super>), <i>FAS</i> (1.20×, p = 0.025), and <i>BAX</i> "
        "(1.13×, p = 0.014), with near-total absence of the cortisol-inactivating enzyme <i>HSD11B2</i> (3.3%; Figure 1B). "
        "In independent chronic pure HT bulk tissue (GSE138198; 13 HT vs. 3 normal), thyrocyte-normalized "
        "<i>NR3C2/PAX8</i> (0.55×, log2FC = −0.86, Welch p = 5.34 × 10<super>−3</super>) and <i>NR3C2/TG</i> "
        "(0.74×, p = 0.044) were significantly reduced, consistent with compensatory induction during early attack "
        "followed by exhaustion/depletion in chronic destructive disease.", st["body"]
    ))
    story.append(Paragraph(
        "To test whether pharmacological <i>NR3C2</i> blockade reproduces this genetic liability in humans, we audited "
        "FDA FAERS. Positive controls behaved as expected (pembrolizumab ROR = 20.85, amiodarone ROR = 8.92, lithium "
        "ROR = 6.07). Within clean cardiovascular reports (hypertension/heart failure, excluding amiodarone, lithium, "
        "and checkpoint inhibitors), both spironolactone (n = 12,065; 49.7 vs. 30.9 per 10,000; ROR = 1.61 [1.21–2.14], "
        "p = 1.60 × 10<super>−3</super>) and the selective mineralocorticoid receptor antagonist eplerenone (n = 2,008; "
        "94.6 vs. 30.9 per 10,000; ROR = 3.08 [1.93–4.93], p = 3.89 × 10<super>−5</super>) showed markedly increased "
        "hypothyroidism compared with pooled hydrochlorothiazide and furosemide (n = 74,090). Crucially, eplerenone "
        "—which lacks anti-androgen activity and is not prescribed for PCOS or acne—elevated hypothyroidism risk in "
        "both women (ROR = 3.17 [1.29–7.79], p = 0.024) and men (ROR = 2.63 [1.36–5.08], p = 7.83 × 10<super>−3</super>). "
        "Restricting strictly to healthcare-professional reports strengthened both signals (spironolactone ROR = 2.01 "
        "[1.43–2.82], p = 1.54 × 10<super>−4</super>; eplerenone ROR = 3.34 [1.95–5.71], p = 1.21 × 10<super>−4</super>), "
        "while all four negative-control outcomes—including hyperthyroidism—remained below 1.0 (ROR 0.16–0.77; Figure 1C, Table 2).",
        st["body"]
    ))

    story.append(Spacer(1, 4))
    story.append(Paragraph("<b>Table 1. Multi-Modal Genetic Evidence Summary for Discovery Axes 1 (NR3C2) and 2 (S1PR4)</b>", st["caption"]))
    t1_headers = ["Target / Locus", "Analysis / Cohort", "Instrument / Variant", "Effect (OR or Beta)", "95% CI", "P-value", "Sensitivity / QC"]
    t1_rows = [
        ["NR3C2 (4q31.23)", "Thyroid cis-eQTL IVW (FinnGen R12)", "3 SNPs (r2 < 0.01, F=116.6)", "OR = 0.802", "0.780–0.825", "2.00e-54", "Q=0.96 (p=0.619); LOO 0.786–0.805"],
        ["NR3C2 (4q31.23)", "Weighted Median MR (FinnGen R12)", "3 SNPs (r2 < 0.01)", "OR = 0.803", "0.780–0.827", "5.43e-50", "Robust up to 50% invalid IVs"],
        ["NR3C2 (4q31.23)", "MR-Egger / Colocalization", "rs34334084 / 243 eQTLs", "OR = 0.821", "0.772–0.873", "1.01e-01", "Intercept p=0.563; PP.H4 = 0.933"],
        ["S1PR4 (19p13.3)", "Autoimmune Hypothyroid (GCST90837324)", "rs61731111 (p.Arg243Cys)", "OR = 0.911", "0.886–0.936", "3.00e-11", "SIFT=0.0, PolyPhen=0.965, CADD=23.7"],
        ["S1PR4 (19p13.3)", "Strict AIHT (FinnGen R12)", "rs61731111 (T allele)", "OR = 0.915", "0.888–0.943", "9.43e-09", "AF = 0.0546 (54,752 cases)"],
        ["S1PR4 (19p13.3)", "UKB PheWAS: Monocyte % / Globulins", "rs61731111 (T allele)", "Beta = −0.014 / −0.086", "—", "4.8e-18 / 3.7e-16", "No serious infection/cardiac signal"],
    ]
    story.append(styled_table(t1_headers, t1_rows, [0.95*inch, 1.35*inch, 1.15*inch, 0.82*inch, 0.72*inch, 0.65*inch, 1.16*inch], st))
    story.append(Spacer(1, 8))

    fig1_path = "results/figures/Fig1_NR3C2_Safety_Discovery.png"
    if os.path.exists(fig1_path):
        story.append(scaled_image(fig1_path, max_w=6.8*inch, max_h=3.1*inch))
        story.append(Paragraph(
            "<b>Figure 1. Discovery Axis 1: Mineralocorticoid Receptor (<i>NR3C2</i>) Protection and Class-Wide MRA "
            "Hypothyroidism Liability.</b> (A) Colocalization scatter between GTEx v8 Thyroid <i>NR3C2</i> cis-eQTLs "
            "and FinnGen R12 strict autoimmune hypothyroidism (PP.H4 = 0.933; 3-SNP IVW OR = 0.802, p = 2.00 × 10<super>−54</super>). "
            "(B) Differential expression profile of <i>NR3C2+</i> (n = 838) vs. <i>NR3C2−</i> (n = 4,662) HT thyrocytes "
            "in GSE184362 showing enrichment of <i>HLA-DRA</i>/<i>DPA1</i>/<i>FAS</i> alongside near-absent <i>HSD11B2</i> (3.3%). "
            "(C) Clean cardiovascular FDA FAERS active-comparator forest plot (vs. pooled HCTZ + furosemide) demonstrating "
            "selective hypothyroidism elevation for spironolactone and eplerenone across all-CV and HCP-only reports, with "
            "all four negative controls &lt;1.0.", st["caption"]
        ))

    story.append(Paragraph("3.2 Discovery Axis 2: S1PR4 Loss-of-Function Protects Against HT and Defines a Dual S1PR1/4 Infiltration Wave", st["h2"]))
    story.append(Paragraph(
        "The chromosome 19p13.3 autoimmune hypothyroidism protective signal mapped directly to the coding missense "
        "variant rs61731111 in <i>S1PR4</i> (p.Arg243Cys; allele frequency 5.46%), predicted deleterious by SIFT "
        "(score 0.0), probably damaging by PolyPhen-2 (score 0.965), and highly conserved (CADD Phred 23.7). The "
        "damaging T allele consistently protected against strict autoimmune hypothyroidism in FinnGen R12 "
        "(beta = −0.0888, SE = 0.0155, OR = 0.915, p = 9.43 × 10<super>−9</super>), autoimmune hypothyroidism in "
        "GCST90837324 (81,718 cases; OR = 0.911, p = 3.0 × 10<super>−11</super>), and broad hypothyroidism in "
        "GCST90627749 (221,596 cases; OR = 0.908, p = 3.8 × 10<super>−12</super>; Figure 2A). Phenome-wide scanning "
        "in UK Biobank revealed a coherent physiological mechanism: carriers exhibited reduced circulating monocyte "
        "percentage (p = 4.8 × 10<super>−18</super>), lower monocyte count (p = 5.5 × 10<super>−14</super>), and "
        "markedly lower serum non-albumin protein/globulin levels (beta = −0.0856, p = 3.7 × 10<super>−16</super>), "
        "without genome-wide liability for serious infections or bradyarrhythmias.", st["body"]
    ))
    story.append(Paragraph(
        "In human thyroid single-cell data (GSE184362), <i>S1PR4</i> was confined to infiltrating immune compartments "
        "(15.5% T/NK, 15.7% B/plasma, 12.3% myeloid vs. 1.2% thyrocytes) and surged within-lineage 2.82-fold in HT "
        "T/NK cells (p = 4.52 × 10<super>−8</super>) and 3.11-fold in HT myeloid cells (p = 1.96 × 10<super>−13</super>). "
        "Intra-lineage profiling revealed that <i>S1PR4+</i> HT T/NK cells (n = 3,708) specifically represent actively "
        "trafficking cytotoxic effectors co-expressing <i>S1PR1</i> (1.54×, p = 4.77 × 10<super>−17</super>), the "
        "lymphocyte-egress transcription factor <i>KLF2</i> (1.26×, p = 9.35 × 10<super>−37</super>), <i>TCF7</i> "
        "(1.25×, p = 8.45 × 10<super>−18</super>), <i>IL7R</i> (1.16×, p = 8.33 × 10<super>−29</super>), <i>GZMB</i> "
        "(1.23×, p = 3.45 × 10<super>−5</super>), and <i>PRF1</i> (1.22×, p = 1.77 × 10<super>−7</super>), while "
        "being depleted of exhausted/germinal-center markers <i>CXCL13</i> (0.65×), <i>CTLA4</i> (0.82×), and "
        "<i>PDCD1</i> (0.83×; Figure 2B). Simultaneously, <i>S1PR4+</i> HT myeloid cells (n = 115) defined a sharply "
        "enriched <i>FCN1+</i> (2.27×, p = 5.81 × 10<super>−8</super>), <i>IL1B+</i> (1.50×, p = 8.36 × 10<super>−4</super>), "
        "<i>CXCL10+</i> (1.43×, p = 0.019), <i>CD86+</i> (1.30×, p = 7.96 × 10<super>−3</super>) infiltrating "
        "inflammatory monocyte wave depleted of tissue-resident <i>APOE+</i> macrophages (0.43×, p = 9.97 × 10<super>−4</super>; "
        "Figure 2C). Independent bulk HT replication (GSE138198) confirmed directional elevation of <i>S1PR4</i> "
        "(1.47×, p = 0.057) alongside significant upregulation of its coupled effector axis: <i>KLF2</i> (1.66×, "
        "p = 0.048), <i>IL1B</i> (2.01×, p = 5.84 × 10<super>−3</super>), <i>GZMB</i> (1.53×, p = 1.04 × 10<super>−3</super>), "
        "and <i>HLA-DRA</i> (8.97×, p = 6.67 × 10<super>−4</super>). Notably, among approved oral S1P modulators, "
        "etrasimod uniquely engages both <i>S1PR1</i> and <i>S1PR4</i> (along with <i>S1PR5</i>) [5], matching the "
        "exact dual-receptor trafficking axis identified here.", st["body"]
    ))

    fig2_path = "results/figures/Fig2_S1PR4_Etrasimod_Repurposing.png"
    if os.path.exists(fig2_path):
        story.append(scaled_image(fig2_path, max_w=6.8*inch, max_h=3.1*inch))
        story.append(Paragraph(
            "<b>Figure 2. Discovery Axis 2: <i>S1PR4</i> p.Arg243Cys Protection and Single-Cell Rationale for Etrasimod.</b> "
            "(A) Genetic protection of damaging variant rs61731111 (T allele) across autoimmune hypothyroidism GWAS and "
            "UK Biobank monocyte/globulin PheWAS. (B) <i>S1PR4+</i> HT T/NK cells co-express trafficking (<i>S1PR1</i>, "
            "<i>KLF2</i>, <i>TCF7</i>) and cytotoxic (<i>GZMB</i>, <i>PRF1</i>) programs while excluding exhausted markers. "
            "(C) <i>S1PR4+</i> HT myeloid cells mark invading <i>FCN1+</i>/<i>IL1B+</i>/<i>CXCL10+</i> inflammatory monocytes "
            "versus resident <i>APOE+</i> macrophages.", st["caption"]
        ))

    story.append(Paragraph("3.3 Methodological Rigor Check: Falsification of Apremilast Inverse Signal", st["h2"]))
    story.append(Paragraph(
        "Initial unadjusted FAERS screening identified a striking apparent protective signal for the oral PDE4 "
        "inhibitor apremilast (n = 146,435; 3.8 hypothyroidism cases per 10,000; ROR = 0.25, p = 3.70 × 10<super>−41</super>), "
        "which initially appeared consistent with a <i>PDE4A</i> thyroid eQTL peak (chr19:10.43 Mb). However, LD "
        "decomposition demonstrated partial correlation with the adjacent <i>TYK2</i> P1104A locus (rs34536443; "
        "r<super>2</super> = 0.27, D' = 1.00), and our psoriasis-indication-matched negative-control audit decisively "
        "falsified the FAERS signal: compared with pooled methotrexate, adalimumab, and ustekinumab psoriasis reports, "
        "apremilast exhibited equally steep artificial reductions across unrelated negative-control comorbidities—"
        "hypertension (ROR = 0.30, p = 5.94 × 10<super>−92</super>), diabetes (ROR = 0.23, p = 1.31 × 10<super>−97</super>), "
        "and osteoarthritis (ROR = 0.10, p = 4.06 × 10<super>−120</super>)—matching hypothyroidism (ROR = 0.18; Figure 3). "
        "This confirms non-specific reporting dilution from high-volume mild gastrointestinal consumer reports and "
        "highlights why negative-control falsification is mandatory before proposing repurposing candidates from FAERS.",
        st["body"]
    ))

    story.append(Paragraph("<b>Table 2. Clean Cardiovascular Active-Comparator FDA FAERS Audit (vs. Pooled HCTZ + Furosemide; Excl. Amiodarone/Lithium/ICIs)</b>", st["caption"]))
    t2_headers = ["Drug (MRA Class)", "Outcome / Stratum", "Drug Rate (/10k)", "Control Rate (/10k)", "ROR", "95% CI", "Fisher P"]
    t2_rows = [
        ["Spironolactone (Non-selective)", "Hypothyroidism (HCP-Only)", "59.8", "29.9", "2.01", "1.43–2.82", "1.54e-04"],
        ["Spironolactone (Non-selective)", "Hypothyroidism (All CV / Female)", "49.7 / 64.9", "30.9 / 34.8", "1.61 / 1.87", "1.21–2.14 / 1.30–2.68", "1.60e-03 / 1.41e-03"],
        ["Spironolactone (Non-selective)", "Neg. Controls (Hyperthy / OA / Cat / Back)", "11.6–128.5", "17.8–167.6", "0.65–0.77", "All < 1.0", "No elevation"],
        ["Eplerenone (Selective MRA)", "Hypothyroidism (HCP-Only)", "99.1", "29.9", "3.34", "1.95–5.71", "1.21e-04"],
        ["Eplerenone (Selective MRA)", "Hypothyroidism (All CV / Male / Female)", "94.6 / 69.7 / 109.6", "30.9 / 26.6 / 34.8", "3.08 / 2.63 / 3.17", "1.93–4.93", "3.89e-05"],
        ["Eplerenone (Selective MRA)", "Neg. Controls (Hyperthy / OA / Cat / Back)", "5.0–124.5", "17.8–167.6", "0.16–0.74", "All < 1.0", "No elevation"],
    ]
    story.append(styled_table(t2_headers, t2_rows, [1.35*inch, 1.55*inch, 0.85*inch, 0.85*inch, 0.65*inch, 0.90*inch, 0.65*inch], st))
    story.append(Spacer(1, 6))

    fig3_path = "results/figures/Fig3_Apremilast_Falsification_Control.png"
    if os.path.exists(fig3_path):
        story.append(scaled_image(fig3_path, max_w=4.8*inch, max_h=2.7*inch))
        story.append(Paragraph(
            "<b>Figure 3. Negative-Control Falsification of Apremilast.</b> Inside psoriasis-matched FAERS reports, "
            "apremilast displays uniform apparent ROR reductions across unrelated negative-control outcomes "
            "(hypertension, diabetes, osteoarthritis), proving non-specific reporting dilution rather than thyroid protection.",
            st["caption"]
        ))

    story.append(Paragraph("4. DISCUSSION", st["h1"]))
    story.append(Paragraph(
        "Our multi-modal triangulation uncovers two immediately actionable insights for Hashimoto's thyroiditis. "
        "First, mineralocorticoid receptor antagonism carries an unrecognized, class-wide, on-target hypothyroidism "
        "liability. A prior prospective pilot study by Krysiak et al. (2020) observed that 6 months of spironolactone "
        "increased thyroid peroxidase and thyroglobulin antibodies and reduced thyroid secretory capacity (SPINA-GT) "
        "in euthyroid men with Hashimoto's thyroiditis, attributing the phenomenon to spironolactone's anti-androgen "
        "properties [6]. Our study fundamentally revises that mechanistic interpretation: (i) <i>NR3C2</i> is the sole "
        "coding causal gene at 4q31.23 with zero pleiotropy across 3 independent thyroid eQTLs (OR = 0.802, "
        "p = 2.00 × 10<super>−54</super>); (ii) attacked HT thyrocytes express <i>NR3C2</i> without <i>HSD11B2</i>, "
        "implying that thyrocyte MR functions as a high-affinity endogenous cortisol receptor buffering autoimmune "
        "follicular stress; and (iii) eplerenone—a selective MRA completely devoid of anti-androgen activity—confers "
        "an even stronger 3.34-fold hypothyroidism signal across both men and women. Neither spironolactone nor "
        "eplerenone prescribing labels currently warn clinicians regarding hypothyroidism. Prospective EHR cohort "
        "studies and routine baseline plus 6-month TSH surveillance should be evaluated for patients starting MRAs, "
        "particularly women and individuals with positive TPO antibodies.", st["body"]
    ))
    story.append(Paragraph(
        "Second, <i>S1PR4</i> p.Arg243Cys provides human genetic proof-of-concept that attenuating S1PR4 signaling "
        "safely protects against autoimmune hypothyroidism by curbing monocyte mobilization and humoral globulin "
        "burden. Because infiltrating HT T cells co-express <i>S1PR1</i> and <i>S1PR4</i> alongside <i>KLF2</i>/"
        "<i>GZMB</i> while invading HT monocytes express <i>S1PR4</i>/<i>FCN1</i>/<i>IL1B</i>, etrasimod (an FDA-"
        "approved once-daily oral S1PR1/4/5 modulator with favorable Phase 3 safety in ulcerative colitis [5]) is "
        "uniquely positioned among S1P modulators—unlike ozanimod and siponimod, which lack S1PR4 engagement—for "
        "early-phase proof-of-concept biomarker trials in newly diagnosed euthyroid Hashimoto's thyroiditis.", st["body"]
    ))
    story.append(Paragraph(
        "<b>Limitations:</b> First, GSE184362 paratumor specimens were collected adjacent to papillary thyroid carcinoma "
        "and included a single low-infiltration control donor, motivating our independent bulk replication in pure HT "
        "glands (GSE138198); larger dedicated pure-HT single-cell cohorts will further refine longitudinal <i>NR3C2</i> "
        "kinetics. Second, FAERS is subject to spontaneous reporting biases and cannot estimate absolute incidence; "
        "although active-comparator restriction, HCP filtering, and four negative controls strongly mitigate bias, "
        "electronic health record target-trial emulation is warranted to quantify absolute hypothyroidism incidence "
        "rates on spironolactone, eplerenone, and finerenone (which had insufficient FAERS exposure for inference). "
        "Third, genetic MR reflects lifelong modulation and requires prospective clinical trials to establish optimal "
        "dosing and disease-stage windows for etrasimod.", st["body"]
    ))

    story.append(Paragraph("5. DECLARATIONS", st["h1"]))
    story.append(Paragraph(
        "<b>Ethics Statement:</b> All analyses exclusively utilized publicly available, de-identified summary-level "
        "genetic statistics, anonymized public gene expression repositories, and de-identified FDA adverse event "
        "records. No individual-level identifiable patient data were accessed; therefore, institutional review board "
        "approval and informed consent were not required.", st["body"]
    ))
    story.append(Paragraph(
        f"<b>Data and Code Availability:</b> All source datasets are publicly accessible: FinnGen R12 "
        f"(E4_HYTHY_AI_STRICT), GTEx v8 Portal, Open Targets Platform v4, NCBI GEO (GSE184362, GSE138198), and "
        f"OpenFDA FAERS. All reproducible analysis scripts and summary tables are archived at {args.repo} "
        f"(Zenodo DOI: {args.zenodo}).", st["body"]
    ))
    story.append(Paragraph("<b>Funding:</b> The author received no specific external funding for this work.", st["body"]))
    story.append(Paragraph("<b>Competing Interests:</b> The author declares no competing financial or non-financial interests.", st["body"]))
    story.append(Paragraph(
        "<b>AI Tool Disclosure:</b> Large language model assistance was used to support bioinformatics script "
        "drafting and manuscript language editing; all study hypotheses, code execution, statistical verification, "
        "biological interpretation, and final content were independently executed and verified by the author, who "
        "takes full responsibility for the integrity of the work.", st["body"]
    ))

    story.append(Paragraph("REFERENCES", st["h1"]))
    refs = [
        "1. Pu W, Shi X, Yu P, et al. Single-cell transcriptomic analysis of the tumor ecosystems underlying initiation and progression of papillary thyroid carcinoma. <i>Nat Commun</i>. 2021;12(1):6058. (GEO: GSE184362).",
        "2. Subhi O, Schulten HJ, Bagatian N, et al. Genetic relationship between Hashimoto's thyroiditis and papillary thyroid carcinoma with coexisting Hashimoto's thyroiditis. <i>PLoS ONE</i>. 2020;15(6):e0234566. (GEO: GSE138198).",
        "3. Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. <i>Nature</i>. 2023;613(7944):508–518. (FinnGen Release 12: E4_HYTHY_AI_STRICT).",
        "4. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. <i>Science</i>. 2020;369(6509):1318–1330.",
        "5. Sandborn WJ, Vermeire S, Peyrin-Biroulet L, et al. Etrasimod as induction and maintenance therapy for ulcerative colitis (ELEVATE): two randomised, double-blind, placebo-controlled, phase 3 studies. <i>Lancet</i>. 2023;401(10383):1159–1171.",
        "6. Krysiak R, Kowalcze K, Okopień B. The effect of spironolactone on thyroid autoimmunity in euthyroid men with Hashimoto's thyroiditis. <i>J Clin Pharm Ther</i>. 2020;45(1):152–159.",
        "7. Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the Reporting of Observational Studies in Epidemiology Using Mendelian Randomization: The STROBE-MR Statement. <i>JAMA</i>. 2021;326(16):1614–1621.",
        "8. Fusaroli M, Salvo F, Begaud B, et al. The Reporting of a Disproportionality Analysis for Drug Safety Signal Detection Using Individual Case Safety Reports in PharmacoVigilance (READUS-PV). <i>Drug Saf</i>. 2024;47:575–584.",
    ]
    for r in refs:
        story.append(Paragraph(r, st["ref"]))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"BUILT MANUSCRIPT PDF -> {out_pdf}")

def build_checklists():
    st = make_styles()
    out_pdf = "manuscript/Supplemental_Checklists_STROBE_MR_READUS_PV.pdf"
    doc = SimpleDocTemplate(
        out_pdf, pagesize=letter,
        leftMargin=0.8*inch, rightMargin=0.8*inch,
        topMargin=0.8*inch, bottomMargin=0.8*inch
    )
    story = []
    story.append(Paragraph("SUPPLEMENTAL MATERIAL: STROBE-MR &amp; READUS-PV REPORTING CHECKLISTS", st["title"]))
    story.append(Paragraph(f"<b>Manuscript:</b> {TITLE}", st["meta"]))
    story.append(Paragraph(f"<b>Author:</b> {args.author} (ORCID: {args.orcid})", st["meta"]))
    story.append(Spacer(1, 8))

    story.append(Paragraph("Part A: STROBE-MR Checklist (Genetic Epidemiology &amp; Drug-Target MR)", st["h1"]))
    strobe_rows = [
        ["Title & Abstract", "Clearly specifies Mendelian randomization, exposures (cis-eQTL / coding variant), and autoimmune hypothyroidism outcome.", "Title Page & Abstract"],
        ["Background / Rationale", "States clinical gap in Hashimoto's thyroiditis and rationale for genetic triangulation.", "Section 1"],
        ["Study Design & Data Sources", "Details FinnGen R12 (E4_HYTHY_AI_STRICT; 54,752 cases), GTEx v8 Thyroid/Whole Blood, and Open Targets/UKB cohorts.", "Section 2.1, 2.3"],
        ["Instrument Selection & Assumptions", "Cis-window ±500 kb; EUR LD clumping at r2 < 0.10 and r2 < 0.01; F-statistics reported (NR3C2 mean F = 116.6).", "Section 2.3, Table 1"],
        ["Statistical Methods & Sensitivity", "IVW (MRE), Weighted Median, MR-Egger intercept, Cochran's Q, leave-one-out, and Wakefield ABF colocalization (PP.H4).", "Section 2.3, 3.1"],
        ["Triangulation & Limitations", "Triangulated with scRNA-seq (GSE184362), bulk tissue (GSE138198), and FAERS; discusses lifelong vs. drug effects.", "Section 3.1–3.2, 4"],
        ["Data/Code & Conflicts", "Public accession IDs, GitHub/Zenodo DOI, funding, and conflict declarations provided.", "Section 5"],
    ]
    story.append(styled_table(["STROBE-MR Domain", "Compliance Details", "Location"], strobe_rows, [1.5*inch, 4.1*inch, 1.2*inch], st))
    story.append(Spacer(1, 14))

    story.append(Paragraph("Part B: READUS-PV Checklist (FDA FAERS Disproportionality Analysis)", st["h1"]))
    readus_rows = [
        ["Database & Scope", "Live OpenFDA FAERS API; 21,054,159 total reports and 31,964 hypothyroidism reports queried.", "Section 2.4"],
        ["Case & Drug Definitions", "Exact MedDRA Preferred Terms (HYPOTHYROIDISM; negative controls); exact OpenFDA generic_name matching.", "Section 2.4"],
        ["Confounding Mitigation", "Indication-matched active comparators (HTN/HF: MRAs vs. HCTZ+Furo; Psoriasis: Apremilast vs. MTX/biologics) + toxicant exclusion.", "Section 2.4, 3.1, 3.3"],
        ["Reporter & Sex Stratification", "Healthcare-professional-only (qualification 1–3) and female/male stratified analyses reported.", "Section 2.4, Table 2"],
        ["Negative & Positive Controls", "Positive controls (amiodarone, lithium, pembrolizumab) and 4 negative controls; falsified apremilast GI dilution.", "Section 3.1, 3.3, Fig 1C & 3"],
        ["Interpretation & Limitations", "Explicitly notes FAERS cannot establish incidence rates and recommends prospective EHR target-trial emulation.", "Section 4"],
    ]
    story.append(styled_table(["READUS-PV Domain", "Compliance Details", "Location"], readus_rows, [1.5*inch, 4.1*inch, 1.2*inch], st))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    print(f"BUILT CHECKLISTS PDF -> {out_pdf}")

if __name__ == "__main__":
    build_manuscript()
    build_checklists()
