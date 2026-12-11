import os
import argparse
import matplotlib
from PIL import Image as PILImage
from pypdf import PdfReader
from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import TA_LEFT, TA_JUSTIFY
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image,
    KeepTogether, HRFlowable
)

parser = argparse.ArgumentParser()
parser.add_argument(
    "--mode", choices=["new", "v2"], default="new",
    help="'new' removes all VERSION 2 / (V2) labels; 'v2' keeps VERSION 2 labels."
)
parser.add_argument(
    "--zenodo-doi", default="10.5281/zenodo.25052777",
    help="Zenodo concept DOI or updated version DOI."
)
args = parser.parse_args()
IS_V2 = (args.mode == "v2")
ZENODO_DOI = args.zenodo_doi

os.makedirs("manuscript", exist_ok=True)

ttf_dir = os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data", "fonts", "ttf")
pdfmetrics.registerFont(TTFont("DV", os.path.join(ttf_dir, "DejaVuSans.ttf")))
pdfmetrics.registerFont(TTFont("DV-Bold", os.path.join(ttf_dir, "DejaVuSans-Bold.ttf")))
pdfmetrics.registerFont(TTFont("DV-Italic", os.path.join(ttf_dir, "DejaVuSans-Oblique.ttf")))
pdfmetrics.registerFont(TTFont("DV-BI", os.path.join(ttf_dir, "DejaVuSans-BoldOblique.ttf")))
pdfmetrics.registerFontFamily("DV", normal="DV", bold="DV-Bold", italic="DV-Italic", boldItalic="DV-BI")

NAVY = colors.HexColor("#1B365D")
SLATE = colors.HexColor("#4A5568")
LIGHT_BG = colors.HexColor("#F4F7FA")
BORDER = colors.HexColor("#CBD5E0")

S_TAG = ParagraphStyle("Tag", fontName="DV-Bold", fontSize=8.3, textColor=NAVY, spaceAfter=3)
S_TITLE = ParagraphStyle("Title", fontName="DV-Bold", fontSize=13.2, leading=16.8, textColor=colors.black, spaceAfter=5.5)
S_META = ParagraphStyle("Meta", fontName="DV", fontSize=8.35, leading=11.4, textColor=SLATE, spaceAfter=2.0)
S_H1 = ParagraphStyle("H1", fontName="DV-Bold", fontSize=10.4, leading=13.2, textColor=NAVY, spaceBefore=9, spaceAfter=3.5, keepWithNext=True)
S_H2 = ParagraphStyle("H2", fontName="DV-Bold", fontSize=9.2, leading=12.1, textColor=colors.HexColor("#2C3E50"), spaceBefore=6.5, spaceAfter=2.2, keepWithNext=True)
S_BODY = ParagraphStyle("Body", fontName="DV", fontSize=8.75, leading=11.9, alignment=TA_JUSTIFY, spaceAfter=3.8)
S_CAP = ParagraphStyle("Cap", fontName="DV", fontSize=7.85, leading=10.4, alignment=TA_JUSTIFY, textColor=colors.HexColor("#2D3748"), spaceBefore=3.0, spaceAfter=7.0)
S_TCAP = ParagraphStyle("TCap", fontName="DV-Bold", fontSize=8.45, leading=11.0, textColor=NAVY, spaceBefore=6.0, spaceAfter=2.8, keepWithNext=True)
S_REF = ParagraphStyle("Ref", fontName="DV", fontSize=7.55, leading=9.9, leftIndent=14, firstLineIndent=-14, spaceAfter=2.0)
S_CELL = ParagraphStyle("Cell", fontName="DV", fontSize=7.2, leading=9.2, alignment=TA_LEFT)
S_CELL_B = ParagraphStyle("CellB", fontName="DV-Bold", fontSize=7.3, leading=9.2, textColor=colors.white, alignment=TA_LEFT)

def footer(running_title):
    def _draw(canvas, doc):
        canvas.saveState()
        canvas.setFont("DV", 7.3)
        canvas.setFillColor(SLATE)
        canvas.drawString(0.70 * inch, 0.40 * inch, running_title)
        canvas.drawRightString(letter[0] - 0.70 * inch, 0.40 * inch, f"Page {doc.page}")
        canvas.restoreState()
    return _draw

def make_table(headers, rows, widths):
    data = [[Paragraph(h, S_CELL_B) for h in headers]] + [[Paragraph(str(c), S_CELL) for c in r] for r in rows]
    t = Table(data, colWidths=widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), NAVY),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, LIGHT_BG]),
        ("GRID", (0, 0), (-1, -1), 0.4, BORDER),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 3.2),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.2),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.4),
    ]))
    return t

def scaled_img(path, max_w=7.08 * inch):
    with PILImage.open(path) as im:
        w, h = im.size
    return Image(path, width=max_w, height=max_w * (h / w))

# Mode-specific labels & paths
TAG_LABEL = "ORIGINAL INVESTIGATION — PREPRINT (VERSION 2)" if IS_V2 else "ORIGINAL INVESTIGATION — PREPRINT"
MAIN_FOOTER = (
    "Preprint Manuscript (V2) — Autoimmune Hypothyroidism Pharmacogenomics & Safety"
    if IS_V2 else
    "Preprint Manuscript — Autoimmune Hypothyroidism Pharmacogenomics & Safety"
)
SUPP_TITLE = (
    "SUPPLEMENTAL MATERIAL: STROBE-MR &amp; READUS-PV REPORTING CHECKLISTS (VERSION 2)"
    if IS_V2 else
    "SUPPLEMENTAL MATERIAL: STROBE-MR &amp; READUS-PV REPORTING CHECKLISTS"
)
SUPP_FOOTER = (
    "Supplemental Material (V2) — STROBE-MR & READUS-PV Checklists"
    if IS_V2 else
    "Supplemental Material — STROBE-MR & READUS-PV Checklists"
)
SUPP_COL_HDR = "Compliance Details (Version 2)" if IS_V2 else "Compliance Details"
SCRIPTS_PHRASE = "All V2 analysis scripts" if IS_V2 else "All analysis scripts"

main_pdf = (
    "manuscript/Hashimoto_Pharmacogenomics_V2_Manuscript.pdf"
    if IS_V2 else
    "manuscript/Hashimoto_Pharmacogenomics_Manuscript.pdf"
)
supp_pdf = (
    "manuscript/Supplemental_Checklists_STROBE_MR_READUS_PV_V2.pdf"
    if IS_V2 else
    "manuscript/Supplemental_Checklists_STROBE_MR_READUS_PV.pdf"
)

# ==============================================================================
# 1. MAIN MANUSCRIPT PDF
# ==============================================================================
doc = SimpleDocTemplate(
    main_pdf, pagesize=letter,
    leftMargin=0.70 * inch, rightMargin=0.70 * inch,
    topMargin=0.56 * inch, bottomMargin=0.54 * inch,
)
S = []
S.append(Paragraph(TAG_LABEL, S_TAG))
S.append(Paragraph(
    "Thyroid-Specific <i>NR3C2</i> Colocalization, Fine-Mapped <i>S1PR4</i> p.Arg243Cys Variation, "
    "Adjusted Single-Cell Immune Co-Expression, and Active-Comparator Pharmacovigilance in Autoimmune Hypothyroidism",
    S_TITLE
))
S.append(Paragraph("<b>Author:</b> Samer Althaqafi<sup>1*</sup> &nbsp;|&nbsp; <b>Affiliation:</b> <sup>1</sup>College of Medicine, Taif University, Taif, Saudi Arabia", S_META))
S.append(Paragraph("<b>ORCID iD:</b> https://orcid.org/0009-0003-9706-8481 &nbsp;|&nbsp; <b>Email:</b> sameralthaqafi@hotmail.com", S_META))
S.append(Paragraph(f"<b>Code &amp; Archive:</b> https://github.com/pew676/research &nbsp;|&nbsp; <b>Zenodo DOI:</b> {ZENODO_DOI}", S_META))
S.append(HRFlowable(width="100%", thickness=0.8, color=NAVY, spaceBefore=3, spaceAfter=6))

S.append(Paragraph("ABSTRACT", S_H1))
S.append(Paragraph(
    "<b>Background:</b> Hashimoto's thyroiditis (HT) is the leading cause of acquired hypothyroidism globally, yet no "
    "disease-modifying therapies exist to halt autoimmune thyroid destruction, and putative thyroid safety liabilities of "
    "cardiovascular mineralocorticoid receptor antagonists (MRAs) remain uncertain.", S_BODY
))
S.append(Paragraph(
    "<b>Methods:</b> We implemented a multi-stage audited pipeline integrating Open Targets v4 target mapping "
    "(450 genetically supported HT targets; 100 approved drug–target pairs), FinnGen Release 12 strict autoimmune hypothyroidism "
    "(<i>E4_HYTHY_AI_STRICT</i>; 54,752 cases, 362,639 controls) and cross-disease endpoints (Graves' disease, autoimmune, and "
    "cardiovascular traits), complete untruncated ±500 kb GTEx v8 Thyroid cis-eQTLs (<i>QTD000341</i>; N = 574) with official "
    "R <i>coloc.abf</i>, SuSiE fine-mapping, 49-tissue GTEx <i>dyneqtl</i> specificity, and single-instrument cis-Mendelian "
    "randomization (cis-MR) with Steiger testing, gnomAD v4 multi-ancestry frequencies, UniProt/AlphaMissense structural "
    "annotation, UMI- and donor-adjusted thyroid single-cell co-expression (<i>GSE184362</i>; 50,666 cells), R <i>limma</i> "
    "bulk transcriptomics (<i>GSE138198</i>, <i>GSE29315</i>), and mutually exclusive, indication-stratified FDA FAERS "
    "pharmacovigilance across 21,054,159 reports.", S_BODY
))
S.append(Paragraph(
    "<b>Results:</b> Two genetically anchored axes survived verification. First, at 4q31.23, untruncated colocalization across "
    "3,365 harmonized SNPs confirmed a shared causal signal between GTEx v8 Thyroid <i>NR3C2</i> expression and strict "
    "autoimmune hypothyroidism (PP.H4 = 0.935 at p<sub>12</sub> = 10<sup>−5</sup>; PP.H4 = 0.592 at p<sub>12</sub> = 10<sup>−6</sup>). "
    "SuSiE and 1000G EUR clumping (r<sup>2</sup> &lt; 0.01) identified a single independent thyroid cis-eQTL signal (L1, 11 SNPs) "
    "led by rs28435578 (F = 101.7; Wald OR = 0.776 per SD higher <i>NR3C2</i>; second-order 95% CI, 0.728–0.826; "
    "p = 2.86 × 10<sup>−15</sup>; Steiger p = 1.16 × 10<sup>−19</sup>). Remarkably, rs28435578 regulated <i>NR3C2</i> exclusively "
    "in Thyroid across all 49 GTEx v8 tissues (1/49 Bonferroni-significant: NES = +0.641, p = 1.21 × 10<sup>−61</sup> vs. "
    "kidney cortex p = 0.107, heart p = 0.193, pituitary p = 0.971), was common across global ancestries (gnomAD v4 AF 6.3%–38.4%, "
    "including 22.6% Middle Eastern), and was strictly null in Graves' disease (OR = 0.984, p = 0.654) and hypertension (p = 0.624). "
    "Bulk GTEx confirmed robust thyroid <i>HSD11B2</i> expression (22.90 TPM vs. <i>NR3C2</i> 19.31 TPM), and UMI/donor-adjusted "
    "single-cell regression showed no specific HLA-II/apoptosis enrichment in <i>NR3C2</i>+ thyrocytes. In mutually exclusive FAERS "
    "cohorts, hypothyroidism disproportionality was null in isolated hypertension (spironolactone ROR = 1.44 [0.87–2.38], p = 0.149; "
    "eplerenone ROR = 0.64, p = 1.00) and elevated only in heart failure (spironolactone monotherapy ROR = 2.41 [1.39–4.19], "
    "p = 4.19 × 10<sup>−3</sup>, female ROR = 3.64, male ROR = 1.30; eplerenone + loop ROR = 4.62 [2.45–8.71], "
    "p = 4.69 × 10<sup>−5</sup>), alongside HCP negative-control inflation and 60% concomitant-role attribution across pooled "
    "cardiovascular spironolactone hypothyroidism reports. Second, at 19p13.3, the coding variant <i>S1PR4</i> p.Arg243Cys "
    "(rs61731111; Intracellular Loop 3, aa 228–252; founder-enriched in Finnish 5.90% and Ashkenazi Jewish 3.33% exomes) did not "
    "colocalize via bulk thyroid eQTL (PP.H4 = 0.025) but fine-mapped with PIP = 0.999–1.000 across autoimmune hypothyroidism "
    "(OR = 0.911, p = 3.0 × 10<sup>−11</sup>), broad hypothyroidism (OR = 0.908, p = 3.8 × 10<sup>−12</sup>), and UK Biobank "
    "leukocyte/globulin traits, while also protecting against Graves' disease (OR = 0.860, p = 4.65 × 10<sup>−3</sup>) yet "
    "trending nominally toward risk in ulcerative colitis (OR = 1.092, p = 0.0178). After UMI and donor adjustment in "
    "<i>GSE184362</i>, <i>S1PR4</i>+ thyroid T/NK cells co-expressed <i>KLF2</i>/<i>GZMB</i>/<i>PRF1</i>/<i>S1PR1</i>/<i>IL7R</i>/<i>SELL</i> "
    "(depleting <i>CXCL13</i>/<i>CTLA4</i>/<i>PDCD1</i>) and <i>S1PR4</i>+ myeloid cells marked <i>FCN1</i>/<i>S100A8</i>/<i>S100A9</i>+ "
    "classical monocytes (depleting <i>C1QA</i>). An apparent inverse FAERS signal for apremilast was falsified as uniform reporting dilution.", S_BODY
))
S.append(Paragraph(
    "<b>Conclusions:</b> Strict thyroid-specific <i>NR3C2</i> cis-eQTL colocalization and fine-mapped <i>S1PR4</i> p.Arg243Cys "
    "autoimmune-thyroid protection represent reproducible genetic anchors. Exploratory MRA FAERS signals are heart-failure-restricted "
    "and confounded, warranting electronic health record target-trial emulation rather than causal inference, while AlphaMissense "
    "discordance (0.213) and opposite-direction UC trends mandate biochemical characterization of <i>S1PR4</i> R243C signaling "
    "before clinical repurposing of S1PR1/4/5 modulators such as etrasimod.", S_BODY
))
S.append(Paragraph(
    "<b>Keywords:</b> Hashimoto's thyroiditis; autoimmune hypothyroidism; <i>NR3C2</i>; mineralocorticoid receptor antagonists; "
    "<i>S1PR4</i>; etrasimod; colocalization; Mendelian randomization; single-cell RNA-seq; pharmacovigilance.", S_META
))

S.append(Paragraph("1. INTRODUCTION", S_H1))
S.append(Paragraph(
    "Hashimoto's thyroiditis (HT) is the leading cause of acquired hypothyroidism in iodine-sufficient populations, yet clinical "
    "management remains strictly substitutive with lifelong levothyroxine rather than disease-modifying. Recent large-scale "
    "genome-wide association studies (GWAS) of thyroid-stimulating hormone (TSH) [1], hypothyroidism [2], and multi-ancestry "
    "lymphocytic thyroiditis [3] have identified hundreds of susceptibility loci—including thyroid-intrinsic mineralocorticoid "
    "receptor signaling (<i>NR3C2</i> and <i>SGK1</i> [1]) and the leukocyte receptor coding variant <i>S1PR4</i> p.Arg243Cys "
    "(rs61731111 [2]). Translating these genetic associations into actionable therapeutic or drug-safety hypotheses requires "
    "eliminating four common bioinformatics failure modes: (i) truncated eQTL colocalization and correlated-SNP Mendelian "
    "randomization (MR); (ii) single-cell pseudoreplication and UMI-depth confounding; (iii) unadjusted pharmacovigilance "
    "confounded by indication and co-medication overlap [4, 5]; and (iv) conflating computational pathogenicity predictions with "
    "proven biochemical loss-of-function. Here, we report a sensitivity-audited multi-modal triangulation addressing each gate.", S_BODY
))

S.append(Paragraph("2. METHODS", S_H1))
S.append(Paragraph("2.1 Target Prioritization, Untruncated Colocalization, Tissue Specificity, and cis-MR", S_H2))
S.append(Paragraph(
    "Genetically supported HT targets (<i>MONDO_0007699</i>; 450 targets; 100 approved drug–target pairs across 28 genes) were "
    "screened via Open Targets v4, retaining <i>PDE8B</i> as a positive thyroid cis-eQTL control. Strict autoimmune hypothyroidism "
    "summary statistics (<i>E4_HYTHY_AI_STRICT</i>; 54,752 cases, 362,639 controls) and eight cross-disease endpoints "
    "(<i>E4_GRAVES_STRICT</i>, <i>M13_RHEUMA</i>, <i>K11_UC_STRICT2</i>, <i>K11_CD_STRICT2</i>, <i>G6_MS</i>, <i>L12_PSORIASIS</i>, "
    "<i>I9_HYPTENS</i>, <i>I9_HEARTFAIL</i>) were retrieved from FinnGen Release 12 [6]. Complete, untruncated ±500 kb GTEx v8 "
    "Thyroid all-pairs cis-eQTLs (<i>QTD000341</i>; N = 574) and official SuSiE credible sets were obtained from the eQTL Catalogue [7]. "
    "Biallelic SNPs were harmonized excluding indels and ambiguous palindromes (EAF 0.42–0.58) and tested via official R "
    "<i>coloc::coloc.abf</i> (p<sub>1</sub> = p<sub>2</sub> = 10<sup>−4</sup>; primary p<sub>12</sub> = 10<sup>−5</sup> and "
    "conservative p<sub>12</sub> = 10<sup>−6</sup>). True 1000 Genomes Phase 3 EUR LD clumping (p &lt; 5 × 10<sup>−8</sup>, "
    "r<sup>2</sup> &lt; 0.01, 500 kb) was verified via Ensembl REST API. Because both clumping and SuSiE confirmed a single "
    "independent thyroid <i>NR3C2</i> cis-eQTL signal (rs28435578), causal estimation used a single-IV Wald ratio reporting first- "
    "and second-order delta-method SEs, F-statistics, and Steiger directionality tests per STROBE-MR [4]. Multi-tissue specificity "
    "(all 49 GTEx v8 tissues) and all ±1 Mb cis-genes in Thyroid were tested via GTEx Portal v2 <i>dyneqtl</i> [8]. Fine-mapping "
    "PIPs (Open Targets v4), global allele frequencies (gnomAD v4), and protein topology/pathogenicity (UniProt O95977, Ensembl VEP "
    "SIFT/PolyPhen-2/CADD/AlphaMissense, RCSB PDB) were annotated.", S_BODY
))

S.append(Paragraph("2.2 Thyroid Single-Cell Localization, Adjusted Co-Expression, and Bulk Transcriptomics", S_H2))
S.append(Paragraph(
    "Six non-tumor paratumor thyroid specimens from <i>GSE184362</i> (50,666 QC-passed cells; 200–6,000 genes, &lt;20% mitochondrial "
    "counts) [9] were normalized (10,000 counts/cell, log1p) and lineage-annotated. Because <i>GSE184362</i> includes only n = 1 "
    "low-infiltration paratumor donor (Patient 5), case-versus-control differential expression was omitted to prevent pseudoreplication "
    "and n = 1 inference. Instead, intra-lineage co-expression (<i>NR3C2</i>+ vs. − thyrocytes; <i>S1PR4</i>+ vs. − T/NK and myeloid "
    "cells) was tested using HC3-robust OLS regression controlling for log<sub>1p</sub>(UMI counts), log<sub>1p</sub>(detected genes), "
    "mitochondrial percentage, and donor fixed effects with Benjamini–Hochberg FDR. Bulk thyroid expression was evaluated using GTEx v8 "
    "median TPMs [8] and R <i>limma</i> empirical Bayes moderated t-tests (+ BH FDR) across unambiguous single-gene probes in "
    "<i>GSE138198</i> (GPL6244; 13 pure HT vs. 3 normal thyroids) [10] and <i>GSE29315</i> (GPL8300; 6 HT vs. 8 hyperplasia) [11].", S_BODY
))

S.append(Paragraph("2.3 Mutually Exclusive, Indication-Stratified FDA FAERS Pharmacovigilance", S_H2))
S.append(Paragraph(
    "OpenFDA FAERS (21,054,159 reports) was queried per READUS-PV [5] using strictly mutually exclusive exposure arms excluding "
    "thyroid toxicants (amiodarone, lithium, checkpoint inhibitors, interferon alfa-2b, sunitinib): heart failure only "
    "(spironolactone monotherapy, eplerenone monotherapy, and MRA + loop co-therapy vs. loop diuretics without MRAs), isolated "
    "hypertension (MRA monotherapy vs. thiazides without MRAs), and CKD/T2D (finerenone vs. SGLT2 inhibitors). "
    "Healthcare-professional-only (HCP) reports, sex strata, four negative controls (hyperthyroidism, osteoarthritis, cataract, "
    "back pain), and full JSON record-level deduplication (<i>safetyreportid</i> and demographic-date keys) with drug-object role "
    "auditing (<i>drugcharacterization</i>: Role 1 Suspect, Role 2 Concomitant, Role 3 Interacting) were performed across pooled "
    "cardiovascular hypothyroidism reports. A mutually exclusive psoriasis cohort (apremilast vs. methotrexate/adalimumab/ustekinumab) "
    "provided a negative-control falsification benchmark. RORs, 95% CIs, and two-sided Fisher's exact p-values were computed.", S_BODY
))

S.append(Paragraph("3. RESULTS", S_H1))
S.append(Paragraph("3.1 Axis 1: Strictly Thyroid-Specific <i>NR3C2</i> Colocalization and Exploratory FAERS Audit", S_H2))
S.append(Paragraph(
    "At 4q31.23, official R <i>coloc.abf</i> across 3,365 untruncated SNPs confirmed colocalization between GTEx v8 Thyroid "
    "<i>NR3C2</i> expression and FinnGen R12 strict autoimmune hypothyroidism (PP.H4 = 0.9354, PP.H3 = 0.0646 at "
    "p<sub>12</sub> = 10<sup>−5</sup>; PP.H4 = 0.5917 at p<sub>12</sub> = 10<sup>−6</sup>; positive control <i>PDE8B</i> across "
    "3,785 SNPs: PP.H4 = 0.9930 / 0.9345; Figure 1A, Table 1). SuSiE fine-mapping and true EUR r<sup>2</sup> &lt; 0.01 clumping "
    "identified a single independent thyroid cis-eQTL credible set (L1, 11 variants, cs_min_r<sup>2</sup> = 0.9045) led by "
    "rs28435578 (chr4:148,725,386 T/C; F = 101.7; eQTL Catalogue β = +0.5383, p = 4.40 × 10<sup>−22</sup>; FinnGen β = −0.1368, "
    "p = 6.01 × 10<sup>−37</sup>), yielding a protective single-IV Wald OR = 0.776 per SD higher <i>NR3C2</i> (first-order CI "
    "0.746–0.807, p = 6.01 × 10<sup>−37</sup>; second-order CI 0.728–0.826, p = 2.86 × 10<sup>−15</sup>; Steiger "
    "r<sup>2</sup><sub>exp</sub> = 0.1505 vs. r<sup>2</sup><sub>out</sub> = 0.00085, p = 1.16 × 10<sup>−19</sup>). Across all 49 "
    "GTEx v8 tissues, rs28435578 passed Bonferroni significance exclusively in Thyroid (1/49; native GTEx v8 <i>dyneqtl</i> "
    "NES = +0.6405, t = 19.11, p = 1.21 × 10<sup>−61</sup>—reflecting differences in expression normalization and PEER/covariate "
    "modeling between native GTEx v8 and uniformly reprocessed eQTL Catalogue <i>QTD000341</i> summary statistics—vs. kidney cortex "
    "p = 0.107, heart left ventricle p = 0.193, aorta p = 0.351, whole blood p = 0.480, pituitary p = 0.971; Table 4), and exceeded "
    "all other GTEx v8 Thyroid cis-genes within ±1 Mb by 55 orders of magnitude (<i>LINC02355</i> p = 8.20 × 10<sup>−7</sup>; "
    "<i>ARHGAP10</i> p = 6.53 × 10<sup>−5</sup>; peak-overlapping lncRNA <i>ENSG00000287292</i> absent in v8, co-regulated in "
    "GTEx v10 at p = 5.4 × 10<sup>−30</sup>). Replicated across GCST90837324 (p = 1.0 × 10<sup>−117</sup>), GCST90627749 "
    "(p = 1.0 × 10<sup>−121</sup>) [3], and TSH (GCST90662868, p = 1.0 × 10<sup>−94</sup>), rs28435578 was common worldwide in "
    "gnomAD v4 (AF 38.4% African, 22.6% Middle Eastern, 19.6% Non-Finnish European, 16.6% Admixed American, 14.9% South Asian, "
    "6.3% East Asian) and strictly null in FinnGen R12 Graves' disease (OR = 0.984, p = 0.654), RA (p = 0.417), MS (p = 0.832), "
    "psoriasis (p = 0.815), and hypertension (p = 0.624; Table 4).", S_BODY
))
S.append(Paragraph(
    "In <i>GSE184362</i>, <i>NR3C2</i> localized preferentially to thyrocytes (12.4% vs. 1.0–1.9% immune cells; Figure 1B1). "
    "However, after adjusting for UMI depth (4,496 vs. 3,840 median UMI), detected genes, mitochondrial fraction, and donor effects, "
    "<i>NR3C2</i>+ thyrocytes showed zero FDR-significant HLA-II or apoptosis enrichment (<i>HLA-DRA</i> FDR = 0.377; <i>FAS</i> = 0.919; "
    "<i>BAX</i> = 0.953), and GTEx v8 bulk Thyroid confirmed robust <i>HSD11B2</i> expression (22.90 TPM vs. <i>NR3C2</i> 19.31 TPM; "
    "Figure 1B2), attributing low single-cell <i>HSD11B2</i> detection (3.3%) to 10x dropout. In bulk <i>limma</i> (Table 3), "
    "<i>GSE138198</i> (n = 3 controls) was null across all targets after FDR (<i>NR3C2</i> p = 0.217; <i>NR3C2</i>−<i>PAX8</i> "
    "p = 0.0705), whereas <i>GSE29315</i> (6 HT vs. 8 hyperplasia) showed lower <i>NR3C2</i> (0.33×, FDR = 4.48 × 10<sup>−5</sup>) "
    "alongside broad follicular loss (<i>PAX8</i> 0.46×, <i>TG</i> 0.58×, <i>PDE8B</i> 0.41×).", S_BODY
))
S.append(Paragraph(
    "In mutually exclusive FAERS analyses (Figure 1C, Table 2), hypothyroidism reporting was null in isolated hypertension "
    "(vs. thiazides: spironolactone ROR = 1.44 [0.87–2.38], p = 0.149; eplerenone 1/498, ROR = 0.64, p = 1.00) and underpowered "
    "for finerenone in CKD/T2D (0/4 reports). Within heart failure only (vs. loop diuretics), hypothyroidism was elevated for "
    "spironolactone monotherapy (17/1,935; ROR = 2.41 [1.39–4.19], p = 4.19 × 10<sup>−3</sup>; HCP-only ROR = 2.98; female "
    "ROR = 3.64, male null ROR = 1.30, p = 0.620) and eplerenone + loop co-therapy (12/719; ROR = 4.62 [2.45–8.71], "
    "p = 4.69 × 10<sup>−5</sup>; blood TSH increased ROR = 12.20), while eplerenone monotherapy was non-significant (5/667; "
    "ROR = 2.06, p = 0.111). Selected HCP heart-failure negative controls were concurrently elevated (back pain ROR = 1.93–3.65; "
    "osteoarthritis ROR = 4.11). In the supplementary JSON record-level audit across all pooled cardiovascular (hypertension/heart "
    "failure) hypothyroidism reports (distinct from the mutually exclusive Table 2 sub-arms), 60/60 spironolactone reports "
    "(57/60 unique demographic-date keys) and 19/19 eplerenone reports (19/19 unique demographic-date keys) had unique "
    "<i>safetyreportid</i> values—though <i>safetyreportid</i> uniqueness does not exclude cross-manufacturer duplicate patient "
    "reports—and 36/60 (60%) spironolactone cases assigned Concomitant (Role 2) attribution versus 22/60 Suspect (Role 1) and "
    "2/60 Interacting (Role 3) (eplerenone: 13/19 Suspect Role 1, 6/19 Concomitant Role 2, 0/19 Interacting Role 3).", S_BODY
))

S.append(Paragraph("Table 1. Verified Genetic Colocalization, Fine-Mapping, and Single-IV cis-MR Summary", S_TCAP))
t1_h = ["Locus / Gene", "Analysis / Cohort", "Lead Variant", "Effect (OR / β)", "95% CI", "P-value", "Verification / QC"]
t1_r = [
    ["NR3C2 (4q31.23)", "Untruncated coloc.abf (GTEx v8 Thyroid × FinnGen R12)", "3,365 ±500 kb SNPs (top 4:148725386)", "PP.H4 = 0.935 (p12=1e-5)", "PP.H3 = 0.065", "—", "p12=1e-6 sensitivity: PP.H4 = 0.592"],
    ["NR3C2 (4q31.23)", "Single-IV cis-MR (SuSiE L1 lead; FinnGen R12)", "rs28435578 (F = 101.7)", "OR = 0.776 / SD", "0.728–0.826 (2nd-ord.)", "2.86e-15 (1st: 6.01e-37)", "1 IV (r2<0.01); 1/49 GTEx tissue; Steiger p=1.2e-19"],
    ["PDE8B (5q13.3)", "Positive Control coloc.abf & Single-IV cis-MR", "rs2127387 (3,785 SNPs)", "OR = 1.264 / SD", "1.206–1.324 (2nd-ord.)", "7.58e-23", "PP.H4 = 0.993 (p12=1e-6: 0.935); Steiger p=2.3e-23"],
    ["S1PR4 (19p13.3)", "Untruncated Bulk Thyroid cis-eQTL coloc.abf", "3,719 ±500 kb SNPs", "PP.H4 = 0.025", "PP.H3 = 0.708", "—", "Not a bulk thyroid eQTL; coding mechanism"],
    ["S1PR4 (19p13.3)", "Autoimmune Hypothyroidism (GCST90837324; 81.7k cases)", "rs61731111 (p.Arg243Cys)", "OR = 0.911 (T allele)", "0.886–0.936", "3.00e-11", "PIP = 0.9990; ICL3 (aa 228–252); max LD r2=0.554"],
    ["S1PR4 (19p13.3)", "FinnGen R12 Strict AIHT / Strict Graves' Disease", "rs61731111 (T allele)", "OR = 0.915 / 0.860", "0.888–0.943 / 0.775–0.955", "9.43e-09 / 4.65e-03", "SIFT=0, PolyPhen=0.965, CADD=23.7; AlphaMissense: 0.213"],
    ["S1PR4 (19p13.3)", "UKB Blood PheWAS (Monocyte %, Globulins, Neutrophil %)", "rs61731111 (T allele)", "β = −0.014 / −0.086 / +0.081", "—", "4.8e-18 / 3.7e-16 / 6.1e-16", "PIP = 0.9999–1.000 across leukocyte traits"],
]
S.append(make_table(t1_h, t1_r, [0.88*inch, 1.44*inch, 1.10*inch, 0.94*inch, 0.88*inch, 0.74*inch, 1.12*inch]))
S.append(Spacer(1, 4))

S.append(KeepTogether([
    scaled_img("results/v2_figures/Fig1_V2_NR3C2_Genetics_PV.png", max_w=7.08 * inch),
    Paragraph(
        "<b>Figure 1. Axis 1: Untruncated <i>NR3C2</i> Colocalization, Descriptive Expression, and Exploratory FAERS Audit.</b> "
        "(A) Complete ±500 kb colocalization scatter (3,365 harmonized SNPs; GTEx v8 Thyroid vs. FinnGen R12 strict AIHT) highlighting "
        "the single SuSiE L1 credible set (11 SNPs) and lead rs28435578. (B1) Descriptive <i>NR3C2</i> lineage localization in "
        "<i>GSE184362</i>. (B2) GTEx v8 median bulk TPM confirming robust thyroid <i>HSD11B2</i> expression (22.9 TPM). (C) Mutually "
        "exclusive FAERS active-comparator forest plot contrasting heart-failure-restricted signals with null isolated hypertension "
        "and heart-failure HCP negative controls.", S_CAP
    )
]))

S.append(Paragraph("3.2 Axis 2: Fine-Mapped <i>S1PR4</i> p.Arg243Cys Structural Topology and Immune Co-Expression", S_H2))
S.append(Paragraph(
    "At 19p13.3, bulk thyroid cis-eQTL colocalization for <i>S1PR4</i> was null (PP.H4 = 0.0247, PP.H3 = 0.7079). Instead, the "
    "protective signal fine-mapped with PIP = 0.999–1.000 directly to the coding missense variant rs61731111 (<i>S1PR4</i> "
    "p.Arg243Cys; max 1000G EUR LD proxy r<sup>2</sup> = 0.554), protecting against autoimmune hypothyroidism (GCST90837324: "
    "OR = 0.911, p = 3.0 × 10<sup>−11</sup>, PIP = 0.9990), broad hypothyroidism (GCST90627749: OR = 0.908, p = 3.8 × 10<sup>−12</sup>, "
    "PIP = 0.9994 [3]), FinnGen R12 strict AIHT (OR = 0.915, p = 9.43 × 10<sup>−9</sup>), and FinnGen R12 strict Graves' disease "
    "(OR = 0.860 [0.775–0.955], p = 4.65 × 10<sup>−3</sup>; Figure 2A1, Table 4). Notably, rs61731111 was null in RA (p = 0.920) "
    "and MS (p = 0.454), yet trended nominally toward increased risk in ulcerative colitis (OR = 1.092 [1.015–1.175], p = 0.0178) "
    "and psoriasis (OR = 1.068 [1.010–1.129], p = 0.0212). In UK Biobank fine-mapping (PIP = 0.998–1.000), carriers showed lower "
    "non-albumin globulins (p = 3.7 × 10<sup>−16</sup>), eosinophils (p = 1.5 × 10<sup>−37</sup>), platelet crit "
    "(p = 3.3 × 10<sup>−27</sup>), monocytes (p = 3.5 × 10<sup>−21</sup>), and lymphocytes (p = 3.7 × 10<sup>−12</sup>), with "
    "higher neutrophil percentage (p = 6.1 × 10<sup>−16</sup>; Figure 2A2). Structurally (UniProt O95977), Arg243 resides in "
    "cytoplasmic Intracellular Loop 3 (aa 228–252) inside a polybasic G-protein-coupling motif (<i>PAARRKARRLLKTV</i>) directly "
    "adjacent to TM6 (aa 253–273); while SIFT (0.0), PolyPhen-2 (0.965), and CADD (23.7) predict damage, AlphaMissense scores "
    "p.Arg243Cys as <i>likely_benign</i> (0.213). In gnomAD v4 exomes, rs61731111 is founder-enriched in Finnish (5.90%) and "
    "Ashkenazi Jewish (3.33%) populations, 1.08% in Non-Finnish Europeans, and rare in African (0.13%), Middle Eastern (0.07%), "
    "and East Asian (0.01%) ancestries (Table 4).", S_BODY
))
S.append(Paragraph(
    "In <i>GSE184362</i>, <i>S1PR4</i> localized exclusively to immune cells (15.5% T/NK, 15.7% B/plasma, 12.3% myeloid vs. 1.2% "
    "thyrocytes; GTEx Whole Blood 252.82 TPM vs. Thyroid 4.83 TPM). After UMI-depth, gene-count, mitochondrial, and donor adjustment, "
    "<i>S1PR4</i>+ T/NK cells (4,406 vs. 24,087 across 6 donors) co-expressed <i>KLF2</i> (FDR = 2.90 × 10<sup>−13</sup>), "
    "<i>GZMB</i> (1.65 × 10<sup>−7</sup>), <i>PRF1</i> (4.45 × 10<sup>−4</sup>), <i>S1PR1</i> (1.65 × 10<sup>−3</sup>), "
    "<i>IL7R</i> (2.04 × 10<sup>−3</sup>), and <i>SELL</i> (2.44 × 10<sup>−3</sup>) while depleting <i>CXCL13</i> "
    "(1.95 × 10<sup>−6</sup>), <i>CTLA4</i> (2.44 × 10<sup>−3</sup>), and <i>PDCD1</i> (2.44 × 10<sup>−3</sup>; Figure 2B). "
    "In myeloid cells (177 vs. 1,253 across 5 donors), adjustment removed unadjusted <i>IL1B</i>/<i>CXCL10</i>/<i>CD86</i> "
    "enrichment while confirming classical monocyte markers <i>S100A9</i> (1.38 × 10<sup>−4</sup>), <i>S100A8</i> "
    "(4.61 × 10<sup>−4</sup>), and <i>FCN1</i> (1.38 × 10<sup>−4</sup>) alongside resident macrophage <i>C1QA</i> depletion "
    "(2.44 × 10<sup>−3</sup>; Figure 2C). Bulk <i>S1PR4</i> rose in <i>GSE29315</i> (1.29×, FDR = 0.0198) and was non-significant "
    "in <i>GSE138198</i> (1.47×, p = 0.251; Table 3).", S_BODY
))

S.append(KeepTogether([
    scaled_img("results/v2_figures/Fig2_V2_S1PR4_FineMapping_scRNA.png", max_w=7.08 * inch),
    Paragraph(
        "<b>Figure 2. Axis 2: Fine-Mapped <i>S1PR4</i> p.Arg243Cys (PIP ≈ 1.0) and UMI/Donor-Adjusted Thyroid Immune Co-Expression.</b> "
        "(A1) Protective ORs of rs61731111 (T allele) across hypothyroidism GWAS. (A2) Standardized UKB PheWAS betas (PIP = 0.998–1.000). "
        "(B–C) UMI-depth, gene-count, mitochondrial, and donor-adjusted OLS coefficients (±95% HC3 CI; BH FDR) in thyroid T/NK (B) "
        "and myeloid (C) compartments of <i>GSE184362</i>.", S_CAP
    )
]))

S.append(Paragraph("3.3 Methodological Rigor Check: Negative-Control Falsification of Apremilast", S_H2))
S.append(Paragraph(
    "In mutually exclusive psoriasis FAERS cohorts (apremilast n = 63,822 vs. pooled methotrexate, adalimumab, and ustekinumab "
    "n = 94,515), apremilast showed an apparent protective hypothyroidism ROR (0.15 [0.08–0.27], p = 8.29 × 10<sup>−15</sup>) "
    "mirrored by identical reductions across hypertension (0.29), diabetes mellitus (0.22), and osteoarthritis (0.08; all "
    "p &lt; 10<sup>−70</sup>), confirming non-specific reporting dilution from high-volume mild gastrointestinal consumer reports (Figure 3).", S_BODY
))

S.append(Paragraph("Table 2. Mutually Exclusive, Indication-Stratified FDA FAERS Audit (Excluding Known Thyroid Toxicants)", S_TCAP))
t2_h = ["Cohort (Comparator)", "Exposure Arm", "Stratum / Outcome", "Arm Cases / N (/10k)", "Ctrl (/10k)", "ROR [95% CI]", "Fisher P"]
t2_r = [
    ["Heart Failure Only (vs. Loop Diuretics)", "Spironolactone Only", "ALL — Hypothyroidism", "17 / 1,935 (87.9)", "36.6", "2.41 [1.39–4.19]", "4.19e-03"],
    ["Heart Failure Only (vs. Loop Diuretics)", "Spironolactone Only", "HCP — Hypothyroidism", "14 / 1,364 (102.6)", "34.7", "2.98 [1.59–5.56]", "1.34e-03"],
    ["Heart Failure Only (vs. Loop Diuretics)", "Spironolactone Only", "Female / Male — Hypo", "8/712 (112.4) | 6/1,116 (53.8)", "31.1 | 41.4", "3.64 [1.59–8.35] | 1.30 [0.54–3.14]", "4.95e-03 | 0.620"],
    ["Heart Failure Only (vs. Loop Diuretics)", "Eplerenone Only", "ALL — Hypothyroidism", "5 / 667 (75.0)", "36.6", "2.06 [0.82–5.17]", "0.111"],
    ["Heart Failure Only (vs. Loop Diuretics)", "Eplerenone + Loop", "ALL — Hypothyroidism", "12 / 719 (166.9)", "36.6", "4.62 [2.45–8.71]", "4.69e-05"],
    ["Heart Failure Only (vs. Loop Diuretics)", "Spiro / Epler+Loop", "HCP — Back Pain (NC)", "15/1,364 | 12/583", "57.2", "1.93 [1.09–3.43] | 3.65 [1.95–6.85]", "2.85e-02 | 3.57e-04"],
    ["Isolated Hypertension (vs. Thiazides)", "Spironolactone Only", "ALL — Hypothyroidism", "19 / 4,202 (45.2)", "31.4", "1.44 [0.87–2.38]", "0.149"],
    ["Isolated Hypertension (vs. Thiazides)", "Eplerenone Only", "ALL — Hypothyroidism", "1 / 498 (20.1)", "31.4", "0.64 [0.09–4.60]", "1.000"],
    ["CKD/T2D (vs. SGLT2i)", "Finerenone Only", "ALL — Hypothyroidism", "0 / 4 (0.0)", "4.6", "Underpowered (N=4)", "1.000"],
]
S.append(make_table(t2_h, t2_r, [1.26*inch, 0.98*inch, 1.14*inch, 1.13*inch, 0.62*inch, 1.17*inch, 0.80*inch]))
S.append(Spacer(1, 4))

S.append(Paragraph("Table 3. Empirical Bayes Bulk Thyroid Transcriptomics (R <i>limma</i> + BH FDR)", S_TCAP))
t3_h = ["Cohort (Design)", "Gene / Ratio", "log2FC", "Fold Change", "Moderated P", "FDR (Panel)", "FDR (Genome)"]
t3_r = [
    ["GSE138198 (13 HT vs. 3 Normal)", "NR3C2 / NR3C2−PAX8", "−0.461 / −0.860", "0.73× / 0.55×", "0.217 / 0.0705", "0.573 / 0.376", "0.414 / NA"],
    ["GSE138198 (13 HT vs. 3 Normal)", "S1PR4 / KLF2 / GZMB", "+0.558 / +0.733 / +0.611", "1.47× / 1.66× / 1.53×", "0.251 / 0.017 / 0.047", "0.573 / 0.272 / 0.375", "0.453 / 0.080 / 0.154"],
    ["GSE29315 (6 HT vs. 8 Hyperplasia)", "NR3C2 / NR3C2−TG", "−1.616 / −0.827", "0.33× / 0.56×", "4.67e-08 / 0.0184", "7.48e-07 / 0.0327", "4.48e-05 / NA"],
    ["GSE29315 (6 HT vs. 8 Hyperplasia)", "PAX8 / TG / PDE8B", "−1.124 / −0.790 / −1.293", "0.46× / 0.58× / 0.41×", "1.30e-03 / 4.78e-03 / 7.22e-03", "5.20e-03 / 0.0127 / 0.0149", "0.0126 / 0.0295 / 0.0382"],
    ["GSE29315 (6 HT vs. 8 Hyperplasia)", "S1PR4 / HLA-DRA / GZMB", "+0.362 / +2.728 / +1.555", "1.29× / 6.63× / 2.94×", "2.59e-03 / 1.16e-06 / 1.77e-04", "8.29e-03 / 9.27e-06 / 9.43e-04", "0.0198 / 2.24e-04 / 3.54e-03"],
]
S.append(make_table(t3_h, t3_r, [1.50*inch, 1.16*inch, 1.06*inch, 0.94*inch, 1.04*inch, 0.72*inch, 0.68*inch]))
S.append(Spacer(1, 4))

S.append(Paragraph("Table 4. Cross-Disease Specificity (FinnGen R12), 49-Tissue GTEx Specificity, and Global gnomAD v4 Frequencies", S_TCAP))
t4_h = ["Domain / Endpoint", "NR3C2 (rs28435578, C allele)", "S1PR4 (rs61731111, T allele)", "Biological / Translational Implication"]
t4_r = [
    ["FinnGen R12 Strict AIHT (54,752 cases)", "OR = 0.872 [0.854–0.891], p=6.01e-37", "OR = 0.915 [0.888–0.943], p=9.43e-09", "Both protect against autoimmune hypothyroidism"],
    ["FinnGen R12 Strict Graves' (3,962 cases)", "OR = 0.984 [0.919–1.054], p=0.654", "OR = 0.860 [0.775–0.955], p=4.65e-03", "NR3C2 is AIHT-specific; S1PR4 protects both poles"],
    ["FinnGen R12 UC (7,220) / Psoriasis (12,760)", "OR = 0.949 (p=0.043) / 0.995 (p=0.815)", "OR = 1.092 (p=0.018) / 1.068 (p=0.021)", "Opposite-direction UC trend cautions against simple LoF"],
    ["FinnGen R12 RA (16,314) / HTN (154,630)", "OR = 0.985 (p=0.417) / 0.996 (p=0.624)", "OR = 0.997 (p=0.920) / 0.976 (p=0.029)", "No systemic RA/HTN pleiotropy for NR3C2"],
    ["GTEx v8 49-Tissue Specificity (dyneqtl)", "1 / 49 Bonferroni: Thyroid NES=+0.641 (p=1.21e-61)", "Bulk Thyroid coloc PP.H4=0.025 (Whole Blood 253 TPM)", "Strictly thyroid-intrinsic NR3C2 vs. immune S1PR4"],
    ["gnomAD v4 Global AF (AFR / MID / NFE / FIN / EAS)", "38.4% / 22.6% / 19.6% / 11.6% / 6.3% (genome)", "0.13% / 0.07% / 1.08% / 5.90% / 0.01% (exome)", "NR3C2 globally common; S1PR4 Finnish/AJ founder-enriched"],
]
S.append(make_table(t4_h, t4_r, [1.65*inch, 1.78*inch, 1.78*inch, 1.89*inch]))
S.append(Spacer(1, 4))

S.append(KeepTogether([
    scaled_img("results/v2_figures/Fig3_V2_Apremilast_Falsification.png", max_w=4.65 * inch),
    Paragraph(
        "<b>Figure 3. Negative-Control Falsification of Apremilast in Mutually Exclusive Psoriasis FAERS Reports.</b> "
        "Uniform ROR reductions across unrelated comorbidities confirm non-specific reporting dilution rather than thyroid protection.", S_CAP
    )
]))

S.append(Paragraph("4. DISCUSSION", S_H1))
S.append(Paragraph(
    "This sensitivity-audited triangulation defines two reproducible genetic anchors in autoimmune hypothyroidism while "
    "illustrating how rigorous statistical auditing prevents biological overclaiming. First, untruncated colocalization "
    "(PP.H4 = 0.935 at p<sub>12</sub> = 10<sup>−5</sup>; 0.592 at p<sub>12</sub> = 10<sup>−6</sup>), single-IV SuSiE-lead "
    "cis-MR (OR = 0.776, Steiger p = 1.16 × 10<sup>−19</sup>), and 1-of-49 strict thyroid specificity across GTEx v8 establish "
    "<i>NR3C2</i> as a thyroid-intrinsic protective locus—extending prior TSH GWAS prioritization of <i>NR3C2</i> and "
    "<i>SGK1</i> [1] and confirming neutrality in Graves' disease (p = 0.654) and hypertension (p = 0.624). Simultaneously, "
    "our audit refutes an absent-<i>HSD11B2</i> mechanism (GTEx Thyroid 22.90 TPM) and places pharmacovigilance in proper context: "
    "whereas a 6-month pilot study of spironolactone in euthyroid men with HT reported modest autoantibody elevations and lower "
    "SPINA-GT secretory capacity alongside neutral TSH and free thyroid hormones [12], and a recent female-only FAERS comparison "
    "noted lower hypothyroidism reporting for finerenone versus spironolactone amid strong PCOS/age confounding [13], our mutually "
    "exclusive stratification shows zero MRA signal in isolated hypertension and a heart-failure-restricted signal confounded by "
    "sex, concomitant drug roles (60% across pooled cardiovascular spironolactone hypothyroidism reports), and HCP negative-control "
    "inflation. Prospective electronic health record target-trial emulation stratified by heart failure versus hypertension is "
    "therefore required before inferring clinical MRA thyroid toxicity.", S_BODY
))
S.append(Paragraph(
    "Second, extending the recent GWAS discovery of <i>S1PR4</i> p.Arg243Cys (rs61731111) [2], our fine-mapping (PIP ≈ 1.0), "
    "cross-disease profiling, structural mapping, and adjusted single-cell analyses show that rs61731111 protects across both "
    "poles of thyroid autoimmunity (AIHT OR = 0.915; Graves' disease OR = 0.860, p = 4.65 × 10<sup>−3</sup>) while lowering "
    "circulating monocytes, lymphocytes, eosinophils, and non-albumin globulins. These human phenotypes mirror murine "
    "<i>S1pr4</i>-knockout defects in splenic B-cell chemotaxis, neutrophil-linked lymph-node priming, and germinal center "
    "formation [14, 15], and align with our UMI/donor-adjusted finding that <i>S1PR4</i> marks <i>S1PR1</i>+/<i>KLF2</i>+/<i>GZMB</i>+ "
    "thyroid T/NK cells and <i>FCN1</i>+/<i>S100A8</i>+/<i>S100A9</i>+ classical monocytes. In primary human macrophages, pDCs, and "
    "neutrophils, the FDA-approved oral S1PR1/4/5 modulator etrasimod [16] internalizes S1PR4 as a superagonist/functional "
    "antagonist that suppresses macrophage CCL20/CXCL5 and pDC IFN-α (though ozanimod can also engage S1PR4 on pDCs) [17]. "
    "Crucially, however, Arg243 sits within cytoplasmic ICL3 with discordant AlphaMissense scoring (0.213, likely benign), and "
    "rs61731111 trends nominally toward higher risk in ulcerative colitis (OR = 1.092, p = 0.0178)—where etrasimod is clinically "
    "efficacious via S1PR1-driven lymphopenia [16]. Direct wet-lab signaling assays of R243C (Gi, G12/13, and β-arrestin coupling) "
    "are therefore essential before extrapolating human genetics directly to clinical repurposing.", S_BODY
))
S.append(Paragraph(
    "<b>Limitations:</b> GTEx v8 Thyroid contains donors with occult thyroiditis (mitigated by PEER factors and Steiger testing), "
    "and GTEx v10 co-regulation of peak-overlapping lncRNA <i>ENSG00000287292</i> merits functional perturbation. <i>GSE184362</i> "
    "lacks multi-donor healthy controls (restricting inference to adjusted co-expression), <i>GSE138198</i> (n = 3 controls) is "
    "underpowered, <i>GSE29315</i> uses hyperplasia controls, and spontaneous FAERS reports cannot establish incidence or causality.", S_BODY
))

S.append(Paragraph("5. DECLARATIONS", S_H1))
S.append(Paragraph(
    "<b>Ethics Statement:</b> All analyses exclusively utilized publicly available, de-identified summary-level genetic statistics, "
    "anonymized public gene expression repositories, and de-identified FDA adverse event records. No individual-level identifiable "
    "patient data were accessed; therefore, institutional review board approval and informed consent were not required.", S_BODY
))
S.append(Paragraph(
    f"<b>Data &amp; Code Availability:</b> Source data are publicly available via FinnGen R12, eQTL Catalogue (<i>QTD000341</i>), "
    f"GTEx v8 Portal, Open Targets v4, gnomAD v4, NCBI GEO (<i>GSE184362</i>, <i>GSE138198</i>, <i>GSE29315</i>), and OpenFDA FAERS. "
    f"{SCRIPTS_PHRASE}, API snapshots, and frozen Python/R manifests are archived at https://github.com/pew676/research "
    f"(Zenodo DOI: {ZENODO_DOI}). <b>Funding &amp; Competing Interests:</b> None declared. <b>AI Disclosure:</b> Large language "
    f"model assistance supported code auditing and manuscript editing; all analyses, statistical verifications, and scientific "
    f"conclusions were independently executed and verified by the author.", S_BODY
))

S.append(Paragraph("REFERENCES", S_H1))
refs = [
    "1. Williams AT, Chen J, Coley K, et al. Genome-wide association study of thyroid-stimulating hormone highlights new genes, pathways and associations with thyroid disease. <i>Nat Commun</i>. 2023;14(1):6713.",
    "2. Rand SA, Ahlberg G, Tragante V, et al. Genome-wide association study and polygenic risk prediction of hypothyroidism. <i>Nat Genet</i>. 2025;57(12):3007–3015.",
    "3. White SL, Brasher MS, Pattee J, et al. Global multi-ancestry genome-wide analyses identify genes and biological pathways associated with thyroid cancer and benign thyroid diseases. <i>Nat Genet</i>. 2026;58(2):307–316.",
    "4. Skrivankova VW, Richmond RC, Woolf BAR, et al. Strengthening the Reporting of Observational Studies in Epidemiology Using Mendelian Randomization: The STROBE-MR Statement. <i>JAMA</i>. 2021;326(16):1614–1621.",
    "5. Fusaroli M, Salvo F, Begaud B, et al. The Reporting of a Disproportionality Analysis for Drug Safety Signal Detection Using Individual Case Safety Reports in Pharmacovigilance (READUS-PV). <i>Drug Saf</i>. 2024;47:575–584.",
    "6. Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. <i>Nature</i>. 2023;613(7944):508–518. (FinnGen Release 12).",
    "7. Kerimov N, Hayhurst JD, Peikova K, et al. A compendium of uniformly processed human gene expression and splicing quantitative trait loci. <i>Nat Genet</i>. 2021;53(9):1290–1299. (GTEx v8 Thyroid: QTD000341).",
    "8. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. <i>Science</i>. 2020;369(6509):1318–1330.",
    "9. Pu W, Shi X, Yu P, et al. Single-cell transcriptomic analysis of the tumor ecosystems underlying initiation and progression of papillary thyroid carcinoma. <i>Nat Commun</i>. 2021;12(1):6058. (GEO: GSE184362).",
    "10. Subhi O, Schulten HJ, Bagatian N, et al. Genetic relationship between Hashimoto's thyroiditis and papillary thyroid carcinoma with coexisting Hashimoto's thyroiditis. <i>PLoS ONE</i>. 2020;15(6):e0234566. (GEO: GSE138198).",
    "11. Tomás G, Tarabichi M, Gacquer D, et al. A general method to derive robust organ-specific gene expression-based differentiation indices: application to thyroid cancer diagnostic. <i>Oncogene</i>. 2012;31(41):4490–4498. (Associated GEO series: GSE29315).",
    "12. Krysiak R, Kowalcze K, Okopień B. The effect of spironolactone on thyroid autoimmunity in euthyroid men with Hashimoto's thyroiditis. <i>J Clin Pharm Ther</i>. 2020;45(1):152–159.",
    "13. Singla A, Singh G, Kaur G, et al. Sex-Specific Safety Signals of Finerenone Versus Spironolactone: Insights From the FDA Adverse Event Reporting System. <i>Cureus</i>. 2026;18(7):e113379.",
    "14. Riese J, Hähnel C, Menz J, Hannemann M, Khabipov A, Lührs F, Schulze T. S1PR4 deficiency results in reduced germinal center formation but only marginally affects antibody production. <i>Front Immunol</i>. 2022;13:1053490.",
    "15. Luker AJ, Wukitch AA, Kulinski JJM, et al. Sphingosine-1-Phosphate Receptor 4 links neutrophils and early local inflammation to lymphocyte recruitment into the draining lymph node to facilitate robust germinal center formation. <i>Front Immunol</i>. 2024;15:1427509.",
    "16. Sandborn WJ, Vermeire S, Peyrin-Biroulet L, et al. Etrasimod as induction and maintenance therapy for ulcerative colitis (ELEVATE): two randomised, double-blind, placebo-controlled, phase 3 studies. <i>Lancet</i>. 2023;401(10383):1159–1171.",
    "17. Sailer FK, Palmer MA, Aliraj B, et al. S1PR4-dependent effects of Etrasimod on primary human myeloid immune cell activation. <i>Front Pharmacol</i>. 2025;16:1590816.",
]
for rf in refs:
    S.append(Paragraph(rf, S_REF))

# Sanity assertions for exact alphanumeric identifiers & copyedit gates
full_src = open(__file__).read()
for token in ["I9_HYPTENS", "I9_HEARTFAIL", "O95977", "1-of-49 strict thyroid specificity across GTEx v8", "4.40 × 10<sup>−22</sup>"]:
    assert token in full_src, f"Missing verified token: {token}"
for banned in ["19_HYPTENS", "19_HEARTFAIL", "095977", "forensically audited", "Primary Suspect", "HF_ONLY", "HTN_ONLY", "CKD_T2D", "TSH_Increased"]:
    assert banned not in "\n".join([getattr(x, "text", "") for x in S]), f"Banned string found in manuscript body: {banned}"

doc.build(S, onFirstPage=footer(MAIN_FOOTER), onLaterPages=footer(MAIN_FOOTER))

# ==============================================================================
# 2. SUPPLEMENTAL CHECKLISTS PDF (STROBE-MR & READUS-PV)
# ==============================================================================
doc_s = SimpleDocTemplate(
    supp_pdf, pagesize=letter,
    leftMargin=0.70 * inch, rightMargin=0.70 * inch,
    topMargin=0.60 * inch, bottomMargin=0.58 * inch,
)
SS = [
    Paragraph(SUPP_TITLE, S_TITLE),
    Paragraph(
        "<b>Manuscript:</b> Thyroid-Specific <i>NR3C2</i> Colocalization, Fine-Mapped <i>S1PR4</i> p.Arg243Cys Variation, "
        "Adjusted Single-Cell Immune Co-Expression, and Active-Comparator Pharmacovigilance in Autoimmune Hypothyroidism<br/>"
        "<b>Author:</b> Samer Althaqafi (ORCID: 0009-0003-9706-8481) | College of Medicine, Taif University", S_META
    ),
    Spacer(1, 5),
    Paragraph("Part A: STROBE-MR Checklist (Genetic Epidemiology &amp; Drug-Target cis-MR)", S_H1),
    make_table(
        ["STROBE-MR Domain", SUPP_COL_HDR, "Location"],
        [
            ["Title &amp; Abstract", "Specifies untruncated Bayesian colocalization, single-IV cis-MR, fine-mapping, and autoimmune hypothyroidism.", "Title &amp; Abstract"],
            ["Background / Rationale", "Integrates prior TSH/hypothyroidism GWAS (Williams 2023, Rand 2025, White 2026) and clinical gap.", "Section 1"],
            ["Study Design &amp; Data", "FinnGen R12 (54,752 cases / 362,639 controls + 8 cross-disease traits), untruncated GTEx v8 Thyroid (QTD000341), Open Targets v4, gnomAD v4.", "Section 2.1"],
            ["Instrument Selection", "±500 kb biallelic SNPs; palindrome exclusion; true 1000G EUR r2&lt;0.01 + SuSiE L1 single IV (rs28435578, F=101.7).", "Section 2.1, Table 1"],
            ["Statistical Methods", "Official R coloc.abf (p12=1e-5 &amp; 1e-6), 1st/2nd-order delta Wald SE, Steiger directionality (p=1.16e-19), 49-tissue GTEx dyneqtl, PDE8B control.", "Section 2.1, 3.1, Tables 1 &amp; 4"],
            ["Triangulation &amp; Limits", "UMI/donor-adjusted scRNA-seq, R limma bulk cohorts (GSE138198, GSE29315), FAERS; discloses ENSG00000287292, AlphaMissense 0.213, and UC trend.", "Section 3–4"],
            ["Data/Code &amp; Ethics", "Public accessions, GitHub/Zenodo DOI, frozen Python/R environments, Ethics Statement, and AI disclosure.", "Section 5"],
        ],
        [1.50*inch, 4.45*inch, 1.15*inch],
    ),
    Spacer(1, 8),
    Paragraph("Part B: READUS-PV Checklist (FDA FAERS Disproportionality Analysis)", S_H1),
    make_table(
        ["READUS-PV Domain", SUPP_COL_HDR, "Location"],
        [
            ["Database &amp; Scope", "Live OpenFDA FAERS API (21,054,159 reports); exact MedDRA Preferred Terms and generic_name matching.", "Section 2.3"],
            ["Mutual Exclusivity", "Strictly separated heart failure only (vs. loops), isolated hypertension (vs. thiazides), CKD/T2D (vs. SGLT2i), and psoriasis; toxicants excluded.", "Section 2.3, 3.1, Table 2"],
            ["Deduplication &amp; Roles", "JSON record audit across pooled CV hypothyroidism reports (safetyreportid, demo-date keys; Suspect Role 1, Concomitant Role 2, Interacting Role 3).", "Section 2.3, 3.1"],
            ["Reporter &amp; Sex Strata", "HCP-only (qualification 1–3) and female/male strata reported transparently (including null male and null isolated-hypertension results).", "Section 3.1, Table 2"],
            ["Negative Controls", "Four negative controls disclose heart-failure HCP inflation (back pain/OA) and falsify apremilast reporting dilution.", "Section 3.1, 3.3, Fig. 1C &amp; 3"],
            ["Interpretation", "Explicitly avoids causal, incidence, and class-wide claims; notes cross-manufacturer duplicate caveat; recommends EHR target-trial emulation.", "Section 3.1, 4"],
        ],
        [1.50*inch, 4.45*inch, 1.15*inch],
    ),
]
doc_s.build(SS, onFirstPage=footer(SUPP_FOOTER), onLaterPages=footer(SUPP_FOOTER))

for path in (main_pdf, supp_pdf):
    n_pages = len(PdfReader(path).pages)
    print(f"BUILT OK [{args.mode.upper()}] -> {path} ({os.path.getsize(path)/1024:.1f} KB, {n_pages} pages)")
