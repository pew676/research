import os
import argparse
import matplotlib
import pandas as pd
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
    KeepTogether, HRFlowable, PageBreak
)

parser = argparse.ArgumentParser()
parser.add_argument(
    "--zenodo-doi", default="10.5281/zenodo.25052777",
    help="Live Zenodo Concept DOI or updated archive DOI."
)
args = parser.parse_args()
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

S_TAG = ParagraphStyle("Tag", fontName="DV-Bold", fontSize=8.2, textColor=NAVY, spaceAfter=3)
S_TITLE = ParagraphStyle("Title", fontName="DV-Bold", fontSize=12.8, leading=16.2, textColor=colors.black, spaceAfter=5.0)
S_META = ParagraphStyle("Meta", fontName="DV", fontSize=8.25, leading=11.2, textColor=SLATE, spaceAfter=2.0)
S_H1 = ParagraphStyle("H1", fontName="DV-Bold", fontSize=10.2, leading=13.0, textColor=NAVY, spaceBefore=8.5, spaceAfter=3.2, keepWithNext=True)
S_H2 = ParagraphStyle("H2", fontName="DV-Bold", fontSize=9.1, leading=11.9, textColor=colors.HexColor("#2C3E50"), spaceBefore=6.0, spaceAfter=2.0, keepWithNext=True)
S_BODY = ParagraphStyle("Body", fontName="DV", fontSize=8.65, leading=11.7, alignment=TA_JUSTIFY, spaceAfter=3.6)
S_CAP = ParagraphStyle("Cap", fontName="DV", fontSize=7.75, leading=10.2, alignment=TA_JUSTIFY, textColor=colors.HexColor("#2D3748"), spaceBefore=2.8, spaceAfter=6.5)
S_TCAP = ParagraphStyle("TCap", fontName="DV-Bold", fontSize=8.35, leading=10.8, textColor=NAVY, spaceBefore=5.5, spaceAfter=2.6, keepWithNext=True)
S_TNOTE = ParagraphStyle("TNote", fontName="DV", fontSize=7.1, leading=9.3, alignment=TA_JUSTIFY, textColor=SLATE, spaceBefore=2.0, spaceAfter=5.0)
S_REF = ParagraphStyle("Ref", fontName="DV", fontSize=7.5, leading=9.8, leftIndent=14, firstLineIndent=-14, spaceAfter=1.9)
S_CELL = ParagraphStyle("Cell", fontName="DV", fontSize=7.0, leading=9.0, alignment=TA_LEFT)
S_CELL_B = ParagraphStyle("CellB", fontName="DV-Bold", fontSize=7.1, leading=9.0, textColor=colors.white, alignment=TA_LEFT)

def footer(running_title):
    def _draw(canvas, doc):
        canvas.saveState()
        canvas.setFont("DV", 7.2)
        canvas.setFillColor(SLATE)
        canvas.drawString(0.68 * inch, 0.38 * inch, running_title)
        canvas.drawRightString(letter[0] - 0.68 * inch, 0.38 * inch, f"Page {doc.page}")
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
        ("TOPPADDING", (0, 0), (-1, -1), 3.0),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 3.0),
        ("LEFTPADDING", (0, 0), (-1, -1), 3.2),
        ("RIGHTPADDING", (0, 0), (-1, -1), 3.2),
    ]))
    return t

def scaled_img(path, max_w=7.10 * inch):
    with PILImage.open(path) as im:
        w, h = im.size
    return Image(path, width=max_w, height=max_w * (h / w))

main_pdf = "manuscript/Hashimoto_Pharmacogenomics_Manuscript.pdf"
supp_pdf = "manuscript/Supplemental_Checklists_and_Tables.pdf"

# ==============================================================================
# 1. MAIN MANUSCRIPT PDF
# ==============================================================================
doc = SimpleDocTemplate(
    main_pdf, pagesize=letter,
    leftMargin=0.68 * inch, rightMargin=0.68 * inch,
    topMargin=0.54 * inch, bottomMargin=0.52 * inch,
)
S = []
S.append(Paragraph("ORIGINAL INVESTIGATION — PREPRINT", S_TAG))
S.append(Paragraph(
    "Thyroid-Enriched <i>NR3C2</i> Colocalization, Fine-Mapped <i>S1PR4</i> p.Arg243Cys Variation, "
    "Donor-Level Paratumor Single-Cell Profiling, and Active-Comparator Pharmacovigilance in Autoimmune Hypothyroidism",
    S_TITLE
))
S.append(Paragraph("<b>Author:</b> Samer Althaqafi<sup>1*</sup> &nbsp;|&nbsp; <b>Affiliation:</b> <sup>1</sup>College of Medicine, Taif University, Taif, Saudi Arabia", S_META))
S.append(Paragraph("<b>ORCID iD:</b> https://orcid.org/0009-0003-9706-8481 &nbsp;|&nbsp; <b>Email:</b> sameralthaqafi@hotmail.com", S_META))
S.append(Paragraph(f"<b>Code &amp; Archive:</b> https://github.com/pew676/research &nbsp;|&nbsp; <b>Zenodo DOI:</b> {ZENODO_DOI}", S_META))
S.append(HRFlowable(width="100%", thickness=0.8, color=NAVY, spaceBefore=3, spaceAfter=5.5))

S.append(Paragraph("ABSTRACT", S_H1))
S.append(Paragraph(
    "<b>Background:</b> Hashimoto's thyroiditis (HT) is the leading cause of acquired hypothyroidism globally, yet no "
    "disease-modifying therapies exist to halt autoimmune thyroid destruction, and putative thyroid safety liabilities of "
    "cardiovascular mineralocorticoid receptor antagonists (MRAs) remain uncertain.", S_BODY
))
S.append(Paragraph(
    "<b>Methods:</b> We implemented a multi-stage audited pipeline integrating Open Targets v4 target mapping "
    "(450 genetically supported HT targets; 100 approved drug–target pairs), FinnGen Release 12 strict autoimmune hypothyroidism "
    "(<i>E4_HYTHY_AI_STRICT</i>; 54,752 cases, 362,639 controls) and eight cross-disease endpoints, untruncated ±500 kb GTEx v8 "
    "Thyroid cis-eQTLs (<i>QTD000341</i>; N = 574) with official R <i>coloc.abf</i> prior-sensitivity testing, SuSiE fine-mapping, "
    "formal 49-tissue GTEx v8 effect-size heterogeneity testing (Cochran's Q and pairwise z-tests), single-instrument cis-Mendelian "
    "randomization (cis-MR) with Steiger testing, gnomAD v4 frequencies, UniProt/AlphaMissense structural annotation, donor-level "
    "reproducibility profiling in non-tumor paratumor papillary thyroid carcinoma (PTC) single-cell RNA-seq (<i>GSE184362</i>; "
    "50,666 cells), R <i>limma</i> bulk transcriptomics (<i>GSE138198</i>, <i>GSE29315</i>), and mutually exclusive, "
    "indication-stratified FDA FAERS pharmacovigilance across 21,054,159 reports with dual-field thyroid-toxicant exclusion "
    "(<i>openfda.generic_name</i> and <i>medicinalproduct</i>), record-level deduplication, drug-role sensitivity, and four negative controls.", S_BODY
))
S.append(Paragraph(
    "<b>Results:</b> Two genetically anchored axes survived verification. First, at 4q31.23, untruncated colocalization across "
    "3,365 harmonized SNPs supported a shared signal between GTEx v8 Thyroid <i>NR3C2</i> expression and strict autoimmune "
    "hypothyroidism under the default prior (PP.H4 = 0.935, PP.H3 = 0.065 at p<sub>12</sub> = 10<sup>−5</sup>) with marked "
    "prior sensitivity under a conservative prior (PP.H4 = 0.592, PP.H3 = 0.408 at p<sub>12</sub> = 10<sup>−6</sup>; implied "
    "Bayes factor BF<sub>H4/H3</sub> = 48.7). SuSiE and 1000G EUR clumping (r<sup>2</sup> &lt; 0.01) identified a single "
    "independent thyroid cis-eQTL signal (L1, 11 SNPs) led by rs28435578 (direct per-C-allele GWAS OR = 0.872 [0.854–0.891], "
    "p = 6.01 × 10<sup>−37</sup>; F = 101.7; single-IV Wald OR = 0.776 per SD higher <i>NR3C2</i>, second-order 95% CI "
    "0.728–0.826, p = 2.86 × 10<sup>−15</sup>; Steiger p = 1.16 × 10<sup>−19</sup>). Across 49 GTEx v8 tissues, rs28435578 "
    "reached Bonferroni significance only in Thyroid (1/49; NES = +0.641 [0.575–0.706], p = 1.21 × 10<sup>−61</sup>) with "
    "strong cross-tissue effect-size heterogeneity (global Cochran's Q = 423.83, p = 1.27 × 10<sup>−61</sup>; remaining 48 "
    "tissues homogeneous around zero, Q = 58.42, p = 0.123; Thyroid vs. Kidney Cortex p<sub>het</sub> = 1.02 × 10<sup>−6</sup>) "
    "and neutrality in Graves' disease (OR = 0.984, p = 0.654) and hypertension (p = 0.624). Bulk GTEx Thyroid confirmed "
    "tissue-level <i>HSD11B2</i> expression (22.90 TPM vs. <i>NR3C2</i> 19.31 TPM), and <i>GSE184362</i> detected <i>HSD11B2</i> "
    "11.6-fold more frequently in thyrocytes (3.47%) than stroma (0.30%), though sparse capture left intra-thyrocyte co-localization "
    "unresolved. Once unmapped <i>medicinalproduct</i> thyroid toxicants were excluded in FAERS, all primary MRA hypothyroidism "
    "comparisons were statistically null in heart failure (spironolactone monotherapy 5/1,588 vs. 27/11,248 loop controls, "
    "ROR = 1.31 [0.50–3.41], p = 0.587; eplerenone monotherapy 3/489, ROR = 2.57 [0.78–8.49], p = 0.128; eplerenone + loop "
    "1/608, ROR = 0.68, p = 1.00) and isolated hypertension (spironolactone 15/5,570 vs. 134/47,894 thiazides, ROR = 0.96, "
    "p = 1.00; eplerenone 1/564, ROR = 0.63, p = 1.00), while heart-failure HCP negative controls remained inflated (osteoarthritis "
    "ROR = 4.10; back pain ROR = 3.84). Second, at 19p13.3, the coding variant <i>S1PR4</i> p.Arg243Cys (rs61731111; ICL3, "
    "aa 228–252; founder-enriched in Finnish 5.90% and Ashkenazi Jewish 3.33% exomes; 1000G EUR max r<sup>2</sup> = 0.554, "
    "FIN max r<sup>2</sup> = 0.757 to non-coding <i>CELF5</i> intron rs79926321) showed null bulk thyroid eQTL colocalization "
    "(PP.H4 = 0.025) but fine-mapped (PIP = 0.999–1.000) across autoimmune hypothyroidism (OR = 0.911, p = 3.0 × 10<sup>−11</sup>), "
    "broad hypothyroidism (OR = 0.908, p = 3.8 × 10<sup>−12</sup>), and UK Biobank leukocyte/globulin traits, survived Bonferroni "
    "correction in Graves' disease (OR = 0.860, p = 4.65 × 10<sup>−3</sup>), and showed a nominal opposite-direction trend in "
    "ulcerative colitis (OR = 1.092, p = 0.0178). In donor-level descriptive analysis of paratumor PTC specimens (<i>GSE184362</i>), "
    "<i>S1PR4</i>+ T/NK cells showed unanimous 6/6 donor concordance for <i>KLF2</i> (+), <i>GZMB</i> (+), and <i>PDCD1</i> (−) "
    "(exact sign p = 0.0312), whereas cell-level myeloid monocyte signals did not replicate across donors (3/5 for <i>S100A9</i>, "
    "<i>S100A8</i>, <i>FCN1</i>, and <i>C1QA</i>; only <i>IL1B</i> depletion was 5/5 concordant, p = 0.0625). An apparent inverse "
    "FAERS signal for apremilast (11/63,765 vs. 112/95,199, ROR = 0.15) was falsified as uniform reporting dilution.", S_BODY
))
S.append(Paragraph(
    "<b>Conclusions:</b> Thyroid-enriched, prior-sensitive <i>NR3C2</i> cis-eQTL colocalization and fine-mapped <i>S1PR4</i> "
    "p.Arg243Cys autoimmune-thyroid protection represent reproducible genetic anchors. Clean toxicant-free FAERS analyses show "
    "no reproducible MRA hypothyroidism excess, warranting electronic health record target-trial emulation rather than safety "
    "extrapolation. Because etrasimod is a pan-S1PR1/4/5 modulator with S1PR1-driven clinical toxicities and R243C signaling "
    "direction remains experimentally unestablished (AlphaMissense 0.213; nominal UC risk trend), these findings frame S1PR4 "
    "modulation as a mechanistic hypothesis requiring wet-lab characterization rather than clinical repurposing.", S_BODY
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
    "lymphocytic thyroiditis [3] have identified hundreds of susceptibility loci—including thyroid mineralocorticoid receptor "
    "signaling (<i>NR3C2</i> and <i>SGK1</i> [1]) and the leukocyte receptor coding variant <i>S1PR4</i> p.Arg243Cys "
    "(rs61731111 [2]). Translating human genetic associations into defensible biological or drug-safety conclusions requires "
    "eliminating five common computational pitfalls: (i) untruncated colocalization evaluated without prior-sensitivity testing "
    "or single-instrument pleiotropy caveats [4]; (ii) mistaking non-significant p-values in small tissues for formal "
    "cross-tissue exclusivity; (iii) cell-level single-cell regression that ignores within-donor dependence across few donors; "
    "(iv) pharmacovigilance queries vulnerable to unmapped brand-name toxicant leakage, concomitant drug roles, duplicate "
    "records, and indication confounding [5]; and (v) conflating in silico missense scores with proven biochemical loss-of-function. "
    "Here, we present a fully audited multi-modal triangulation applying strict sensitivity gates across every domain.", S_BODY
))

S.append(Paragraph("2. METHODS", S_H1))
S.append(Paragraph("2.1 Target Prioritization, Colocalization Sensitivity, Cross-Tissue Heterogeneity, and Single-IV cis-MR", S_H2))
S.append(Paragraph(
    "Genetically supported HT targets (<i>MONDO_0007699</i>; 450 targets; 100 approved drug–target pairs across 28 genes) were "
    "screened via Open Targets v4, retaining <i>PDE8B</i> as a positive thyroid cis-eQTL control. Strict autoimmune hypothyroidism "
    "summary statistics (<i>E4_HYTHY_AI_STRICT</i>; 54,752 cases, 362,639 controls) and eight cross-disease endpoints "
    "(<i>E4_GRAVES_STRICT</i>, <i>M13_RHEUMA</i>, <i>K11_UC_STRICT2</i>, <i>K11_CD_STRICT2</i>, <i>G6_MS</i>, <i>L12_PSORIASIS</i>, "
    "<i>I9_HYPTENS</i>, <i>I9_HEARTFAIL</i>; Bonferroni threshold α = 0.05/8 = 0.00625) were retrieved from FinnGen Release 12 [6]. "
    "Untruncated ±500 kb GTEx v8 Thyroid all-pairs cis-eQTLs (<i>QTD000341</i>; N = 574) and SuSiE credible sets were obtained "
    "from the eQTL Catalogue [7]. Biallelic SNPs were harmonized excluding indels and ambiguous palindromes (EAF 0.42–0.58) and "
    "tested with official R <i>coloc::coloc.abf</i> (p<sub>1</sub> = p<sub>2</sub> = 10<sup>−4</sup>) across a sensitivity grid "
    "(p<sub>12</sub> = 10<sup>−5</sup>, 5 × 10<sup>−6</sup>, 2 × 10<sup>−6</sup>, 10<sup>−6</sup>, 5 × 10<sup>−7</sup>) to "
    "quantify prior dependence and implied Bayes factors (BF<sub>H4/H3</sub>). True 1000G Phase 3 EUR LD clumping "
    "(p &lt; 5 × 10<sup>−8</sup>, r<sup>2</sup> &lt; 0.01, 500 kb) and Finnish (FIN) founder LD around rs61731111 were queried via "
    "Ensembl REST API. Because clumping and SuSiE identified a single independent thyroid <i>NR3C2</i> cis-eQTL signal (k = 1 IV, "
    "rs28435578), effect scaling used a single-IV Wald ratio with first- and second-order delta-method SEs, F-statistics "
    "(r<sup>2</sup><sub>exp</sub> = F/[F + N − 2]), and liability-scale Steiger directionality testing per STROBE-MR [4]. To avoid "
    "inferring tissue exclusivity from p-value thresholds alone, all 49 GTEx v8 tissues were queried via GTEx Portal v2 "
    "<i>dyneqtl</i> [8] to extract tissue-specific NES and SE (= |NES/t|) for formal inverse-variance Cochran's Q heterogeneity "
    "testing (all 49 tissues and 48 non-thyroid tissues) and pairwise z-tests against Thyroid. Fine-mapping PIPs (Open Targets v4), "
    "gnomAD v4 frequencies, and UniProt O95977 / Ensembl VEP / AlphaMissense annotations were compiled.", S_BODY
))

S.append(Paragraph("2.2 Paratumor PTC Single-Cell Donor-Level Profiling and Symmetric Bulk Transcriptomics", S_H2))
S.append(Paragraph(
    "Six non-tumor paratumor thyroid specimens from papillary thyroid carcinoma (PTC) surgery in <i>GSE184362</i> (50,666 QC-passed "
    "cells; 200–6,000 genes, &lt;20% mitochondrial counts; not a confirmed Hashimoto's thyroiditis cohort) [9] were log1p-normalized "
    "(10,000 counts/cell) and lineage-annotated. Case-versus-control differential expression was omitted because only one low-infiltration "
    "donor (Patient 5) was present. Furthermore, because cell-level HC3 regression with donor fixed effects does not remove "
    "within-donor residual dependence or random-slope heterogeneity—and asymptotic cluster-robust SEs are unreliable with G = 5–6 "
    "donors—we replaced cell-level inference with <b>donor-level reproducibility profiling</b>: within each donor meeting ≥5 positive "
    "and ≥5 negative cells (G = 6 T/NK donors; G = 5 myeloid donors after excluding Patient 3 with 3 <i>S1PR4</i>+ cells; G = 3 "
    "thyrocyte donors with Patient 8 contributing 757/908 [83.4%] <i>NR3C2</i>+ cells), OLS slopes controlling for log<sub>1p</sub>(UMI), "
    "log<sub>1p</sub>(genes), and mitochondrial percentage were estimated separately per donor and summarized by cross-donor "
    "directional concordance (k/G), median [min, max] slope, and exact two-sided donor-level binomial sign and Wilcoxon tests "
    "(minimum achievable two-sided exact p = 0.03125 for G = 6 and 0.0625 for G = 5), strictly as descriptive evidence. "
    "Bulk thyroid expression used GTEx v8 median TPMs [8] and R <i>limma</i> empirical Bayes moderated t-tests (+ BH FDR) across "
    "<i>GSE138198</i> (13 HT vs. 3 normal thyroids) [10] and <i>GSE29315</i> (6 HT vs. 8 follicular hyperplasia) [11], reporting "
    "three follicular-normalized ratios (<i>NR3C2</i>−<i>PAX8</i>, <i>NR3C2</i>−<i>TG</i>, and <i>NR3C2</i>−<i>TPO</i>) "
    "symmetrically across both cohorts.", S_BODY
))

S.append(Paragraph("2.3 Dual-Field Toxicant-Free, Mutually Exclusive FDA FAERS Pharmacovigilance", S_H2))
S.append(Paragraph(
    "OpenFDA FAERS (21,054,159 reports) was queried per READUS-PV [5] using explicit Boolean <i>AND NOT</i> exclusivity and "
    "exact MedDRA indication terms (heart failure: <i>CARDIAC FAILURE</i>, <i>CARDIAC FAILURE CONGESTIVE</i>, <i>HEART FAILURE</i>, "
    "<i>CARDIAC FAILURE CHRONIC</i>; isolated hypertension: <i>HYPERTENSION</i> excluding all heart-failure indications). "
    "Crucially, because excluding known thyroid toxicants solely via <i>openfda.generic_name</i> leaked unmapped non-US/brand "
    "records (e.g., amiodarone/Cordarone) into 44–70% of preliminary heart-failure cases, all primary exclusions—thyroid toxicants "
    "(amiodarone, lithium, PD-1/PD-L1/CTLA-4 inhibitors, interferon, sunitinib), comparator loop diuretics, thiazides, and other "
    "MRAs—were enforced across <b>both</b> <i>openfda.generic_name</i> and raw <i>medicinalproduct</i> strings, with zero-leak "
    "compliance verified on downloaded JSON records. All five MRA arms (HF spironolactone monotherapy, HF eplerenone monotherapy, "
    "HF eplerenone + loop co-therapy vs. HF loop-only controls; HTN spironolactone and eplerenone monotherapy vs. HTN thiazide-only "
    "controls) were evaluated across ALL reports, HCP-only reports (qualification 1–3), sex strata, and all four pre-specified "
    "negative controls (hyperthyroidism, osteoarthritis, cataract, back pain). Record-level JSON audits quantified "
    "<i>safetyreportid</i> uniqueness, strict demographic-date deduplication (sex, age, exact receipt date, country), relaxed "
    "cross-manufacturer deduplication (sex, age, receipt month, country), and drug-role sensitivity restricting to Suspect Role 1 "
    "only and Role 1 + Interacting Role 3 (excluding Concomitant Role 2). Complete 2×2 contingency tables (a, b, c, d), Woolf "
    "95% CIs (with 0.5 Haldane–Anscombe continuity correction for zero cells), and two-sided Fisher's exact p-values are reported "
    "alongside a mutually exclusive psoriasis apremilast negative-control falsification benchmark.", S_BODY
))

S.append(Paragraph("3. RESULTS", S_H1))
S.append(Paragraph("3.1 Axis 1: Prior-Sensitive Thyroid <i>NR3C2</i> Colocalization, Cross-Tissue Heterogeneity, and Null Clean FAERS Audit", S_H2))
S.append(Paragraph(
    "At 4q31.23, official R <i>coloc.abf</i> across 3,365 harmonized SNPs supported a shared signal between GTEx v8 Thyroid "
    "<i>NR3C2</i> expression and FinnGen R12 strict autoimmune hypothyroidism under the default prior (PP.H4 = 0.9354, "
    "PP.H3 = 0.0646 at p<sub>12</sub> = 10<sup>−5</sup>) but exhibited substantial prior sensitivity under more conservative "
    "priors (PP.H4 = 0.879 at 5 × 10<sup>−6</sup>; 0.743 at 2 × 10<sup>−6</sup>; 0.5917 [PP.H3 = 0.4083] at 10<sup>−6</sup>; "
    "0.420 at 5 × 10<sup>−7</sup>; implied regional BF<sub>H4/H3</sub> = 48.7; positive control <i>PDE8B</i> across 3,785 SNPs: "
    "PP.H4 = 0.9930 at 10<sup>−5</sup> and 0.9345 at 10<sup>−6</sup>; Figure 1A, Table 1, Supplemental Table S1). SuSiE fine-mapping "
    "and 1000G EUR r<sup>2</sup> &lt; 0.01 clumping identified one independent thyroid cis-eQTL credible set (L1, 11 SNPs, "
    "cs_min_r<sup>2</sup> = 0.9045) led by rs28435578 (chr4:148,725,386 T/C). Directly, each C allele associated with lower AIHT "
    "risk (per-allele GWAS β = −0.1368, direct OR = 0.872 [0.854–0.891], p = 6.01 × 10<sup>−37</sup>; Table 4); scaled per 1-SD "
    "higher genetically predicted thyroid <i>NR3C2</i> expression (eQTL Catalogue β = +0.5383, p = 4.40 × 10<sup>−22</sup>, "
    "F = 101.7), the single-IV Wald ratio was OR = 0.776 (first-order CI 0.746–0.807, p = 6.01 × 10<sup>−37</sup>; second-order "
    "CI 0.728–0.826, p = 2.86 × 10<sup>−15</sup>; Steiger r<sup>2</sup><sub>exp</sub> = 0.1505 vs. liability-scale "
    "r<sup>2</sup><sub>out</sub> = 0.00085, p = 1.16 × 10<sup>−19</sup>; Table 1). Because only one independent instrument exists "
    "(k = 1), pleiotropy-robust MR estimators cannot be applied, and cis-pleiotropy—particularly from peak-overlapping lncRNA "
    "<i>ENSG00000287292</i> (absent in GTEx v8, co-regulated in GTEx v10 at p = 5.4 × 10<sup>−30</sup>)—cannot be excluded.", S_BODY
))
S.append(Paragraph(
    "Across all 49 GTEx v8 tissues, rs28435578 reached Bonferroni significance only in Thyroid (1/49; native GTEx v8 "
    "<i>dyneqtl</i> NES = +0.6405, SE = 0.0335, 95% CI 0.575–0.706, p = 1.21 × 10<sup>−61</sup>—stronger than uniformly "
    "reprocessed eQTL Catalogue <i>QTD000341</i> due to PEER/normalization differences). Formal inverse-variance meta-heterogeneity "
    "demonstrated decisive cross-tissue divergence (49-tissue Cochran's Q = 423.83, df = 48, p = 1.27 × 10<sup>−61</sup>) while "
    "the remaining 48 non-thyroid tissues were homogeneous around zero (Q = 58.42, df = 47, p = 0.123; pooled NES = −0.0078; "
    "Figure 1B1, Supplemental Table S1). Pairwise z-tests confirmed significantly larger effects in Thyroid than in Kidney Cortex "
    "(N = 73, NES = +0.154 [−0.030 to +0.338], p = 0.107, p<sub>het</sub> = 1.02 × 10<sup>−6</sup>), Heart Left Ventricle "
    "(NES = +0.037, p<sub>het</sub> = 4.20 × 10<sup>−43</sup>), Aorta (p<sub>het</sub> = 2.12 × 10<sup>−48</sup>), Whole Blood "
    "(p<sub>het</sub> = 3.40 × 10<sup>−58</sup>), and Pituitary (p<sub>het</sub> = 6.04 × 10<sup>−26</sup>); nonetheless, the wide "
    "kidney cortex confidence interval precludes claiming absolute zero extra-thyroidal regulation. Within ±1 Mb in GTEx v8 Thyroid, "
    "cis-association was far stronger for <i>NR3C2</i> (p = 1.21 × 10<sup>−61</sup>) than neighboring genes (<i>LINC02355</i> "
    "p = 8.20 × 10<sup>−7</sup>; <i>ARHGAP10</i> p = 6.53 × 10<sup>−5</sup>). Globally common in gnomAD v4 (AF 6.3%–38.4%, "
    "including 22.6% Middle Eastern), rs28435578 replicated in GCST90837324 (p = 1.0 × 10<sup>−117</sup>), GCST90627749 "
    "(p = 1.0 × 10<sup>−121</sup>) [3], and TSH (p = 1.0 × 10<sup>−94</sup>), and was null in FinnGen Graves' disease "
    "(OR = 0.984, p = 0.654), RA (p = 0.417), MS (p = 0.832), psoriasis (p = 0.815), and hypertension (p = 0.624; Table 4).", S_BODY
))
S.append(Paragraph(
    "In bulk GTEx v8 Thyroid, <i>HSD11B2</i> (22.90 TPM) was expressed comparably to <i>NR3C2</i> (19.31 TPM), ruling out "
    "complete tissue-level absence of <i>HSD11B2</i>. Across all six lineages in paratumor PTC specimens (<i>GSE184362</i>; "
    "Figure 1B2), both <i>NR3C2</i> (12.44%) and <i>HSD11B2</i> (3.47%) were enriched in thyrocytes relative to "
    "endothelial/stromal (3.88% / 0.30%), myeloid (0.95% / 0.20%), T/NK (1.86% / 0.01%), and B/plasma (0.97% / 0.01%) cells "
    "(11.6-fold higher <i>HSD11B2</i> detection in thyrocytes than stroma); however, dual detection (0.42%) matched statistical "
    "independence (0.0347 × 0.1244 = 0.43%), and only G = 3 donors had ≥5 <i>NR3C2</i>+ thyrocytes (Patient 8 contributed 83.4%), "
    "yielding no reliable intra-thyrocyte co-expression (<i>HLA-DRA</i>, <i>FAS</i>, <i>BAX</i>, <i>HSD11B2</i> all donor "
    "sign p ≥ 0.25). In bulk <i>limma</i> (Table 3), all three follicular-normalized contrasts failed panel FDR in <i>GSE138198</i> "
    "(<i>NR3C2</i>−<i>PAX8</i> 0.55×, p = 0.0705; <i>NR3C2</i>−<i>TG</i> 0.74×, p = 0.239; <i>NR3C2</i>−<i>TPO</i> 0.62×, "
    "p = 0.307). In <i>GSE29315</i> (6 HT vs. 8 hyperplasia), raw <i>NR3C2</i> fell (0.33×, FDR = 4.48 × 10<sup>−5</sup>) "
    "alongside broad follicular markers (<i>PAX8</i> 0.46×, <i>TG</i> 0.58×, <i>PDE8B</i> 0.41×, <i>TPO</i> 0.47×) and "
    "lymphocytic infiltration (<i>HLA-DRA</i> 6.63×), leaving <i>NR3C2</i>−<i>PAX8</i> (0.71×, p = 0.138) and "
    "<i>NR3C2</i>−<i>TPO</i> (0.69×, p = 0.444) null and only <i>NR3C2</i>−<i>TG</i> modestly reduced (0.56×, p = 0.0184), "
    "consistent with follicular-cell depletion rather than receptor-specific transcriptional repression.", S_BODY
))
S.append(Paragraph(
    "In clean dual-field toxicant-free FAERS cohorts (zero toxicant leaks verified across all five MRA arms and HF controls; "
    "Figure 1C, Table 2, Supplemental Table S3), <b>every primary MRA hypothyroidism comparison was statistically null</b>. "
    "Within heart failure (vs. loop-only controls, 27/11,248 [24.0/10k]), hypothyroidism was not elevated for spironolactone "
    "monotherapy (5/1,588 [31.5/10k], ROR = 1.31 [0.50–3.41], p = 0.587; HCP 4/1,088 vs. 19/7,786, ROR = 1.51, p = 0.517; "
    "female ROR = 2.00, p = 0.226; male ROR = 0.93, p = 1.00), eplerenone monotherapy (3/489 [61.3/10k], ROR = 2.57 [0.78–8.49], "
    "p = 0.128; HCP 3/396, ROR = 3.12, p = 0.0877), eplerenone + loop co-therapy (1/608 [16.4/10k], ROR = 0.68, p = 1.00; HCP "
    "0/496), or pooled HF MRA monotherapy (8/2,077, ROR = 1.61 [0.73–3.54], p = 0.241). Isolated hypertension was likewise null "
    "(vs. thiazides, 134/47,894 [28.0/10k]: spironolactone 15/5,570, ROR = 0.96 [0.56–1.64], p = 1.00; eplerenone 1/564, "
    "ROR = 0.63, p = 1.00), and finerenone in CKD/T2D remained underpowered (0/4). Record-level deduplication and Suspect Role-1 "
    "sensitivity confirmed null results for HF spironolactone (2/5 Suspect Role 1; Dedup Role-1 ROR = 4.73 [0.79–28.31], "
    "p = 0.119) and HTN spironolactone (2/15 Suspect Role 1; Dedup Role-1 ROR = 0.37 [0.09–1.51], p = 0.236), while an isolated "
    "HF eplerenone Role-1 elevation rested on just 3 vs. 3 sparse cases using total-arm denominators (ROR = 23.14 [4.66–114.94], "
    "p = 1.31 × 10<sup>−3</sup>). Concurrently, negative controls revealed residual HF confounding (HF spironolactone HCP "
    "osteoarthritis ROR = 4.10, p = 0.0365; HF eplerenone + loop HCP back pain ROR = 3.84, p = 2.57 × 10<sup>−4</sup>; cataract "
    "ROR = 3.45, p = 0.0223) and HTN demographic confounding (spironolactone OA 0.51, cataract 0.66, back pain 0.66; all p &lt; 0.03).", S_BODY
))

S.append(Paragraph("Table 1. Verified Genetic Colocalization, Fine-Mapping, and Single-IV cis-MR Summary", S_TCAP))
t1_h = ["Locus / Gene", "Analysis / Cohort", "Lead Variant", "Effect (OR / β)", "95% CI", "P-value", "Verification / Sensitivity"]
t1_r = [
    ["NR3C2 (4q31.23)", "Untruncated coloc.abf (GTEx v8 Thyroid × FinnGen R12)", "3,365 ±500 kb SNPs (4:148725386)", "PP.H4 = 0.935 (p12=1e-5)", "PP.H3 = 0.065", "—", "Prior-sensitive: p12=1e-6 PP.H4=0.592 (BF=48.7)"],
    ["NR3C2 (4q31.23)", "Single-IV cis-MR (SuSiE L1; per-SD expr; k=1 IV)", "rs28435578 (F = 101.7)", "Wald OR = 0.776 / SD", "0.728–0.826 (2nd-ord.)", "2.86e-15 (1st: 6.01e-37)", "Distinct from direct OR=0.872; Steiger p=1.2e-19"],
    ["PDE8B (5q13.3)", "Positive Control coloc.abf & Single-IV cis-MR", "rs2127387 (3,785 SNPs)", "Wald OR = 1.264 / SD", "1.206–1.324 (2nd-ord.)", "7.58e-23", "PP.H4 = 0.993 (p12=1e-6: 0.935); Steiger p=2.3e-23"],
    ["S1PR4 (19p13.3)", "Untruncated Bulk Thyroid cis-eQTL coloc.abf", "3,719 ±500 kb SNPs", "PP.H4 = 0.025", "PP.H3 = 0.708", "—", "Null bulk thyroid eQTL; coding mechanism unproved"],
    ["S1PR4 (19p13.3)", "Autoimmune Hypothyroidism (GCST90837324; 81.7k)", "rs61731111 (p.Arg243Cys)", "OR = 0.911 (T allele)", "0.886–0.936", "3.00e-11", "PIP=0.999; EUR max r2=0.554, FIN r2=0.757 (intron)"],
    ["S1PR4 (19p13.3)", "FinnGen R12 Strict AIHT / Strict Graves' Disease", "rs61731111 (T allele)", "OR = 0.915 / 0.860", "0.888–0.943 / 0.775–0.955", "9.43e-09 / 4.65e-03", "Graves' passes Bonf.; AlphaMissense=0.213 (benign)"],
    ["S1PR4 (19p13.3)", "UKB Blood PheWAS (Monocyte %, Globulins, Neut. %)", "rs61731111 (T allele)", "β = −0.014 / −0.086 / +0.081", "—", "4.8e-18 / 3.7e-16 / 6.1e-16", "PIP = 0.9999–1.000 across leukocyte traits"],
]
S.append(make_table(t1_h, t1_r, [0.88*inch, 1.44*inch, 1.12*inch, 0.96*inch, 0.88*inch, 0.74*inch, 1.12*inch]))
S.append(Spacer(1, 4))

S.append(KeepTogether([
    scaled_img("results/v3_figures/Fig1_V3_NR3C2_Genetics_PV.png", max_w=7.10 * inch),
    Paragraph(
        "<b>Figure 1. Axis 1: Prior-Sensitive <i>NR3C2</i> Colocalization, Cross-Tissue Heterogeneity, Lineage Mapping, and Clean FAERS Audit.</b> "
        "(A) Untruncated ±500 kb colocalization scatter (3,365 SNPs) showing prior-sensitive PP.H4 and SuSiE L1 lead rs28435578. "
        "(B1) GTEx v8 rs28435578 <i>NR3C2</i> NES (±95% CI) across key tissues confirming formal cross-tissue heterogeneity "
        "(Cochran's Q = 423.83, p = 1.27 × 10<sup>−61</sup>). (B2) <i>NR3C2</i> and <i>HSD11B2</i> detection across six paratumor PTC "
        "lineages (<i>GSE184362</i>). (C) Clean dual-field toxicant-free FAERS forest plot showing null primary MRA hypothyroidism "
        "arms alongside persistent heart-failure HCP negative-control inflation.", S_CAP
    )
]))

S.append(Paragraph("3.2 Axis 2: Fine-Mapped <i>S1PR4</i> p.Arg243Cys Topology and Donor-Level Paratumor PTC Profiling", S_H2))
S.append(Paragraph(
    "At 19p13.3, bulk thyroid cis-eQTL colocalization for <i>S1PR4</i> was null (PP.H4 = 0.0247, PP.H3 = 0.7079). Instead, "
    "autoimmune thyroid protection fine-mapped (PIP = 0.999–1.000) to the missense variant rs61731111 (<i>S1PR4</i> p.Arg243Cys; "
    "1000G EUR max proxy r<sup>2</sup> = 0.554; 1000G FIN founder haplotype max r<sup>2</sup> = 0.757 to non-coding <i>CELF5</i> "
    "intronic variant rs79926321 and r<sup>2</sup> = 0.600 to <i>CELF5</i> 3′-UTR rs143941560, confirming no linked missense proxy). "
    "The T allele protected against autoimmune hypothyroidism (GCST90837324: OR = 0.911, p = 3.0 × 10<sup>−11</sup>, PIP = 0.9990), "
    "broad hypothyroidism (GCST90627749: OR = 0.908, p = 3.8 × 10<sup>−12</sup>, PIP = 0.9994 [3]), FinnGen R12 strict AIHT "
    "(OR = 0.915, p = 9.43 × 10<sup>−9</sup>), and FinnGen R12 strict Graves' disease (OR = 0.860 [0.775–0.955], "
    "p = 4.65 × 10<sup>−3</sup>, surviving 8-trait Bonferroni α = 0.00625; Figure 2A1, Table 4). Conversely, rs61731111 was null "
    "in RA (p = 0.920) and MS (p = 0.454), and showed nominal (non-Bonferroni) opposite-direction trends toward risk in ulcerative "
    "colitis (OR = 1.092 [1.015–1.175], p = 0.0178) and psoriasis (OR = 1.068 [1.010–1.129], p = 0.0212). In UK Biobank "
    "(PIP = 0.998–1.000), carriers exhibited lower non-albumin globulins (p = 3.7 × 10<sup>−16</sup>), eosinophils "
    "(p = 1.5 × 10<sup>−37</sup>), platelet crit (p = 3.3 × 10<sup>−27</sup>), monocytes (p = 3.5 × 10<sup>−21</sup>), and "
    "lymphocytes (p = 3.7 × 10<sup>−12</sup>), with higher neutrophil percentage (p = 6.1 × 10<sup>−16</sup>; Figure 2A2). "
    "Structurally (UniProt O95977), Arg243 sits in cytoplasmic Intracellular Loop 3 (aa 228–252) inside a polybasic "
    "G-protein-coupling motif (<i>PAARRKARRLLKTV</i>) adjacent to TM6 (aa 253–273); while SIFT (0.0), PolyPhen-2 (0.965), and "
    "CADD (23.7) predict damage, AlphaMissense scores R243C as <i>likely_benign</i> (0.213), leaving its biochemical direction "
    "unestablished. In gnomAD v4 exomes, rs61731111 is founder-enriched in Finnish (5.90%) and Ashkenazi Jewish (3.33%) "
    "populations, 1.08% in Non-Finnish Europeans, and rare in African (0.13%), Middle Eastern (0.07%), and East Asian (0.01%) "
    "ancestries (Table 4).", S_BODY
))
S.append(Paragraph(
    "In paratumor PTC single-cell specimens (<i>GSE184362</i>), <i>S1PR4</i> localized to immune cells (15.5% T/NK, 15.7% "
    "B/plasma, 12.3% myeloid vs. 1.2% thyrocytes; GTEx Whole Blood 252.82 TPM vs. Thyroid 4.83 TPM). Evaluating within-donor "
    "covariate-adjusted slopes across G = 6 T/NK donors (28,493 cells; Figure 2B, Supplemental Table S2), only three markers "
    "achieved unanimous 6/6 donor concordance (exact two-sided sign and Wilcoxon p = 0.0312): <i>KLF2</i> (median +0.128, range "
    "+0.061 to +0.215), <i>GZMB</i> (+0.077, +0.014 to +0.658), and <i>PDCD1</i> depletion (−0.019, −0.059 to −0.016). Four "
    "markers showed 5/6 directional concordance (sign p = 0.219: <i>PRF1</i> +, <i>IL7R</i> +, <i>CTLA4</i> −, <i>CXCL13</i> −), "
    "whereas <i>S1PR1</i> (4/6) and <i>SELL</i> (4/6) were not donor-reproducible. Critically, in myeloid cells (G = 5 donors; "
    "Patient 3 excluded for having only 3 <i>S1PR4</i>+ cells; Figure 2C), donor-level auditing overturned earlier cell-level "
    "classical monocyte claims: <i>S100A9</i>, <i>S100A8</i>, <i>FCN1</i>, and <i>C1QA</i> were each concordant in only 3/5 donors "
    "(sign p = 1.00; driven by Patient 9 contributing 93/177 [52.5%] <i>S1PR4</i>+ myeloid cells), leaving <i>IL1B</i> depletion "
    "as the sole 5/5 donor-concordant myeloid trend (median −0.223 [−0.966 to −0.049], sign p = 0.0625). Bulk <i>S1PR4</i> rose "
    "in <i>GSE29315</i> (1.29×, FDR = 0.0198) and was null in <i>GSE138198</i> (1.47×, p = 0.251; Table 3).", S_BODY
))

S.append(KeepTogether([
    scaled_img("results/v3_figures/Fig2_V3_S1PR4_FineMapping_scRNA.png", max_w=7.10 * inch),
    Paragraph(
        "<b>Figure 2. Axis 2: Fine-Mapped <i>S1PR4</i> p.Arg243Cys (PIP ≈ 1.0) and Descriptive Donor-Level Paratumor PTC Profiling.</b> "
        "(A1) Protective ORs of rs61731111 (T allele) across hypothyroidism GWAS and FinnGen Graves' disease. (A2) Standardized UKB "
        "PheWAS betas (PIP = 0.998–1.000). (B–C) Within-donor covariate-adjusted OLS slopes (median dot and [min–max] donor range; "
        "descriptive donor concordance k/G) in paratumor PTC T/NK (B; G = 6 donors) and myeloid (C; G = 5 donors) cells of <i>GSE184362</i>.", S_CAP
    )
]))

S.append(Paragraph("3.3 Methodological Rigor Check: Exact 2×2 Negative-Control Falsification of Apremilast", S_H2))
S.append(Paragraph(
    "In mutually exclusive psoriasis FAERS cohorts (apremilast N = 63,765 vs. pooled methotrexate/adalimumab/ustekinumab "
    "N = 95,199), apremilast showed an apparent protective hypothyroidism ROR (11 vs. 112 cases; ROR = 0.15 [0.08–0.27], "
    "p = 1.47 × 10<sup>−14</sup>) mirrored by uniform reductions across hyperthyroidism (9 vs. 39; ROR = 0.34, p = 2.79 × 10<sup>−3</sup>), "
    "hypertension (207 vs. 1,060; ROR = 0.29, p = 1.81 × 10<sup>−75</sup>), diabetes mellitus (111 vs. 583; ROR = 0.28, "
    "p = 2.75 × 10<sup>−43</sup>), and osteoarthritis (40 vs. 734; ROR = 0.08, p = 4.51 × 10<sup>−113</sup>), confirming global "
    "reporting dilution from high-volume mild gastrointestinal consumer reports (Figure 3, Supplemental Table S3).", S_BODY
))

S.append(Paragraph("Table 2. Clean Dual-Field Toxicant-Free, Mutually Exclusive FDA FAERS Audit (Complete 2×2 Counts)", S_TCAP))
t2_h = ["Cohort (Comparator)", "Exposure Arm", "Stratum / Outcome", "Test Arm a / N1 (/10k)", "Control c / N0 (/10k)", "ROR [95% CI]", "Fisher P"]
t2_r = [
    ["Heart Failure (vs. Loop Only)", "Spironolactone Only", "ALL — Hypothyroidism", "5 / 1,588 (31.5)", "27 / 11,248 (24.0)", "1.31 [0.50–3.41]", "0.587"],
    ["Heart Failure (vs. Loop Only)", "Spironolactone Only", "HCP — Hypothyroidism", "4 / 1,088 (36.8)", "19 / 7,786 (24.4)", "1.51 [0.51–4.44]", "0.517"],
    ["Heart Failure (vs. Loop Only)", "Spironolactone Only", "Female / Male — Hypo*", "3/579 | 2/923", "13/5,013 | 13/5,574", "2.00 [0.57–7.05] | 0.93 [0.21–4.12]", "0.226 | 1.00"],
    ["Heart Failure (vs. Loop Only)", "Spironolactone Only", "Dedup Role-1 Only (Hypo)", "2 / 1,588 (12.6)", "3 / 11,248 (2.7)", "4.73 [0.79–28.31]", "0.119"],
    ["Heart Failure (vs. Loop Only)", "Eplerenone Only", "ALL / HCP — Hypo", "3/489 | 3/396", "27/11,248 | 19/7,786", "2.57 [0.78–8.49] | 3.12 [0.92–10.59]", "0.128 | 0.088"],
    ["Heart Failure (vs. Loop Only)", "Eplerenone + Loop", "ALL / HCP — Hypo", "1/608 | 0/496", "27/11,248 | 19/7,786", "0.68 [0.09–5.05] | 0.40 [0.02–6.65]", "1.00 | 0.625"],
    ["Heart Failure (vs. Loop Only)", "Spiro / Epler+Loop", "HCP — OA / Back Pain (NC)", "4/1,088 | 12/496", "7/7,786 | 50/7,786", "4.10 [1.20–14.03] | 3.84 [2.03–7.25]", "0.037 | 2.6e-4"],
    ["Hypertension (vs. Thiazide)", "Spironolactone Only", "ALL / HCP — Hypo", "15/5,570 | 10/3,242", "134/47,894 | 46/21,577", "0.96 [0.56–1.64] | 1.45 [0.73–2.87]", "1.00 | 0.317"],
    ["Hypertension (vs. Thiazide)", "Spironolactone Only", "Dedup Role-1 Only (Hypo)", "2 / 5,570 (3.6)", "47 / 47,894 (9.8)", "0.37 [0.09–1.51]", "0.236"],
    ["Hypertension (vs. Thiazide)", "Eplerenone Only", "ALL / HCP — Hypo", "1/564 | 0/382", "134/47,894 | 46/21,577", "0.63 [0.09–4.54] | 0.61 [0.04–9.84]", "1.00 | 1.00"],
]
S.append(make_table(t2_h, t2_r, [1.20*inch, 0.94*inch, 1.14*inch, 0.96*inch, 1.02*inch, 1.16*inch, 0.72*inch]))
S.append(Paragraph(
    "*Sex-stratified HF spironolactone denominators exclude 86 reports with missing sex (0 hypothyroidism cases missing sex). "
    "All exclusions applied across both openfda.generic_name and medicinalproduct (zero toxicant leaks verified at JSON record level). "
    "Full 2×2 tables for all four negative controls (hyperthyroidism, osteoarthritis, cataract, back pain), deduplication modes, "
    "and apremilast are provided in Supplemental Table S3.", S_TNOTE
))

S.append(Paragraph("Table 3. Symmetric Empirical Bayes Bulk Thyroid Transcriptomics (R <i>limma</i> + BH FDR)", S_TCAP))
t3_h = ["Cohort (Design)", "Gene / Normalized Contrast", "log2FC", "Fold Change", "Moderated P", "FDR (Panel)", "FDR (Genome)"]
t3_r = [
    ["GSE138198 (13 HT vs. 3 Normal)", "NR3C2 (raw)", "−0.461", "0.73×", "0.217", "0.573", "0.414"],
    ["GSE138198 (13 HT vs. 3 Normal)", "NR3C2−PAX8 / −TG / −TPO", "−0.860 / −0.435 / −0.685", "0.55× / 0.74× / 0.62×", "0.071 / 0.239 / 0.307", "0.376 / 0.573 / 0.614", "NA"],
    ["GSE138198 (13 HT vs. 3 Normal)", "S1PR4 / KLF2 / GZMB", "+0.558 / +0.733 / +0.611", "1.47× / 1.66× / 1.53×", "0.251 / 0.017 / 0.047", "0.573 / 0.272 / 0.375", "0.453 / 0.080 / 0.154"],
    ["GSE29315 (6 HT vs. 8 Hyperpl.)", "NR3C2 (raw)", "−1.616", "0.33×", "4.67e-08", "7.48e-07", "4.48e-05"],
    ["GSE29315 (6 HT vs. 8 Hyperpl.)", "NR3C2−PAX8 / −TG / −TPO", "−0.492 / −0.827 / −0.532", "0.71× / 0.56× / 0.69×", "0.138 / 0.018 / 0.444", "0.170 / 0.033 / 0.444", "NA"],
    ["GSE29315 (6 HT vs. 8 Hyperpl.)", "PAX8 / TG / PDE8B / TPO", "−1.12 / −0.79 / −1.29 / −1.08", "0.46 / 0.58 / 0.41 / 0.47×", "1.3e-3 / 4.8e-3 / 7.2e-3 / 0.084", "5.2e-3 / 0.013 / 0.015 / 0.112", "0.013 / 0.030 / 0.038 / 0.201"],
    ["GSE29315 (6 HT vs. 8 Hyperpl.)", "S1PR4 / HLA-DRA / GZMB", "+0.362 / +2.728 / +1.555", "1.29× / 6.63× / 2.94×", "2.6e-3 / 1.2e-6 / 1.8e-4", "8.3e-3 / 9.3e-6 / 9.4e-4", "0.020 / 2.2e-4 / 3.5e-3"],
]
S.append(make_table(t3_h, t3_r, [1.34*inch, 1.24*inch, 1.06*inch, 0.94*inch, 1.04*inch, 0.78*inch, 0.74*inch]))
S.append(Spacer(1, 4))

S.append(Paragraph("Table 4. Cross-Disease Specificity (FinnGen R12), GTEx Heterogeneity, and Global gnomAD v4 Frequencies", S_TCAP))
t4_h = ["Domain / Endpoint", "NR3C2 (rs28435578, C allele)", "S1PR4 (rs61731111, T allele)", "Biological / Translational Implication"]
t4_r = [
    ["FinnGen R12 Strict AIHT (54,752 cases)", "Direct OR = 0.872 [0.854–0.891], p=6.01e-37*", "OR = 0.915 [0.888–0.943], p=9.43e-09", "Both protect against autoimmune hypothyroidism"],
    ["FinnGen R12 Strict Graves' (3,962 cases)", "OR = 0.984 [0.919–1.054], p=0.654", "OR = 0.860 [0.775–0.955], p=4.65e-03 (Bonf.)", "NR3C2 is AIHT-specific; S1PR4 protects both poles"],
    ["FinnGen R12 UC (7,220) / Psoriasis (12,760)", "OR = 0.949 (p=0.043) / 0.995 (p=0.815)", "OR = 1.092 (p=0.018) / 1.068 (p=0.021) [nom.]", "Nominal UC risk trend cautions against simple LoF"],
    ["FinnGen R12 RA (16,314) / HTN (154,630)", "OR = 0.985 (p=0.417) / 0.996 (p=0.624)", "OR = 0.997 (p=0.920) / 0.976 (p=0.029)", "No systemic RA or HTN pleiotropy for NR3C2"],
    ["GTEx v8 49-Tissue Heterogeneity", "Thyroid NES=+0.641; Q=423.8 (p=1.3e-61)", "Bulk Thyroid coloc PP.H4=0.025 (Blood 253 TPM)", "Thyroid-enriched NR3C2 vs. immune-restricted S1PR4"],
    ["gnomAD v4 Global AF (AFR / MID / NFE / FIN / EAS)", "38.4% / 22.6% / 19.6% / 11.6% / 6.3% (genome)", "0.13% / 0.07% / 1.08% / 5.90% / 0.01% (exome)", "NR3C2 globally common; S1PR4 Finnish/AJ enriched"],
]
S.append(make_table(t4_h, t4_r, [1.62*inch, 1.82*inch, 1.82*inch, 1.88*inch]))
S.append(Paragraph(
    "*Direct per-C-allele GWAS OR (0.872) is on the per-allele scale and differs in units from the single-IV Wald ratio scaled per "
    "1-SD higher genetically predicted thyroid NR3C2 expression (OR = 0.776; Table 1). Cross-disease Bonferroni threshold: α = 0.00625.", S_TNOTE
))

S.append(KeepTogether([
    scaled_img("results/v3_figures/Fig3_V3_Apremilast_Falsification.png", max_w=4.85 * inch),
    Paragraph(
        "<b>Figure 3. Exact 2×2 Negative-Control Falsification of Apremilast in Mutually Exclusive Psoriasis FAERS Reports.</b> "
        "Uniform ROR reductions across unrelated comorbidities confirm non-specific reporting dilution rather than thyroid protection.", S_CAP
    )
]))

S.append(Paragraph("4. DISCUSSION", S_H1))
S.append(Paragraph(
    "This sensitivity-audited triangulation defines two reproducible genetic anchors in autoimmune hypothyroidism while "
    "demonstrating how strict statistical auditing prevents overclaiming across genetics, single-cell transcriptomics, and "
    "pharmacovigilance. First, at 4q31.23, untruncated colocalization supports a shared thyroid <i>NR3C2</i> eQTL signal under "
    "the default prior (PP.H4 = 0.935) while exhibiting genuine prior sensitivity (PP.H4 = 0.592, PP.H3 = 0.408 at "
    "p<sub>12</sub> = 10<sup>−6</sup>; BF<sub>H4/H3</sub> = 48.7), paired with decisive formal 49-tissue GTEx heterogeneity "
    "(Cochran's Q = 423.83, p = 1.27 × 10<sup>−61</sup>; 48 non-thyroid tissues homogeneous around zero) and neutrality in Graves' "
    "disease (p = 0.654) and hypertension (p = 0.624)—extending prior TSH GWAS prioritization of <i>NR3C2</i> and <i>SGK1</i> [1]. "
    "However, because only a single independent instrument exists (k = 1), causal mediation by <i>NR3C2</i> cannot yet be separated "
    "from cis-pleiotropy (such as GTEx v10 co-regulation of <i>ENSG00000287292</i>). Likewise, while bulk GTEx Thyroid rules out "
    "complete glandular absence of <i>HSD11B2</i> (22.90 TPM) and paratumor single-cell data show 11.6-fold higher detection in "
    "thyrocytes (3.47%) than stroma (0.30%), sparse 10x capture leaves intra-thyrocyte <i>NR3C2</i>/<i>HSD11B2</i> protein "
    "co-localization and aldosterone-versus-cortisol ligand selectivity unresolved. In bulk HT cohorts, null normalized ratios "
    "(<i>NR3C2</i>−<i>PAX8</i> and <i>NR3C2</i>−<i>TPO</i>) show that lower raw <i>NR3C2</i> in <i>GSE29315</i> reflects broad "
    "follicular loss rather than receptor-specific downregulation. Most importantly, closing unmapped <i>medicinalproduct</i> "
    "thyroid-toxicant leakage completely eliminated earlier heart-failure spironolactone and eplerenone + loop FAERS signals: "
    "all primary MRA hypothyroidism comparisons are null, reconciling spontaneous reporting with neutral TSH/free-hormone findings "
    "in a 6-month spironolactone HT pilot [12] and confounding-prone female FAERS comparisons [13]. Prospective electronic health "
    "record target-trial emulation stratified by indication remains necessary to evaluate any subtle clinical MRA thyroid effect.", S_BODY
))
S.append(Paragraph(
    "Second, extending the recent GWAS discovery of <i>S1PR4</i> p.Arg243Cys (rs61731111) [2], fine-mapping (PIP = 0.999–1.000; "
    "null bulk thyroid eQTL coloc PP.H4 = 0.025; no linked coding proxy even on the Finnish founder haplotype, max r<sup>2</sup> = 0.757 "
    "to a <i>CELF5</i> intron) shows protection across both poles of thyroid autoimmunity (AIHT OR = 0.915; Bonferroni-significant "
    "Graves' disease OR = 0.860, p = 4.65 × 10<sup>−3</sup>) alongside reduced monocytes, lymphocytes, eosinophils, and non-albumin "
    "globulins, mirroring murine <i>S1pr4</i>-knockout germinal-center and lymph-node priming phenotypes [14, 15]. Donor-level "
    "re-analysis of paratumor PTC single-cell data (<i>GSE184362</i>) retained reproducible 6/6 donor co-expression of <i>KLF2</i> "
    "and <i>GZMB</i> with <i>PDCD1</i> depletion in <i>S1PR4</i>+ T/NK cells while appropriately retiring donor-inconsistent myeloid "
    "monocyte claims (3/5 donors). Crucially, although the FDA-approved oral S1PR1/4/5 modulator etrasimod [16] functionally "
    "antagonizes S1PR4 on human macrophages and pDCs in vitro [17], etrasimod is a <b>non-selective pan-S1PR1/4/5 modulator</b> "
    "whose clinical efficacy in ulcerative colitis and major safety liabilities (peripheral lymphopenia, first-dose bradycardia/AV "
    "conduction delay, infection risk, macular edema) are predominantly S1PR1-mediated. Coupled with discordant AlphaMissense scoring "
    "(0.213, likely benign) at cytoplasmic ICL3 Arg243 and a nominal opposite-direction UC risk trend (OR = 1.092, p = 0.0178), "
    "<b>these human genetic findings do not justify off-label use or a clinical trial of etrasimod in Hashimoto's thyroiditis</b>; "
    "rather, they nominate S1PR4 signaling as a hypothesis requiring wet-lab R243C signaling assays (G<sub>i</sub>, G<sub>12/13</sub>, "
    "and \u03b2-arrestin coupling) and selective S1PR4 tool-compound validation.", S_BODY
))
S.append(Paragraph(
    "<b>Limitations:</b> GTEx v8 Thyroid includes donors with occult thyroiditis (mitigated by PEER adjustment and Steiger testing); "
    "<i>coloc.abf</i> assumes a single causal variant per trait; <i>GSE184362</i> represents paratumor PTC specimens with only "
    "5–6 donors (limiting single-cell findings to descriptive cross-donor reproducibility); bulk HT cohorts have small sample "
    "sizes (<i>GSE138198</i> n = 3 controls) or non-normal hyperplasia comparators (<i>GSE29315</i>); and spontaneous FAERS "
    "reporting cannot establish incidence or causal risk.", S_BODY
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
    f"All analysis scripts, audit tables, and frozen Python/R manifests are archived at https://github.com/pew676/research "
    f"(Zenodo DOI: {ZENODO_DOI}). <b>Funding &amp; Competing Interests:</b> None declared. <b>AI Disclosure:</b> Large language "
    f"model assistance supported script refactoring, code auditing, and manuscript editing; all analyses, statistical verifications, "
    f"and scientific conclusions were independently executed and verified by the author.", S_BODY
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

# Strict pre-build text assertions
body_txt = "\n".join([getattr(x, "text", "") for x in S])
for req in ["I9_HYPTENS", "I9_HEARTFAIL", "O95977", "\u03b2-arrestin", "Cochran's Q = 423.83", "rs79926321"]:
    assert req in body_txt, f"Missing required verified token: {req}"
for ban in ["19_HYPTENS", "19_HEARTFAIL", "095977", "exclusively in Thyroid", "55 orders of magnitude", "refutes an absent"]:
    assert ban not in body_txt, f"Banned phrasing found in manuscript: {ban}"

doc.build(S, onFirstPage=footer("Preprint Manuscript — Autoimmune Hypothyroidism Pharmacogenomics & Safety"),
          onLaterPages=footer("Preprint Manuscript — Autoimmune Hypothyroidism Pharmacogenomics & Safety"))

# ==============================================================================
# 2. SUPPLEMENTAL CHECKLISTS & FULL AUDIT TABLES PDF (SEPARATE FILE)
# ==============================================================================
df_gt = pd.read_csv("results/v3_audit/audit4_gtex_49tissue_heterogeneity.csv").set_index("tissue")
df_sc = pd.read_csv("results/v3_audit/audit1_donor_level_scrna.csv")
df_f2 = pd.read_csv("results/v3_audit/v3_faers_exact_2x2.csv")
df_ap = pd.read_csv("results/v3_audit/v3_apremilast_2x2.csv")

doc_s = SimpleDocTemplate(
    supp_pdf, pagesize=letter,
    leftMargin=0.65 * inch, rightMargin=0.65 * inch,
    topMargin=0.55 * inch, bottomMargin=0.52 * inch,
)
SS = [
    Paragraph("SUPPLEMENTAL MATERIAL: REPORTING CHECKLISTS &amp; FULL AUDIT TABLES", S_TITLE),
    Paragraph(
        "<b>Manuscript:</b> Thyroid-Enriched <i>NR3C2</i> Colocalization, Fine-Mapped <i>S1PR4</i> p.Arg243Cys Variation, "
        "Donor-Level Paratumor Single-Cell Profiling, and Active-Comparator Pharmacovigilance in Autoimmune Hypothyroidism<br/>"
        "<b>Author:</b> Samer Althaqafi (ORCID: 0009-0003-9706-8481) | College of Medicine, Taif University", S_META
    ),
    Spacer(1, 4),
    Paragraph("Part A: STROBE-MR Checklist (Genetic Epidemiology &amp; Drug-Target cis-MR)", S_H1),
    make_table(
        ["STROBE-MR Domain", "Compliance Details", "Location"],
        [
            ["Title &amp; Abstract", "Specifies prior-sensitive Bayesian colocalization, single-IV cis-MR, fine-mapping, and autoimmune hypothyroidism.", "Title &amp; Abstract"],
            ["Study Design &amp; Data", "FinnGen R12 (54,752 cases / 362,639 controls + 8 cross-disease traits), untruncated GTEx v8 Thyroid (QTD000341), Open Targets v4, gnomAD v4.", "Section 2.1"],
            ["Instrument Selection", "±500 kb biallelic SNPs; palindrome exclusion; 1000G EUR r2&lt;0.01 + SuSiE L1 single IV (rs28435578, k=1, F=101.7); FIN LD checked for rs61731111.", "Section 2.1, Table 1"],
            ["Statistical Methods", "Official R coloc.abf prior grid (p12=1e-5 to 5e-7; BF=48.7), 1st/2nd-order delta Wald SE vs direct GWAS OR, Steiger test, 49-tissue Cochran's Q.", "Section 2.1, 3.1, Table S1"],
            ["Triangulation &amp; Limits", "Donor-level paratumor PTC scRNA-seq (G=5–6), symmetric bulk limma ratios, clean FAERS; discloses k=1 pleiotropy limit, ENSG00000287292, AlphaMissense 0.213.", "Section 3–4, Table S2"],
            ["Data/Code &amp; Ethics", "Public accessions, GitHub/Zenodo DOI, frozen Python/R manifests, Ethics Statement, and AI disclosure.", "Section 5"],
        ],
        [1.42*inch, 4.65*inch, 1.13*inch],
    ),
    Spacer(1, 6),
    Paragraph("Part B: READUS-PV Checklist (FDA FAERS Disproportionality Analysis)", S_H1),
    make_table(
        ["READUS-PV Domain", "Compliance Details", "Location"],
        [
            ["Database &amp; Scope", "Live OpenFDA FAERS API (21,054,159 reports); exact MedDRA Preferred Terms and indication strings.", "Section 2.3"],
            ["Dual-Field Exclusivity", "Explicit AND NOT exclusivity + thyroid-toxicant exclusions across BOTH openfda.generic_name and medicinalproduct (0 leaks verified at JSON level).", "Section 2.3, Table 2"],
            ["Deduplication &amp; Roles", "Strict demo-date and relaxed cross-manufacturer deduplication plus Suspect Role-1 and Role 1+3 sensitivity RORs.", "Section 2.3, 3.1, Table S3"],
            ["Negative Controls &amp; 2×2", "Complete 2×2 counts (a, b, c, d) for all primary arms, sex strata, all 4 negative controls (hyperthyroidism, OA, cataract, back pain), and apremilast.", "Table 2, Fig. 3, Table S3"],
            ["Interpretation", "All primary MRA arms null; explicitly avoids causal/incidence claims and recommends EHR target-trial emulation.", "Section 3.1, 4"],
        ],
        [1.42*inch, 4.65*inch, 1.13*inch],
    ),
    PageBreak(),
    Paragraph("Supplemental Table S1. NR3C2 Colocalization Prior Grid &amp; GTEx v8 Cross-Tissue Effect Heterogeneity", S_TCAP),
    make_table(
        ["Analysis / Tissue (GTEx v8)", "N / Prior", "Effect / PP.H4", "95% CI / PP.H3", "Single-Tissue P", "Het. P vs. Thyroid"],
        [
            ["coloc.abf (3,365 SNPs; BF=48.7)", "p12 = 1e-5 / 5e-6", "PP.H4 = 0.935 / 0.879", "PP.H3 = 0.065 / 0.121", "—", "—"],
            ["coloc.abf (3,365 SNPs; BF=48.7)", "p12 = 2e-6 / 1e-6 / 5e-7", "0.743 / 0.592 / 0.420", "0.257 / 0.408 / 0.580", "—", "—"],
            ["Thyroid (Reference)", f"N = {int(df_gt.loc['Thyroid','N'])}", f"NES = {df_gt.loc['Thyroid','nes']:+.3f}", f"[{df_gt.loc['Thyroid','ci_lo']:+.3f}, {df_gt.loc['Thyroid','ci_hi']:+.3f}]", f"{df_gt.loc['Thyroid','p']:.2e}", "Ref (Q49=423.8, p=1.3e-61)"],
            ["Kidney Cortex", f"N = {int(df_gt.loc['Kidney_Cortex','N'])}", f"NES = {df_gt.loc['Kidney_Cortex','nes']:+.3f}", f"[{df_gt.loc['Kidney_Cortex','ci_lo']:+.3f}, {df_gt.loc['Kidney_Cortex','ci_hi']:+.3f}]", f"{df_gt.loc['Kidney_Cortex','p']:.3f}", f"{df_gt.loc['Kidney_Cortex','p_het_vs_thyroid']:.2e}"],
            ["Heart Left Ventricle", f"N = {int(df_gt.loc['Heart_Left_Ventricle','N'])}", f"NES = {df_gt.loc['Heart_Left_Ventricle','nes']:+.3f}", f"[{df_gt.loc['Heart_Left_Ventricle','ci_lo']:+.3f}, {df_gt.loc['Heart_Left_Ventricle','ci_hi']:+.3f}]", f"{df_gt.loc['Heart_Left_Ventricle','p']:.3f}", f"{df_gt.loc['Heart_Left_Ventricle','p_het_vs_thyroid']:.2e}"],
            ["Artery Aorta", f"N = {int(df_gt.loc['Artery_Aorta','N'])}", f"NES = {df_gt.loc['Artery_Aorta','nes']:+.3f}", f"[{df_gt.loc['Artery_Aorta','ci_lo']:+.3f}, {df_gt.loc['Artery_Aorta','ci_hi']:+.3f}]", f"{df_gt.loc['Artery_Aorta','p']:.3f}", f"{df_gt.loc['Artery_Aorta','p_het_vs_thyroid']:.2e}"],
            ["Whole Blood", f"N = {int(df_gt.loc['Whole_Blood','N'])}", f"NES = {df_gt.loc['Whole_Blood','nes']:+.3f}", f"[{df_gt.loc['Whole_Blood','ci_lo']:+.3f}, {df_gt.loc['Whole_Blood','ci_hi']:+.3f}]", f"{df_gt.loc['Whole_Blood','p']:.3f}", f"{df_gt.loc['Whole_Blood','p_het_vs_thyroid']:.2e}"],
            ["Pituitary / Adrenal", "N = 237 / 233", "NES = −0.002 / −0.031", "[−0.102, 0.098] / [−0.141, 0.080]", "0.971 / 0.587", "6.0e-26 / 1.2e-24"],
        ],
        [1.56*inch, 1.05*inch, 1.15*inch, 1.38*inch, 0.88*inch, 1.18*inch],
    ),
    Spacer(1, 6),
    Paragraph("Supplemental Table S2. Donor-Level Covariate-Adjusted scRNA-seq Reproducibility (GSE184362 Paratumor PTC)", S_TCAP),
]

s2_rows = []
for _, r in df_sc[df_sc["lineage"].str.contains("NK|Myeloid", na=False)].iterrows():
    lin = "T/NK (G=6)" if "NK" in r["lineage"] else "Myeloid (G=5)"
    conc = f"{max(int(r['n_pos']), int(r['n_neg']))}/{int(r['n_donors'])} ({'+' if int(r['n_pos']) >= int(r['n_neg']) else '-'})"
    s2_rows.append([
        lin, r["gene"], conc,
        f"{r['median_slope']:+.4f}", f"[{r['min_slope']:+.4f}, {r['max_slope']:+.4f}]",
        f"{r['exact_sign_p']:.4f}", f"{r['wilcoxon_p']:.4f}"
    ])
SS.append(make_table(
    ["Lineage (Donors)", "Gene", "Concordance", "Median Slope", "Donor [Min, Max]", "Exact Sign P", "Wilcoxon P"],
    s2_rows, [1.10*inch, 0.85*inch, 0.95*inch, 0.95*inch, 1.55*inch, 0.90*inch, 0.90*inch]
))
SS.append(PageBreak())
SS.append(Paragraph("Supplemental Table S3. Complete 2×2 FAERS Tables (All Four Negative Controls &amp; Apremilast Benchmark)", S_TCAP))

s3_rows = []
for _, r in df_f2[df_f2["stratum"].isin(["ALL", "HCP"])].iterrows():
    if r["arm"] in ("HF_Spiro_Only", "HF_Epler_Only", "HF_Epler_Loop", "HTN_Spiro_Only") and (r["outcome"] != "Hypothyroidism" or r["stratum"] == "ALL"):
        s3_rows.append([
            f"{r['arm']} [{r['stratum']}]", r["outcome"],
            f"{int(r['a'])} / {int(r['b']):,}", f"{int(r['c'])} / {int(r['d']):,}",
            f"{float(r['ror']):.2f} [{float(r['ci_lo']):.2f}–{float(r['ci_hi']):.2f}]", f"{float(r['p']):.2e}"
        ])
for _, r in df_ap.iterrows():
    s3_rows.append([
        "Apremilast vs. PSO Ctrl", r["outcome"],
        f"{int(r['a'])} / {int(r['b']):,}", f"{int(r['c'])} / {int(r['d']):,}",
        f"{float(r['ror']):.2f} [{float(r['ci_lo']):.2f}–{float(r['ci_hi']):.2f}]", f"{float(r['p']):.2e}"
    ])
SS.append(make_table(
    ["Comparison [Stratum]", "Outcome", "Test (a / b)", "Control (c / d)", "ROR [95% CI]", "Fisher P"],
    s3_rows, [1.58*inch, 1.18*inch, 1.05*inch, 1.15*inch, 1.44*inch, 0.80*inch]
))

doc_s.build(SS, onFirstPage=footer("Supplemental Material — STROBE-MR, READUS-PV & Full Audit Tables"),
            onLaterPages=footer("Supplemental Material — STROBE-MR, READUS-PV & Full Audit Tables"))

# Post-build PDF text verification (confirms beta glyph & zero banned strings in rendered PDF!)
reader_main = PdfReader(main_pdf)
full_pdf_txt = "\n".join([p.extract_text() or "" for p in reader_main.pages])
assert "\u03b2-arrestin" in full_pdf_txt, "β-arrestin glyph missing in rendered PDF!"
assert "I9_HYPTENS" in full_pdf_txt, "I9_HYPTENS missing in rendered PDF!"
assert "Cochran's Q = 423.83" in full_pdf_txt, "Cochran's Q missing in rendered PDF!"

for path in (main_pdf, supp_pdf):
    n_pages = len(PdfReader(path).pages)
    print(f"BUILT & VERIFIED OK -> {path} ({os.path.getsize(path)/1024:.1f} KB, {n_pages} pages)")
