# Multi-Modal Pharmacogenomic, Single-Cell, and Pharmacovigilance Discovery in Hashimoto's Thyroiditis

Reproducible computational pipeline triangulating human genetics (FinnGen R12 strict autoimmune hypothyroidism, UK Biobank, GTEx v8), human thyroid single-cell RNA-seq (`GSE184362`, 50,666 cells), and active-comparator/negative-control FDA FAERS pharmacovigilance (21.05M reports).

## Key Discoveries
1. **Clinical Drug Safety (`NR3C2` / Mineralocorticoid Receptor Antagonists):** Thyroid *cis*-eQTL MR (`OR = 0.809`, `p = 5.59e-37`, `PP.H4 = 0.933`), 4.61× thyrocyte upregulation in `HLA-DRA+`/`HSD11B2-` Hashimoto's thyrocytes (`p = 1.04e-35`), and clean cardiovascular active-comparator FAERS proof (Spironolactone HCP-only `ROR = 2.01`, `p = 1.54e-4`; selective MRA Eplerenone HCP-only `ROR = 3.34`, `p = 1.21e-4`; all 4 negative controls `< 1.0`).
2. **Precision Repurposing (`S1PR4 R243C` → Etrasimod):** Damaging missense variant `rs61731111` (SIFT `0.0`, PolyPhen `0.965`, CADD `23.7`) protects against autoimmune hypothyroidism (`GCST90837324`, `p = 3.0e-11`), lowers circulating monocytes (`p = 4.8e-18`) and non-albumin globulins (`p = 3.7e-16`), and marks invading `S1PR1+/KLF2+/GZMB+` cytotoxic T cells (`2.82×`) and `FCN1+/IL1B+` inflammatory monocytes (`3.11×`) in Hashimoto's glands.
3. **Methodological Rigor Check:** Falsification of an initial Apremilast inverse signal via psoriasis-matched negative-control outcomes (`ROR = 0.10–0.30` across unrelated comorbidities), demonstrating non-specific GI reporting dilution.

## Repository Structure
- `scripts/` — End-to-end reproducible pipeline (`01` through `09`)
- `results/tables/` — Harmonized summary tables, DE matrices, and FAERS audits
- `results/figures/` — Publication-ready PNG and vector PDF figures (`Fig1`–`Fig3`)
