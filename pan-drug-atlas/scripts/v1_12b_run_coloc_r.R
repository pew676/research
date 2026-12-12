#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
in_tsv <- args[1]
out_json_tsv <- args[2]
sample_n_eqtl <- as.numeric(args[3])
case_prop <- as.numeric(args[4])
total_n_gwas <- as.numeric(args[5])

dt <- fread(in_tsv)
if (nrow(dt) < 50) {
  stop(paste("Too few harmonized SNPs:", nrow(dt)))
}

p12_grid <- c(1e-5, 5e-6, 2e-6, 1e-6, 5e-7)
p1 <- 1e-4
p2 <- 1e-4

d_gwas <- list(
  snp = dt$snp,
  beta = dt$beta_gwas,
  varbeta = dt$se_gwas^2,
  type = "cc",
  s = case_prop,
  N = total_n_gwas,
  MAF = dt$maf
)
d_eqtl <- list(
  snp = dt$snp,
  beta = dt$beta_eqtl,
  varbeta = dt$se_eqtl^2,
  type = "quant",
  N = sample_n_eqtl,
  MAF = dt$maf
)

rows <- lapply(p12_grid, function(p12) {
  res <- suppressWarnings(coloc.abf(dataset1 = d_gwas, dataset2 = d_eqtl, p1 = p1, p2 = p2, p12 = p12))
  s <- res$summary
  pp_h4 <- as.numeric(s["PP.H4.abf"])
  pp_h3 <- as.numeric(s["PP.H3.abf"])
  ns <- as.numeric(s["nsnps"])
  bf_h4_h3 <- if (pp_h3 > 0) (pp_h4 / pp_h3) * ((ns - 1) * p1 * p2 / p12) else NA_real_
  data.table(
    p12 = p12,
    nsnps = ns,
    PP_H0 = as.numeric(s["PP.H0.abf"]),
    PP_H1 = as.numeric(s["PP.H1.abf"]),
    PP_H2 = as.numeric(s["PP.H2.abf"]),
    PP_H3 = pp_h3,
    PP_H4 = pp_h4,
    BF_H4_H3 = bf_h4_h3
  )
})
out_dt <- rbindlist(rows)
fwrite(out_dt, out_json_tsv, sep = "\t")
