suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

genes <- c("NR3C2", "PDE8B", "S1PR4")
out_list <- list()

for (g in genes) {
  f <- sprintf("results/v2_audit/untruncated_harmonized_%s.tsv.gz", g)
  if (!file.exists(f)) next
  dt <- as.data.table(read.delim(gzfile(f), stringsAsFactors = FALSE, check.names = FALSE))
  dt <- dt[is.finite(eqtl_beta) & is.finite(eqtl_se) & is.finite(gwas_beta) & is.finite(gwas_se) & eqtl_se > 0 & gwas_se > 0]
  dt[, snp_id := paste0(chr, ":", pos)]
  dt <- dt[!duplicated(snp_id)]

  n_eqtl <- dt$n_eqtl[1]
  n_cases <- dt$n_gwas_cases[1]
  n_ctrls <- dt$n_gwas_ctrls[1]
  s_prop <- n_cases / (n_cases + n_ctrls)

  d1 <- list(
    beta = dt$eqtl_beta,
    varbeta = dt$eqtl_se^2,
    snp = dt$snp_id,
    position = dt$pos,
    type = "quant",
    N = n_eqtl,
    sdY = 1,
    MAF = pmin(pmax(dt$eqtl_maf, 1e-4), 0.5)
  )
  d2 <- list(
    beta = dt$gwas_beta,
    varbeta = dt$gwas_se^2,
    snp = dt$snp_id,
    position = dt$pos,
    type = "cc",
    N = n_cases + n_ctrls,
    s = s_prop,
    MAF = pmin(pmax(dt$gwas_eaf, 1e-4), 0.5)
  )

  res_std  <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
  res_cons <- coloc.abf(d1, d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-6)

  s_std  <- res_std$summary
  s_cons <- res_cons$summary
  res_snps <- as.data.table(res_std$results)
  top_snp <- res_snps[order(-SNP.PP.H4)][1]

  out_list[[g]] <- data.table(
    gene = g,
    n_snps_untruncated = nrow(dt),
    PP_H0 = round(as.numeric(s_std["PP.H0.abf"]), 4),
    PP_H1 = round(as.numeric(s_std["PP.H1.abf"]), 4),
    PP_H2 = round(as.numeric(s_std["PP.H2.abf"]), 4),
    PP_H3 = round(as.numeric(s_std["PP.H3.abf"]), 4),
    PP_H4_p12_1e5 = round(as.numeric(s_std["PP.H4.abf"]), 4),
    PP_H4_p12_1e6 = round(as.numeric(s_cons["PP.H4.abf"]), 4),
    top_coloc_snp = as.character(top_snp$snp),
    top_snp_PP_H4 = round(as.numeric(top_snp$SNP.PP.H4), 4)
  )
}

res_dt <- rbindlist(out_list)
fwrite(res_dt, "results/v2_audit/v2_official_coloc_abf.csv")
cat("\n=== OFFICIAL R coloc.abf ON COMPLETE UNTRUNCATED ±500kb LOCI ===\n")
print(res_dt)
