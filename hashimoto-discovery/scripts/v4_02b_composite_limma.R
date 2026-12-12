
suppressPackageStartupMessages(library(limma))
run_cohort <- function(expr_f, pheno_f, label) {
  ex <- read.csv(expr_f, row.names=1, check.names=FALSE)
  ph <- read.csv(pheno_f, stringsAsFactors=FALSE)
  # Align sample order
  samples <- intersect(colnames(ex), ph$geo_accession)
  ex <- as.matrix(ex[, samples, drop=FALSE])
  ph <- ph[match(samples, ph$geo_accession), ]
  # Add composite follicular contrasts
  foll3 <- colMeans(ex[c("PAX8", "TG", "TPO"), , drop=FALSE], na.rm=TRUE)
  foll4 <- colMeans(ex[c("PAX8", "TG", "TPO", "PDE8B"), , drop=FALSE], na.rm=TRUE)
  extra <- rbind(
    NR3C2_minus_PAX8 = ex["NR3C2", ] - ex["PAX8", ],
    NR3C2_minus_TG   = ex["NR3C2", ] - ex["TG", ],
    NR3C2_minus_TPO  = ex["NR3C2", ] - ex["TPO", ],
    NR3C2_minus_Foll3 = ex["NR3C2", ] - foll3,
    NR3C2_minus_Foll4 = ex["NR3C2", ] - foll4
  )
  # Fit limma on raw genes + empirical Bayes; fit contrast rows directly with limma
  grp <- factor(ph$group, levels=c("Ctrl", "HT"))
  des <- model.matrix(~ grp)
  fit_c <- eBayes(lmFit(extra, des))
  tt <- topTable(fit_c, coef="grpHT", number=Inf, sort.by="none")
  tt$contrast <- rownames(tt)
  tt$cohort <- label
  tt$fold_change <- round(2^tt$logFC, 3)
  # Also ordinary two-sample Welch t-test for exact sensitivity check
  tt$welch_p <- sapply(rownames(extra), function(rn) {
    t.test(extra[rn, grp=="HT"], extra[rn, grp=="Ctrl"])$p.value
  })
  return(tt[, c("cohort", "contrast", "logFC", "fold_change", "AveExpr", "t", "P.Value", "welch_p")])
}
out1 <- run_cohort("results/v2_audit/GSE138198_gene_expr.csv", "results/v2_audit/GSE138198_pheno.csv", "GSE138198")
out2 <- run_cohort("results/v2_audit/GSE29315_gene_expr.csv",  "results/v2_audit/GSE29315_pheno.csv",  "GSE29315")
res <- rbind(out1, out2)
write.csv(res, "results/v4_audit/v4_bulk_composite_follicular.csv", row.names=FALSE)
print(res, row.names=FALSE)
