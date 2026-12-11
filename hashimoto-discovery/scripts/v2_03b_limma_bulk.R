suppressPackageStartupMessages({
  library(limma)
  library(data.table)
})

targets <- c("NR3C2", "NR3C2_minus_PAX8", "NR3C2_minus_TG", "NR3C2_minus_TPO",
             "S1PR4", "S1PR1", "KLF2", "FCN1", "IL1B", "GZMB", "HLA-DRA",
             "HSD11B2", "HSD11B1", "PAX8", "TG", "TPO", "PDE8B")

all_res <- list()
for (gse in c("GSE138198", "GSE29315")) {
  ph <- fread(sprintf("results/v2_audit/%s_pheno.csv", gse))
  if (nrow(ph) < 4 || sum(ph$group == "HT") < 2 || sum(ph$group == "Ctrl") < 2) {
    cat(sprintf("SKIPPING %s: insufficient matched samples (HT=%d, Ctrl=%d)\n", gse, sum(ph$group == "HT"), sum(ph$group == "Ctrl")))
    next
  }
  ex <- fread(sprintf("results/v2_audit/%s_gene_expr.csv", gse))
  genes <- ex[[1]]
  mat <- as.matrix(ex[, -1, with = FALSE])
  rownames(mat) <- genes
  mat <- mat[, ph$geo_accession, drop = FALSE]

  grp <- factor(ph$group, levels = c("Ctrl", "HT"))
  design <- model.matrix(~ grp)
  is_ratio <- grepl("^NR3C2_minus_", rownames(mat))

  fit_g <- eBayes(lmFit(mat[!is_ratio, , drop = FALSE], design))
  tt_g  <- topTable(fit_g, coef = "grpHT", number = Inf, sort.by = "none")
  tt_g$gene <- rownames(tt_g)
  tt_g$FDR_genomewide <- tt_g$adj.P.Val

  sub_g <- tt_g[tt_g$gene %in% targets, c("gene", "logFC", "AveExpr", "t", "P.Value", "FDR_genomewide")]
  if (sum(is_ratio) > 0) {
    fit_r <- lmFit(mat[is_ratio, , drop = FALSE], design)
    se_r  <- fit_r$sigma * fit_r$stdev.unscaled[, "grpHT"]
    t_r   <- fit_r$coefficients[, "grpHT"] / se_r
    p_r   <- 2 * pt(-abs(t_r), df = fit_r$df.residual)
    tt_r  <- data.frame(
      gene = rownames(mat)[is_ratio],
      logFC = fit_r$coefficients[, "grpHT"],
      AveExpr = rowMeans(mat[is_ratio, , drop = FALSE], na.rm = TRUE),
      t = t_r,
      P.Value = p_r,
      FDR_genomewide = NA_real_,
      stringsAsFactors = FALSE
    )
    sub_all <- rbind(sub_g, tt_r)
  } else {
    sub_all <- sub_g
  }
  sub_all$FDR_panel <- p.adjust(sub_all$P.Value, method = "BH")
  sub_all$fold_change <- 2^sub_all$logFC
  sub_all$cohort <- gse
  sub_all$n_HT <- sum(grp == "HT")
  sub_all$n_Ctrl <- sum(grp == "Ctrl")
  all_res[[gse]] <- sub_all
}

out <- rbindlist(all_res, fill = TRUE)
out[, `:=`(
  logFC = round(logFC, 3),
  fold_change = round(fold_change, 2),
  AveExpr = round(AveExpr, 2),
  t = round(t, 2),
  P.Value = sprintf("%.2e", P.Value),
  FDR_panel = sprintf("%.2e", FDR_panel),
  FDR_genomewide = ifelse(is.na(FDR_genomewide), "NA", sprintf("%.2e", FDR_genomewide))
)]
fwrite(out, "results/v2_audit/v2_bulk_limma_results.csv")
cat("\n=== OFFICIAL R limma BULK REPLICATION (GSE138198 & GSE29315) ===\n")
print(out[, .(cohort, n_HT, n_Ctrl, gene, logFC, fold_change, P.Value, FDR_panel, FDR_genomewide)])
