R <- "revision_20261210/R01_strandedness"
OUT <- file.path(R, "results/Convergence")

s <- read.delim(file.path(
  OUT, "R02_convergence_summary.tsv"))

s <- subset(s,
  universe == "method_specific" &
  subset == "joint_strong")

ans <- list()

for (m in unique(s$mode)) {

  l <- s[s$mode == m & s$class == "lncRNA", ]
  c <- s[s$mode == m & s$class == "protein_coding", ]

  direction <- matrix(c(
    l$anterior_both,
    l$fetal_anterior_D2_posterior,
    l$fetal_posterior_D2_anterior,
    l$posterior_both
  ), nrow=2, byrow=TRUE)

  specificity <- matrix(c(
    l$concordant, l$n-l$concordant,
    c$concordant, c$n-c$concordant
  ), nrow=2, byrow=TRUE)

  a <- fisher.test(direction, alternative="greater")
  b <- fisher.test(specificity, alternative="greater")

  ans[[m]] <- data.frame(
    mode=m,
    lnc_n=l$n,
    lnc_concordant=l$concordant,
    direction_OR=unname(a$estimate),
    direction_p=a$p.value,
    specificity_OR=unname(b$estimate),
    specificity_p=b$p.value
  )
}

res <- do.call(rbind, ans)
res$direction_FDR <- p.adjust(res$direction_p, "BH")
res$specificity_FDR <- p.adjust(res$specificity_p, "BH")

write.table(res,
  file.path(OUT, "R02_exact_tests.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)

print(res, row.names=FALSE)

x <- read.delim(file.path(
  OUT, "nonoverlapping90_joint_strong_lncRNAs.tsv"))

frozen <- scan("cis_analysis/15_lncRNA_ids.txt",
               what=character(), quiet=TRUE)

x$original_panel <- x$gene_id %in% frozen

ann <- read.delim(
  "GSE163044/results/gene_level/GENCODE_v50_gene_annotation.tsv")

ann$gene_id <- sub("\\.[0-9]+$", "", ann$gene_id)

x$gene_symbol <- ann$gene_symbol[
  match(x$gene_id, ann$gene_id)]

x <- x[order(!x$concordant, !x$original_panel), ]

cols <- c("gene_id", "gene_symbol",
          "log2FC_fetal", "log2FC_D2",
          "FDR_fetal", "FDR_D2",
          "concordant", "original_panel")

cat("\n===== ALL 26 STRINGENT LNCRNAS =====\n")
print(x[,cols], row.names=FALSE, digits=4)

write.table(x,
  file.path(OUT, "R02_stringent_lncRNA_inventory.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE)
