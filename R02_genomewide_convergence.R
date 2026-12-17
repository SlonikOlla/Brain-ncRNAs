R <- "revision_20261210/R01_strandedness"
OUT <- file.path(R, "results/Convergence")

lnc_types <- c(
  "lncRNA", "lincRNA", "antisense",
  "processed_transcript", "sense_intronic",
  "sense_overlapping", "3prime_overlapping_ncRNA",
  "bidirectional_promoter_lncRNA",
  "macro_lncRNA", "non_coding"
)

read_de <- function(path) {
  x <- read.delim(path, check.names=FALSE)
  x$gene_id <- sub("\\.[0-9]+$", "", x$gene_id)

  stopifnot(!anyDuplicated(x$gene_id))
  stopifnot(all(c("gene_id", "gene_biotype",
                 "base_mean", "log2FC", "FDR") %in% names(x)))

  x[, c("gene_id", "gene_biotype",
        "base_mean", "log2FC", "FDR")]
}

modes <- c("Salmon", "standard",
           "nonoverlapping", "nonoverlapping90")

merged <- list()

for (mode in modes) {

  if (mode == "Salmon") {
    f <- read_de(paste0(
      "GSE163044/results/primary/",
      "GSE163044_neocortex_minus_posterior_brainstem.tsv"))
    d <- read_de(paste0(
      "GSE286147/results/primary/",
      "GSE286147_aNE_minus_pNE.tsv"))
  } else {
    f <- read_de(file.path(
      R, "results/Fetal", paste0(mode, "_DE.tsv")))
    d <- read_de(file.path(
      R, "results/D2", paste0(mode, "_DE.tsv")))
  }

  x <- merge(f, d, by="gene_id",
             suffixes=c("_fetal", "_D2"))

  x <- x[
    is.finite(x$log2FC_fetal) &
    is.finite(x$log2FC_D2) &
    is.finite(x$FDR_fetal) &
    is.finite(x$FDR_D2), ]

  stopifnot(all(
    x$gene_biotype_fetal == x$gene_biotype_D2,
    na.rm=TRUE))

  x$class <- ifelse(
    x$gene_biotype_fetal == "protein_coding",
    "protein_coding",
    ifelse(x$gene_biotype_fetal %in% lnc_types,
           "lncRNA", "other"))

  x$concordant <- (
    x$log2FC_fetal * x$log2FC_D2 > 0
  )

  x$joint_strong <- (
    x$FDR_fetal < 0.05 &
    x$FDR_D2 < 0.05 &
    abs(x$log2FC_fetal) >= 1 &
    abs(x$log2FC_D2) >= 1
  )

  merged[[mode]] <- x

  write.table(
    x, file.path(OUT, paste0(mode, "_merged.tsv")),
    sep="\t", quote=FALSE, row.names=FALSE
  )
}

common <- Reduce(
  intersect, lapply(merged, function(x) x$gene_id)
)

summarize <- function(x, mode, universe, cls, subset) {

  if (cls != "all")
    x <- x[which(x$class == cls), ]

  if (subset == "joint_strong")
    x <- x[x$joint_strong, ]

  n <- nrow(x)

  pp <- sum(x$log2FC_fetal > 0 &
            x$log2FC_D2 > 0)

  nn <- sum(x$log2FC_fetal < 0 &
            x$log2FC_D2 < 0)

  pn <- sum(x$log2FC_fetal > 0 &
            x$log2FC_D2 < 0)

  np <- sum(x$log2FC_fetal < 0 &
            x$log2FC_D2 > 0)

  n_nonzero <- pp + nn + pn + np

  expected <- if (n_nonzero > 0) {
    ((pp+pn)*(pp+np) + (nn+np)*(nn+pn)) /
      n_nonzero^2
  } else NA_real_

  data.frame(
    mode=mode,
    universe=universe,
    class=cls,
    subset=subset,
    n=n,
    spearman=if(n>2)
      suppressWarnings(cor(
        x$log2FC_fetal, x$log2FC_D2,
        method="spearman")) else NA_real_,
    anterior_both=pp,
    posterior_both=nn,
    fetal_anterior_D2_posterior=pn,
    fetal_posterior_D2_anterior=np,
    zero_effect=n-n_nonzero,
    concordant=pp+nn,
    concordance_pct=if(n_nonzero>0)
      100*(pp+nn)/n_nonzero else NA_real_,
    expected_pct_from_margins=100*expected
  )
}

ans <- list()

for (mode in modes) {
  for (universe in c("method_specific", "common")) {

    x <- merged[[mode]]

    if (universe == "common")
      x <- x[x$gene_id %in% common, ]

    for (cls in c("all", "protein_coding", "lncRNA")) {
      for (subset in c("all_tested", "joint_strong")) {

        ans[[length(ans)+1]] <- summarize(
          x, mode, universe, cls, subset
        )
      }
    }
  }
}

res <- do.call(rbind, ans)

write.table(
  res, file.path(OUT, "R02_convergence_summary.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE
)

writeLines(
  sort(common),
  file.path(OUT, "common_gene_universe.txt")
)

cat("\n===== COMMON GENE UNIVERSE =====\n")
cat(length(common), "genes\n")

cat("\n===== CONVERGENCE SUMMARY =====\n")
print(res, row.names=FALSE, digits=4)

cat("\n===== JOINTLY STRONG LNCRNAS =====\n")

for (mode in modes) {
  x <- merged[[mode]]
  x <- x[which(x$class == "lncRNA" &
               x$joint_strong), ]

  write.table(
    x,
    file.path(OUT, paste0(mode, "_joint_strong_lncRNAs.tsv")),
    sep="\t", quote=FALSE, row.names=FALSE
  )

  cat(mode, ":",
      nrow(x), "jointly strong;",
      sum(x$concordant), "concordant\n")
}

cat("\n===== R02.1a COMPLETE =====\n")
