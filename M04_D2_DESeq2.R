suppressPackageStartupMessages(library(DESeq2))

A <- "GSE286146/results"
O <- "developmental_memory/results"

fc <- read.delim(
 file.path(A,"D2_ATAC_featureCounts.txt"),
 skip=1,check.names=FALSE
)

ed <- read.delim(
 file.path(A,"D2_ATAC_edgeR_aNE_vs_pNE.tsv"),
 row.names=1
)

cts <- as.matrix(fc[,7:12])
rownames(cts) <- fc$Geneid
colnames(cts) <- sub(
 "\\.dedup.sorted.bam$","",
 basename(colnames(cts))
)

expected <- c(
 "SRR31934580","SRR31934575","SRR31934574",
 "SRR31934571","SRR31934570","SRR31934572"
)

stopifnot(identical(colnames(cts),expected))
stopifnot(all(rownames(ed) %in% rownames(cts)))

cts <- cts[rownames(ed),,drop=FALSE]

meta <- data.frame(
 lineage=factor(
  rep(c("aNE","pNE"),each=3),
  levels=c("pNE","aNE")
 ),
 row.names=colnames(cts)
)

cat("Peaks retained:",nrow(cts),"\n")
print(meta)

dds <- DESeqDataSetFromMatrix(
 countData=cts,
 colData=meta,
 design=~lineage
)

dds <- DESeq(dds,quiet=FALSE)

res <- results(
 dds,
 contrast=c("lineage","aNE","pNE"),
 independentFiltering=FALSE
)

x <- as.data.frame(res)
x$GeneID <- rownames(x)

cat("\n===== DESEQ2 RESULTS =====\n")
cat("Tested:",sum(!is.na(x$pvalue)),"\n")
cat("FDR < 0.05:",
 sum(x$padj<0.05,na.rm=TRUE),"\n")
cat("FDR < 0.05 and |LFC| >= 1:",
 sum(x$padj<0.05 &
 abs(x$log2FoldChange)>=1,na.rm=TRUE),"\n")

x$edgeR_LFC <- ed[x$GeneID,"logFC"]
x$edgeR_FDR <- ed[x$GeneID,"FDR"]

cat("\n===== DESEQ2 VERSUS EDGER =====\n")
cat("Spearman:",
 cor(x$log2FoldChange,x$edgeR_LFC,
 method="spearman",use="complete.obs"),"\n")

cat("Directional agreement:",
 mean(sign(x$log2FoldChange)==
 sign(x$edgeR_LFC),na.rm=TRUE),"\n")

cat("\n===== SIZE FACTORS =====\n")
print(sizeFactors(dds))

write.table(x,file.path(O,"M04_D2_DESeq2.tsv"),
 sep="\t",quote=FALSE,row.names=FALSE)

saveRDS(dds,file.path(O,"M04_D2_DESeq2_dds.rds"))

cat("\n===== COMPLETE =====\n")
