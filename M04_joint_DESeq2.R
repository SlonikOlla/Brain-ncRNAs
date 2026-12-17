suppressPackageStartupMessages(library(DESeq2))

O <- "developmental_memory"
A <- "GSE286146"

fc <- read.delim(
 file.path(O,"results/M04_published_peak_counts.tsv"),
 skip=1,check.names=FALSE
)

cts <- as.matrix(fc[,-(1:6)])
rownames(cts) <- fc$Geneid
colnames(cts) <- sub(
 "\\.dedup.sorted.bam$","",
 basename(colnames(cts))
)

d2 <- read.delim(
 file.path(A,"metadata/D2_ATAC_runs.tsv"),
 header=FALSE,
 col.names=c("run","lineage","replicate")
)

d4 <- read.delim(
 file.path(A,"metadata/D4_ATAC_runs.tsv")
)

meta <- rbind(
 data.frame(
  run=d2$run,
  group=paste0("D2_",d2$lineage)
 ),
 data.frame(
  run=d4$run,
  group=paste("D4",d4$region,d4$lineage,sep="_")
 )
)

stopifnot(ncol(cts)==24)
stopifnot(!anyDuplicated(meta$run))
stopifnot(setequal(meta$run,colnames(cts)))

rownames(meta) <- meta$run
meta <- meta[colnames(cts),,drop=FALSE]
meta$group <- factor(meta$group)

print(table(meta$group))

fit <- function(counts,metadata,label){

 metadata$group <- droplevels(metadata$group)

 keep <- rowSums(counts)>=10
 counts <- counts[keep,,drop=FALSE]

 cat("\n===== MODEL:",label,"=====\n")
 cat("Peaks:",nrow(counts),"\n")

 dds <- DESeqDataSetFromMatrix(
  countData=counts,
  colData=metadata,
  design=~group
 )

 dds <- DESeq(dds)

 contrasts <- list(
  D2=c("group","D2_aNE","D2_pNE"),
  D4_Forebrain=c(
   "group","D4_Telencephalon_aNE",
   "D4_Telencephalon_pNE"),
  D4_Midbrain=c(
   "group","D4_Midbrain_aNE",
   "D4_Midbrain_pNE"),
  D4_Hindbrain=c(
   "group","D4_Hindbrain_aNE",
   "D4_Hindbrain_pNE")
 )

 for(nm in names(contrasts)){
  cc <- contrasts[[nm]]

  if(!all(cc[-1] %in% levels(metadata$group)))
   next

  for(filtering in c(FALSE,TRUE)){
   r <- as.data.frame(results(
    dds,contrast=cc,
    independentFiltering=filtering,
    alpha=0.05
   ))

   r$ID <- rownames(r)

   cat("\n",label,nm,
       "Independent filtering:",filtering,"\n")
   cat("Tested:",sum(!is.na(r$padj)),"\n")
   cat("FDR05:",sum(r$padj<0.05,na.rm=TRUE),"\n")
   cat("FDR05_2fold:",
       sum(r$padj<0.05 &
           abs(r$log2FoldChange)>=1,na.rm=TRUE),"\n")

   write.table(
    r,file.path(O,"results",paste0(
     "M04_",label,"_",nm,"_IF",filtering,".tsv")),
    sep="\t",quote=FALSE,row.names=FALSE
   )
  }
 }

 saveRDS(dds,file.path(
  O,"results",paste0("M04_",label,"_dds.rds")
 ))
}

i <- grepl("^D2_",meta$group)

fit(cts[,i,drop=FALSE],
    meta[i,,drop=FALSE],"Separate")

fit(cts,meta,"Joint")

cat("\n===== COMPLETE =====\n")
