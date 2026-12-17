suppressPackageStartupMessages(library(GenomicRanges))

O <- "developmental_memory"
A <- "GSE286146/results"

p <- read.delim(gzfile(file.path(
 O,"metadata/Published_ATAC_D2.tsv.gz")))

s <- read.delim(file.path(
 A,"D2_aNE_pNE_union_peaks.saf"))

d <- read.delim(file.path(
 A,"D2_ATAC_edgeR_aNE_vs_pNE.tsv"),
 row.names=1)

d$GeneID <- rownames(d)
d <- merge(d,s,by="GeneID")

pg <- GRanges(p$Chr,IRanges(p$Start,p$End))
dg <- GRanges(d$Chr,IRanges(d$Start,d$End))

h <- findOverlaps(pg,dg,ignore.strand=TRUE)

i <- queryHits(h)
j <- subjectHits(h)

ov <- width(pintersect(pg[i],dg[j]))

keep <- ov/width(pg[i]) >= 0.5 &
        ov/width(dg[j]) >= 0.5

i <- i[keep]
j <- j[keep]

unique_pair <- !duplicated(i) &
 !duplicated(i,fromLast=TRUE) &
 !duplicated(j) &
 !duplicated(j,fromLast=TRUE)

i <- i[unique_pair]
j <- j[unique_pair]

x <- data.frame(
 published_ID=p$ID[i],
 our_ID=d$GeneID[j],
 chr=p$Chr[i],
 start=p$Start[i],
 end=p$End[i],
 published_LFC=p$log2FoldChange[i],
 published_SE=p$lfcSE[i],
 published_FDR=p$padj[i],
 our_LFC=d$logFC[j],
 our_P=d$PValue[j],
 our_FDR=d$FDR[j]
)

summarize <- function(z,label){
 z <- z[is.finite(z$published_LFC) &
        is.finite(z$our_LFC),]

 data.frame(
  group=label,
  n=nrow(z),
  Pearson=cor(z$published_LFC,z$our_LFC),
  Spearman=cor(z$published_LFC,z$our_LFC,
               method="spearman"),
  agreement=mean(sign(z$published_LFC)==
                 sign(z$our_LFC)),
  median_published_abs_LFC=median(abs(z$published_LFC)),
  median_our_abs_LFC=median(abs(z$our_LFC)),
  our_nominal_P05=sum(z$our_P<0.05,na.rm=TRUE),
  our_FDR05=sum(z$our_FDR<0.05,na.rm=TRUE)
 )
}

sig <- !is.na(x$published_FDR) &
       x$published_FDR<0.05

res <- rbind(
 summarize(x,"All_matched"),
 summarize(x[sig,],"Published_significant"),
 summarize(x[sig & abs(x$published_LFC)>=1,],
           "Published_significant_2fold")
)

cat("\n===== MATCHING =====\n")
cat("Published peaks:",nrow(p),"\n")
cat("Our tested peaks:",nrow(d),"\n")
cat("One-to-one matches:",nrow(x),"\n")

cat("\n===== BENCHMARK =====\n")
print(res,digits=4,row.names=FALSE)

write.table(x,file.path(
 O,"results/M04_published_D2_matched.tsv"),
 sep="\t",quote=FALSE,row.names=FALSE)

write.table(res,file.path(
 O,"results/M04_published_D2_benchmark.tsv"),
 sep="\t",quote=FALSE,row.names=FALSE)
