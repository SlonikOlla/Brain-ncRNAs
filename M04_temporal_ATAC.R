suppressPackageStartupMessages(library(GenomicRanges))

A <- "GSE286146/results"
O <- "developmental_memory/results"

d2 <- read.delim(file.path(A,
 "D2_ATAC_edgeR_aNE_vs_pNE.tsv"),row.names=1)
d2$D2_ID <- rownames(d2)

saf <- read.delim(file.path(A,
 "D2_aNE_pNE_union_peaks.saf"))

d2 <- merge(d2,saf,by.x="D2_ID",by.y="GeneID")
g2 <- GRanges(d2$Chr,IRanges(d2$Start,d2$End))

regions <- c("Telencephalon","Midbrain","Hindbrain")
p <- NULL

for(r in regions){
 z <- read.delim(file.path(A,
  paste0("D4_ATAC_",r,"_aNE_vs_pNE.tsv")))
 z <- z[,c("GeneID","logFC","PValue")]
 names(z)[2:3] <- paste0(r,c("_LFC","_P"))
 p <- if(is.null(p)) z else merge(p,z,by="GeneID")
}

lfc <- as.matrix(p[,paste0(regions,"_LFC")])
pv <- as.matrix(p[,paste0(regions,"_P")])

pp <- ifelse(lfc>0,pv/2,1-pv/2)
pn <- ifelse(lfc<0,pv/2,1-pv/2)

p$FDR_persistence <- p.adjust(
 pmin(1,2*pmin(apply(pp,1,max),
                apply(pn,1,max))),"BH")

p$D4_mean_LFC <- rowMeans(lfc)
p$D4_direction <- ifelse(apply(lfc>0,1,all),1,
                   ifelse(apply(lfc<0,1,all),-1,0))

p$persistent <- p$FDR_persistence<0.05 &
 p$D4_direction!=0 & apply(abs(lfc),1,min)>=0.5

bed <- read.delim(file.path(A,
 "D4_union_peak_IDs.bed"),header=FALSE)
names(bed) <- c("chr","start","end","GeneID")

p <- merge(p,bed,by="GeneID")
g4 <- GRanges(p$chr,IRanges(p$start+1,p$end))

h <- findOverlaps(g2,g4,ignore.strand=TRUE)
q <- queryHits(h)
s <- subjectHits(h)

ov <- width(pintersect(g2[q],g4[s]))

keep <- ov/width(g2[q])>=0.5 &
        ov/width(g4[s])>=0.5

q <- q[keep]
s <- s[keep]
ov <- ov[keep]

# Retain unambiguous one-to-one matches.
unique_match <- !duplicated(q) &
 !duplicated(q,fromLast=TRUE) &
 !duplicated(s) &
 !duplicated(s,fromLast=TRUE)

q <- q[unique_match]
s <- s[unique_match]

m <- cbind(
 d2[q,c("D2_ID","logFC","PValue","FDR")],
 p[s,]
)

names(m)[2:4] <- c("D2_LFC","D2_P","D2_FDR")

m$direction_agreement <-
 sign(m$D2_LFC)==sign(m$D4_mean_LFC)

m$D2_aligned_LFC <-
 m$D2_LFC*sign(m$D4_mean_LFC)

write.table(m,file.path(O,"M04_D2_D4_matched_peaks.tsv"),
 sep="\t",quote=FALSE,row.names=FALSE)

cat("\n===== MATCHING SUMMARY =====\n")
cat("D2 tested peaks:",nrow(d2),"\n")
cat("D4 tested peaks:",nrow(p),"\n")
cat("One-to-one matches:",nrow(m),"\n")
cat("Persistent D4 peaks matched:",
 sum(m$persistent),"of",sum(p$persistent),"\n")

for(group in c(TRUE,FALSE)){
 z <- m[m$persistent==group,]

 cat("\n===== D4 PERSISTENT:",group,"=====\n")
 cat("N:",nrow(z),"\n")
 cat("Direction agreement:",
     mean(z$direction_agreement),"\n")
 cat("Median aligned D2 LFC:",
     median(z$D2_aligned_LFC),"\n")
 cat("Spearman rho:",
     cor(z$D2_LFC,z$D4_mean_LFC,
         method="spearman"),"\n")
}

cat("\n===== PERSISTENT LNCRNA PROMOTERS =====\n")

a <- read.delim(file.path(O,
 "M04_promoter_peak_details.tsv"))

a <- a[a$category=="Strong_persistence",]

b <- merge(a[,c("gene_symbol","GeneID","concordant")],
 m[,c("GeneID","D2_ID","D2_LFC","D2_P","D2_FDR",
      "D4_mean_LFC","direction_agreement")],
 by="GeneID",all.x=TRUE)

print(b,row.names=FALSE,digits=4)

write.table(b,file.path(O,
 "M04_persistent_promoter_temporal.tsv"),
 sep="\t",quote=FALSE,row.names=FALSE)

cat("\n===== M04.7 COMPLETE =====\n")
