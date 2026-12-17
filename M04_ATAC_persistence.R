suppressPackageStartupMessages(library(GenomicRanges))

A <- "GSE286146/results"
O <- "developmental_memory/results"

strip <- function(x) sub("\\.[0-9]+$", "", x)

x <- read.delim(file.path(O,"M02_all_genes.tsv"))
x <- x[x$class=="lncRNA" & x$D2_strong,]
stopifnot(nrow(x)==97)

regions <- c("Telencephalon","Midbrain","Hindbrain")

p <- NULL

for (r in regions) {
  z <- read.delim(file.path(A,
    paste0("D4_ATAC_",r,"_aNE_vs_pNE.tsv")))

  z <- z[,c("GeneID","logFC","PValue","FDR")]
  names(z)[2:4] <- paste0(r,c("_LFC","_P","_FDR"))

  stopifnot(!anyDuplicated(z$GeneID))
  p <- if(is.null(p)) z else merge(p,z,by="GeneID")
}

lfc <- as.matrix(p[,paste0(regions,"_LFC")])
pv <- as.matrix(p[,paste0(regions,"_P")])

# Directional one-sided tests from signed QL contrasts.
pp <- ifelse(lfc>0,pv/2,1-pv/2)
pn <- ifelse(lfc<0,pv/2,1-pv/2)

# Intersection-union tests across three environments.
# Correct for considering both directions.
p$p_persistence <- pmin(1,2*pmin(
  apply(pp,1,max),apply(pn,1,max)))

p$FDR_persistence <- p.adjust(p$p_persistence,"BH")

p$direction <- ifelse(apply(lfc>0,1,all),1,
               ifelse(apply(lfc<0,1,all),-1,0))

p$minimum_abs_LFC <- apply(abs(lfc),1,min)

p$persistent <- p$FDR_persistence<0.05 &
                p$direction!=0 &
                p$minimum_abs_LFC>=0.5

bed <- read.delim(file.path(A,"D4_union_peak_IDs.bed"),
                  header=FALSE)
names(bed) <- c("chr","start","end","GeneID")

stopifnot(!anyDuplicated(bed$GeneID))

p <- merge(p,bed,by="GeneID")
stopifnot(nrow(p)==nrow(lfc))

pg <- GRanges(p$chr,IRanges(p$start+1,p$end))

gtf <- read.delim(
  gzfile("GSE163044/ref/gencode.v50.annotation.gtf.gz"),
  header=FALSE,comment.char="#",quote="")

gtf <- gtf[gtf$V3=="gene",]

gtf$id <- strip(sub('.*gene_id "([^"]+)".*',
                    "\\1",gtf$V9))

g <- gtf[match(x$gene_id,gtf$id),]
stopifnot(!anyNA(g$id))

tss <- ifelse(g$V7=="+",g$V4,g$V5)

intervals <- list(
  promoter=GRanges(g$V1,
    IRanges(pmax(1,tss-2000),tss+2000)),
  genebody=GRanges(g$V1,IRanges(g$V4,g$V5)),
  proximal50kb=GRanges(g$V1,
    IRanges(pmax(1,g$V4-50000),g$V5+50000))
)

summary_list <- list()

for (nm in names(intervals)) {

  h <- findOverlaps(intervals[[nm]],pg,
                    ignore.strand=TRUE)

  q <- queryHits(h)
  s <- subjectHits(h)

  detail <- cbind(
    x[q,c("gene_id","gene_symbol","category","D2_LFC")],
    p[s,]
  )

  detail$concordant <- detail$persistent &
    detail$direction==sign(detail$D2_LFC)

  write.table(detail,
    file.path(O,paste0("M04_",nm,"_peak_details.tsv")),
    sep="\t",quote=FALSE,row.names=FALSE)

  z <- x[,c("gene_id","gene_symbol","category","D2_LFC")]
  z$compartment <- nm

  z$n_tested <- tabulate(q,nbins=nrow(x))
  z$n_persistent <- tabulate(q[p$persistent[s]],
                             nbins=nrow(x))

  z$n_concordant <- tabulate(q[detail$concordant],
                             nbins=nrow(x))

  z$has_persistent <- z$n_persistent>0
  z$has_concordant <- z$n_concordant>0

  summary_list[[nm]] <- z
}

out <- do.call(rbind,summary_list)

write.table(out,file.path(O,"M04_gene_ATAC_summary.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

cat("\n===== GENOME-WIDE D4 ATAC =====\n")
cat("Tested peaks:",nrow(p),"\n")
cat("Persistent peaks:",sum(p$persistent),"\n")

cat("\n===== CHROMATIN PERSISTENCE BY RNA CATEGORY =====\n")

for(nm in names(intervals)) {
  z <- summary_list[[nm]]
  cat("\n",nm,"\n")
  print(aggregate(
    cbind(n_tested>0,has_persistent,has_concordant)~
    category,data=z,FUN=sum))
}

cat("\n===== SEVEN PERSISTENT LNCRNAS =====\n")

print(out[out$category=="Strong_persistence",
  c("gene_symbol","compartment","n_tested",
    "n_persistent","n_concordant")],
  row.names=FALSE)

cat("\n===== M04 INITIAL ANALYSIS COMPLETE =====\n")
