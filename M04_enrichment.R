x <- read.delim(
 "developmental_memory/results/M04_gene_ATAC_summary.tsv"
)

gtf <- read.delim(
 gzfile("GSE163044/ref/gencode.v50.annotation.gtf.gz"),
 header=FALSE,comment.char="#",quote=""
)

gtf <- gtf[gtf$V3=="gene",]
gtf$id <- sub("\\.[0-9]+$","",
 sub('.*gene_id "([^"]+)".*',"\\1",gtf$V9))
gtf$name <- sub('.*gene_name "([^"]+)".*',"\\1",gtf$V9)

hox <- gtf[grepl("^HOX[ABCD][0-9]+$",gtf$name),]
g <- gtf[match(x$gene_id,gtf$id),]
stopifnot(!anyNA(g$id))

x$HOX_distance <- sapply(seq_len(nrow(g)),function(i){
 h <- hox[hox$V1==g$V1[i],]
 if(!nrow(h)) return(Inf)
 min(pmax(0,h$V4-g$V5[i],g$V4[i]-h$V5))
})

x$strong <- x$category=="Strong_persistence"

out <- list()

for(cmp in unique(x$compartment)){
 for(distance in c(0,1000000)){
  z <- x[x$compartment==cmp & x$n_tested>0,]

  if(distance>0)
   z <- z[z$HOX_distance>distance,]

  tab <- table(
   factor(z$strong,levels=c(TRUE,FALSE)),
   factor(z$has_concordant,levels=c(TRUE,FALSE))
  )

  f <- fisher.test(tab,alternative="greater")

  cat("\n====",cmp,"HOX exclusion:",distance,"====\n")
  print(tab)
  print(f)

  out[[length(out)+1]] <- data.frame(
   compartment=cmp,
   HOX_exclusion_bp=distance,
   strong_positive=tab[1,1],
   strong_negative=tab[1,2],
   other_positive=tab[2,1],
   other_negative=tab[2,2],
   odds_ratio=unname(f$estimate),
   p_value=f$p.value
  )
 }
}

out <- do.call(rbind,out)
out$FDR <- p.adjust(out$p_value,"BH")

write.table(out,
 "developmental_memory/results/M04_enrichment.tsv",
 sep="\t",quote=FALSE,row.names=FALSE)

print(out,row.names=FALSE)
