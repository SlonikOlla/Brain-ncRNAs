x <- read.delim(
 "developmental_memory/results/M04_D2_D4_matched_peaks.tsv"
)

x$abs_D4 <- abs(x$D4_mean_LFC)

x <- x[is.finite(x$abs_D4) &
       is.finite(x$D2_LFC) & x$abs_D4>0,]

x$stratum <- interaction(
 sign(x$D4_mean_LFC),
 cut(x$abs_D4,
     breaks=c(0,0.5,0.75,1,1.25,1.5,2,3,Inf)),
 drop=TRUE
)

compare <- function(z){
 a <- z[z$persistent,]
 b <- z[!z$persistent,]

 if(nrow(a)<10 || nrow(b)<10) return(NULL)

 data.frame(
  n_persistent=nrow(a),
  n_other=nrow(b),
  agreement_persistent=mean(a$direction_agreement),
  agreement_other=mean(b$direction_agreement),
  difference=mean(a$direction_agreement)-
             mean(b$direction_agreement),
  median_D2_persistent=median(a$D2_aligned_LFC),
  median_D2_other=median(b$D2_aligned_LFC)
 )
}

out <- do.call(rbind,lapply(split(x,x$stratum),compare))

cat("\n===== EFFECT-SIZE STRATIFIED COMPARISON =====\n")
print(out,digits=4)

cat("\nWeighted agreement difference:\n")
print(weighted.mean(out$difference,out$n_persistent))

cat("\nPersistent peaks represented:",
    sum(out$n_persistent),"\n")

chr <- do.call(rbind,lapply(split(x,x$chr),compare))

cat("\n===== CHROMOSOME-SPECIFIC COMPARISON =====\n")
print(chr,digits=4)

write.table(out,
 "developmental_memory/results/M04_effect_size_sensitivity.tsv",
 sep="\t",quote=FALSE,col.names=NA)

write.table(chr,
 "developmental_memory/results/M04_chromosome_sensitivity.tsv",
 sep="\t",quote=FALSE,col.names=NA)
