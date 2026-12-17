suppressPackageStartupMessages(library(DESeq2))

B <- "GSE286147"
O <- "developmental_memory/results"
dir.create(O, recursive=TRUE, showWarnings=FALSE)

strip <- function(x) sub("\\.[0-9]+$", "", x)

ann <- read.delim(file.path(B,
  "results/gene_level/GENCODE_v50_gene_annotation.tsv"))
ann$gene_id <- strip(ann$gene_id)
stopifnot(!anyDuplicated(ann$gene_id))

d2 <- read.delim(file.path(B,
  "results/primary/GSE286147_aNE_minus_pNE.tsv"))
d2$gene_id <- strip(d2$gene_id)

regions <- c("Forebrain", "Midbrain", "Hindbrain")

x <- d2[,c("gene_id","log2FC","FDR")]
names(x)[2:3] <- c("D2_LFC","D2_FDR")

for (r in regions) {
  z <- read.delim(file.path(B,"results/D4_factorial",
    paste0("D4_aNE_minus_pNE_",r,".tsv")))
  z$gene_id <- strip(z$gene_id)
  stopifnot(!anyDuplicated(z$gene_id))

  z <- z[,c("gene_id","log2FC","SE","FDR")]
  names(z)[2:4] <- paste0(r,c("_LFC","_SE","_FDR"))

  x <- merge(x,z,by="gene_id")
}

x <- merge(x,ann[,c("gene_id","gene_symbol",
                    "gene_biotype")],by="gene_id")

lfc <- as.matrix(x[,paste0(regions,"_LFC")])
se  <- as.matrix(x[,paste0(regions,"_SE")])

keep <- is.finite(x$D2_LFC) &
        is.finite(x$D2_FDR) &
        apply(is.finite(lfc),1,all) &
        apply(is.finite(se) & se>0,1,all)

x <- x[keep,]
lfc <- lfc[keep,,drop=FALSE]
se <- se[keep,,drop=FALSE]

# Positive values indicate retention of D2 direction.
aligned <- lfc * sign(x$D2_LFC)

# One-sided tests: retained effect exceeds log2FC=1.
p_ret <- pnorm((aligned-1)/se,lower.tail=FALSE)

# Intersection-union test: all three must exceed threshold.
x$p_persistence <- apply(p_ret,1,max)

# Opposite-direction effect exceeding log2FC=1.
p_rev <- pnorm((-aligned-1)/se,lower.tail=FALSE)

# Adjust for testing reversal in any of three environments.
x$p_reversal <- pmin(1,3*apply(p_rev,1,min))

# Retention in at least one environment.
x$p_any_retention <- pmin(1,3*apply(p_ret,1,min))

x$D2_strong <- x$D2_FDR < 0.05 & abs(x$D2_LFC)>=1

# Adjust over all eligible genes, before D2 selection.
x$FDR_persistence <- p.adjust(x$p_persistence,"BH")
x$FDR_reversal <- p.adjust(x$p_reversal,"BH")
x$FDR_any_retention <- p.adjust(x$p_any_retention,"BH")

x$all_same_direction <- apply(aligned>0,1,all)
x$minimum_retained_LFC <- apply(aligned,1,min)

x$category <- "Indeterminate"

x$category[x$all_same_direction] <-
  "Directional_persistence"

x$category[x$FDR_any_retention<0.05 &
           !x$all_same_direction] <-
  "Environment_dependent_retention"

x$category[x$FDR_persistence<0.05] <-
  "Strong_persistence"

x$category[x$FDR_reversal<0.05] <-
  "Context_dependent_reversal"

x$category[!x$D2_strong] <- "Not_D2_strong"

frozen <- strip(scan("cis_analysis/15_lncRNA_ids.txt",
                     what=character(),quiet=TRUE))

x$frozen15 <- x$gene_id %in% frozen

x$class <- ifelse(x$gene_biotype=="protein_coding",
                  "protein_coding",
           ifelse(x$gene_biotype=="lncRNA",
                  "lncRNA","other"))

write.table(x,file.path(O,"M02_all_genes.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

s <- x[x$D2_strong,]

cat("\n===== D2 STRONG GENES EVALUABLE AT D4 =====\n")
print(table(s$class))

cat("\n===== PERSISTENCE CLASSIFICATION =====\n")
print(table(s$class,s$category))

cat("\n===== PERSISTENCE PERCENTAGES =====\n")
print(round(100*prop.table(
  table(s$class,s$category),1),2))

p <- s[s$class=="lncRNA" &
       s$category=="Strong_persistence",]

p <- p[order(p$FDR_persistence),]

cols <- c("gene_symbol","D2_LFC",
          paste0(regions,"_LFC"),
          "FDR_persistence","FDR_reversal",
          "category")

cat("\n===== STRONGLY PERSISTENT LNCRNAS =====\n")
print(p[,cols],row.names=FALSE,digits=4)

write.table(p,file.path(O,"M02_persistent_lncRNAs.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

cat("\n===== ORIGINAL FROZEN PANEL =====\n")
print(x[x$frozen15,cols],row.names=FALSE,digits=4)

cat("\n===== MISSING FROZEN CANDIDATES =====\n")
print(setdiff(frozen,x$gene_id))

cat("\n===== M02.1 COMPLETE =====\n")
