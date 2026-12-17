D <- "developmental_memory/D4_strict"
R <- "revision_20261210/R01_strandedness"
OUT <- file.path(D,"results")

modes <- c("standard","nonoverlapping","nonoverlapping90")
regions <- c("Forebrain","Midbrain","Hindbrain")

write_tsv <- function(x,f) {
    write.table(x,file.path(OUT,f),sep="\t",
                quote=FALSE,row.names=FALSE,na="NA")
}

summaries <- list()

for(mode in modes) {

    cat("\n===== MODE:",mode,"=====\n")

    d2 <- read.delim(file.path(
        R,"results/D2",paste0(mode,"_DE.tsv")
    ))

    stopifnot(!anyDuplicated(d2$gene_id))

    z <- data.frame(
        gene_id=d2$gene_id,
        gene_symbol=d2$gene_symbol,
        gene_biotype=d2$gene_biotype,
        D2_LFC=d2$log2FC,
        D2_FDR=d2$FDR
    )

    for(region in regions) {

        x <- read.delim(file.path(
            OUT,paste0(mode,"_",region,"_DE.tsv")
        ))

        stopifnot(!anyDuplicated(x$gene_id))

        ix <- match(z$gene_id,x$gene_id)

        for(v in c("log2FC","SE","FDR","p_value")) {
            z[[paste0(region,"_",v)]] <- x[[v]][ix]
        }
    }

    L <- as.matrix(z[,paste0(regions,"_log2FC")])
    S <- as.matrix(z[,paste0(regions,"_SE")])
    P <- as.matrix(z[,paste0(regions,"_p_value")])

    eligible <- is.finite(z$D2_LFC) &
        is.finite(z$D2_FDR) &
        z$D2_LFC!=0 &
        rowSums(is.finite(L))==3 &
        rowSums(is.finite(S) & S>0)==3 &
        rowSums(is.finite(P))==3

    z$eligible <- eligible

    A <- L * sign(z$D2_LFC)

    z$D2_strong <- is.finite(z$D2_FDR) &
        z$D2_FDR<0.05 &
        abs(z$D2_LFC)>=1

    z$min_aligned_LFC <- apply(A,1,min)

    z$persistence_p <- NA_real_
    z$persistence_FDR <- NA_real_

    pp <- pnorm(
        (A[eligible,,drop=FALSE]-1) /
        S[eligible,,drop=FALSE],
        lower.tail=FALSE
    )

    z$persistence_p[eligible] <- apply(pp,1,max)

    z$persistence_FDR[eligible] <- p.adjust(
        z$persistence_p[eligible],method="BH"
    )

    z$reversal_p <- NA_real_
    z$reversal_FDR <- NA_real_

    rp <- pnorm(
        (-A[eligible,,drop=FALSE]-1) /
        S[eligible,,drop=FALSE],
        lower.tail=FALSE
    )

    z$reversal_p[eligible] <- pmin(
        1,3*apply(rp,1,min)
    )

    z$reversal_FDR[eligible] <- p.adjust(
        z$reversal_p[eligible],method="BH"
    )

    z$retention_p <- NA_real_
    z$retention_FDR <- NA_real_

    z$retention_p[eligible] <- pmin(
        1,3*apply(pp,1,min)
    )

    z$retention_FDR[eligible] <- p.adjust(
        z$retention_p[eligible],method="BH"
    )

    z$category <- "Not_evaluable"
    z$category[eligible] <- "Indeterminate"

    z$category[
        which(eligible & z$retention_FDR<0.05)
    ] <- "Environment_dependent_retention"

    z$category[
        which(eligible & z$min_aligned_LFC>0)
    ] <- "Directional_persistence"

    z$category[
        which(eligible & z$persistence_FDR<0.05)
    ] <- "Strong_persistence"

    z$category[
        which(eligible & z$reversal_FDR<0.05)
    ] <- "Context_dependent_reversal"

    z$category[
        which(eligible & !z$D2_strong)
    ] <- "Not_D2_strong"

    lrt <- read.delim(file.path(
        OUT,paste0(mode,"_interaction_LRT.tsv")
    ))

    z$interaction_FDR <- lrt$FDR[
        match(z$gene_id,lrt$gene_id)
    ]

    z$biotype_group <- ifelse(
        z$gene_biotype=="protein_coding","protein_coding",
        ifelse(z$gene_biotype=="lncRNA","lncRNA","other")
    )

    q <- z[which(z$eligible & z$D2_strong),]

    tab <- as.data.frame(
        table(q$biotype_group,q$category)
    )

    names(tab) <- c("biotype","category","n")
    tab$mode <- mode

    summaries[[mode]] <- tab

    write_tsv(z,paste0("M02_",mode,"_all_genes.tsv"))

    strong <- q[which(
        q$category=="Strong_persistence" &
        q$biotype_group=="lncRNA"
    ),]

    strong <- strong[order(strong$persistence_FDR),]

    write_tsv(
        strong,
        paste0("M02_",mode,"_persistent_lncRNAs.tsv")
    )

    cat("Genome-wide eligible:",sum(eligible),"\n")
    cat("D2 strong and eligible:",nrow(q),"\n")

    print(table(q$biotype_group,q$category))

    cat("\n===== PERSISTENT lncRNAs =====\n")

    print(strong[,c(
        "gene_id","gene_symbol","D2_LFC",
        "Forebrain_log2FC","Midbrain_log2FC",
        "Hindbrain_log2FC","persistence_FDR",
        "interaction_FDR"
    )],row.names=FALSE,digits=4)
}

write_tsv(
    do.call(rbind,summaries),
    "M02_strict_persistence_summary.tsv"
)

cat("\n===== PERSISTENCE ANALYSIS COMPLETE =====\n")
