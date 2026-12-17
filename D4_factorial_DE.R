suppressPackageStartupMessages(library(DESeq2))

D <- "developmental_memory/D4_strict"
R <- "revision_20261210/R01_strandedness"
OUT <- file.path(D,"results")

strip_id <- function(x) sub("\\.[0-9]+$", "", x)

write_tsv <- function(x, f) {
    write.table(x, file.path(OUT,f),
                sep="\t", quote=FALSE,
                row.names=FALSE, na="NA")
}

meta <- read.delim(file.path(D,"metadata/samples.tsv"))

stopifnot(nrow(meta)==12,
          !anyDuplicated(meta$SRR),
          all(meta$stage=="D4"),
          all(table(meta$lineage,meta$medium)==2))

samples <- meta$SRR

coldata <- data.frame(
    row.names=samples,
    lineage=factor(meta$lineage,
                   levels=c("pNE","aNE")),
    medium=factor(meta$medium,
                  levels=c("Forebrain","Midbrain","Hindbrain"))
)

print(coldata)

annot <- read.delim(
    file.path(R,"ref/genomewide_exonic_lengths.tsv")
)

annot$gene_id <- strip_id(annot$gene_id)
stopifnot(!anyDuplicated(annot$gene_id))

ids <- strip_id(scan(
    "cis_analysis/15_lncRNA_ids.txt",
    what=character(), quiet=TRUE
))

stopifnot(length(ids)==15,!anyDuplicated(ids))

persistent_symbols <- c(
    "HOTAIRM1","HAGLR","HOXB-AS1",
    "LHX5-AS1","RARA-AS1"
)

persistent_ids <- unique(c(
    annot$gene_id[annot$gene_name %in% persistent_symbols],
    "ENSG00000300056",
    "ENSG00000302880"
))

candidate_ids <- unique(c(ids,persistent_ids))

write_tsv(
    data.frame(
        gene_id=candidate_ids,
        frozen15=candidate_ids %in% ids,
        preliminary_persistent=candidate_ids %in% persistent_ids
    ),
    "D4_candidate_inventory.tsv"
)

modes <- c("standard","nonoverlapping","nonoverlapping90")

summaries <- list()
panels <- list()

for (mode in modes) {

    cat("\n===== MODE:",mode,"=====\n")

    tables <- lapply(samples,function(s) {

        x <- read.delim(
            file.path(D,"counts",paste0(s,".",mode,".tsv")),
            comment.char="#",check.names=FALSE
        )

        stopifnot(ncol(x)==7,names(x)[1]=="Geneid")

        gene <- strip_id(x$Geneid)
        stopifnot(!anyDuplicated(gene))

        setNames(x[[7]],gene)
    })

    genes <- names(tables[[1]])

    stopifnot(all(vapply(tables,function(x)
        setequal(names(x),genes),logical(1))))

    mat <- do.call(cbind,lapply(tables,function(x) x[genes]))

    rownames(mat) <- genes
    colnames(mat) <- samples

    stopifnot(all(is.finite(mat)),
              all(mat>=0),
              all(mat==round(mat)))

    storage.mode(mat) <- "integer"

    write_tsv(
        data.frame(gene_id=genes,mat,check.names=FALSE),
        paste0(mode,"_raw_counts.tsv")
    )

    keep <- rowSums(mat)>=10

    dds <- DESeqDataSetFromMatrix(
        countData=mat[keep,,drop=FALSE],
        colData=coldata,
        design=~lineage+medium+lineage:medium
    )

    dds <- DESeq(dds,quiet=TRUE)

    rn <- resultsNames(dds)
    print(rn)

    main <- "lineage_aNE_vs_pNE"
    mid <- "lineageaNE.mediumMidbrain"
    hind <- "lineageaNE.mediumHindbrain"

    stopifnot(all(c(main,mid,hind) %in% rn))

    contrasts <- list(
        Forebrain=results(dds,name=main,
                          independentFiltering=FALSE),
        Midbrain=results(dds,contrast=list(c(main,mid)),
                         independentFiltering=FALSE),
        Hindbrain=results(dds,contrast=list(c(main,hind)),
                          independentFiltering=FALSE),
        Interaction_Midbrain=results(dds,name=mid,
                                     independentFiltering=FALSE),
        Interaction_Hindbrain=results(dds,name=hind,
                                      independentFiltering=FALSE)
    )

    for (nm in names(contrasts)) {

        res <- contrasts[[nm]]

        z <- data.frame(
            gene_id=rownames(res),
            base_mean=res$baseMean,
            log2FC=res$log2FoldChange,
            SE=res$lfcSE,
            CI_low=res$log2FoldChange-1.96*res$lfcSE,
            CI_high=res$log2FoldChange+1.96*res$lfcSE,
            statistic=res$stat,
            p_value=res$pvalue,
            FDR=res$padj
        )

        ix <- match(z$gene_id,annot$gene_id)

        z$gene_symbol <- annot$gene_name[ix]
        z$gene_biotype <- annot$gene_type[ix]

        write_tsv(z,paste0(mode,"_",nm,"_DE.tsv"))

        key <- paste(mode,nm,sep="_")

        summaries[[key]] <- data.frame(
            mode=mode,
            contrast=nm,
            retained=nrow(z),
            tested=sum(is.finite(z$p_value)),
            FDR_005=sum(z$FDR<0.05,na.rm=TRUE),
            FDR_005_absLFC1=sum(
                z$FDR<0.05 & abs(z$log2FC)>=1,
                na.rm=TRUE
            )
        )

        p <- z[match(candidate_ids,z$gene_id),]
        p$gene_id <- candidate_ids
        p$gene_symbol <- annot$gene_name[
            match(candidate_ids,annot$gene_id)
        ]
        p$mode <- mode
        p$contrast <- nm
        p$status <- ifelse(
            !candidate_ids %in% genes,"No_eligible_exons",
            ifelse(!candidate_ids %in% z$gene_id,
                   "Below_count_filter",
                   ifelse(is.na(p$p_value),
                          "Not_testable","Tested"))
        )

        panels[[key]] <- p
    }

    norm <- counts(dds,normalized=TRUE)

    write_tsv(
        data.frame(gene_id=rownames(norm),
                   norm,check.names=FALSE),
        paste0(mode,"_normalized_counts.tsv")
    )

    saveRDS(dds,file.path(OUT,paste0(mode,"_dds.rds")))

    cat("===== OMNIBUS INTERACTION LRT =====\n")

    lrt <- DESeq(dds,test="LRT",
                 reduced=~lineage+medium,
                 quiet=TRUE)

    lr <- results(lrt,independentFiltering=FALSE)

    lz <- data.frame(
        gene_id=rownames(lr),
        base_mean=lr$baseMean,
        statistic=lr$stat,
        p_value=lr$pvalue,
        FDR=lr$padj
    )

    lz$gene_symbol <- annot$gene_name[
        match(lz$gene_id,annot$gene_id)
    ]

    lz$gene_biotype <- annot$gene_type[
        match(lz$gene_id,annot$gene_id)
    ]

    write_tsv(lz,paste0(mode,"_interaction_LRT.tsv"))

    cat("Significant omnibus interactions:",
        sum(lz$FDR<0.05,na.rm=TRUE),"\n")

    saveRDS(lrt,file.path(OUT,paste0(mode,"_LRT_dds.rds")))

    vsd <- varianceStabilizingTransformation(dds,blind=TRUE)

    pca <- plotPCA(vsd,
                   intgroup=c("lineage","medium"),
                   returnData=TRUE)

    write_tsv(
        data.frame(sample=rownames(pca),pca),
        paste0(mode,"_PCA.tsv")
    )

    write_tsv(
        data.frame(sample=samples,
                   size_factor=sizeFactors(dds)),
        paste0(mode,"_size_factors.tsv")
    )
}

summary <- do.call(rbind,summaries)
panel <- do.call(rbind,panels)

write_tsv(summary,"D4_factorial_summary.tsv")
write_tsv(panel,"D4_candidate_full_comparison.tsv")

writeLines(capture.output(sessionInfo()),
           file.path(OUT,"sessionInfo.txt"))

cat("\n===== FACTORIAL SUMMARY =====\n")
print(summary,row.names=FALSE)

cat("\n===== STRICT PERSISTENT CANDIDATES =====\n")

print(
    panel[
        panel$mode=="nonoverlapping90" &
        panel$gene_id %in% persistent_ids &
        panel$contrast %in%
            c("Forebrain","Midbrain","Hindbrain"),
        c("gene_id","gene_symbol","contrast",
          "log2FC","SE","FDR","status")
    ],
    row.names=FALSE,digits=4
)

cat("\n===== D4 FACTORIAL ANALYSIS COMPLETE =====\n")

file.create(file.path(OUT,"D4_factorial.complete"))
