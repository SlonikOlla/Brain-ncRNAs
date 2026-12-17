suppressPackageStartupMessages(library(DESeq2))

R <- "revision_20261210/R01_strandedness"
OUT <- file.path(R, "results/Fetal")

strip_id <- function(x) sub("\\.[0-9]+$", "", x)

write_tsv <- function(x, filename) {
    write.table(x, file.path(OUT, filename),
                sep="\t", quote=FALSE,
                row.names=FALSE, na="NA")
}

# ------------------------------------------------------------
# Sample metadata
# ------------------------------------------------------------

meta <- read.delim(file.path(R, "metadata/primary_samples.tsv"))
meta <- meta[meta$dataset == "GSE163044", ]

stopifnot(nrow(meta) == 6)
stopifnot(all(table(meta$condition) == 3))
stopifnot(all(meta$featureCounts_strand == 2))

samples <- meta$SRR

coldata <- data.frame(
    row.names=samples,
    embryo=factor(meta$embryo_or_replicate),
    region=factor(meta$condition,
        levels=c("posterior_brainstem","neocortex"))
)

print(coldata)
stopifnot(nlevels(coldata$embryo) == 3)
stopifnot(all(table(coldata$embryo,
                   coldata$region) == 1))

# ------------------------------------------------------------
# Frozen candidates and original Salmon results
# ------------------------------------------------------------

ids <- strip_id(scan("cis_analysis/15_lncRNA_ids.txt",
                     what=character(), quiet=TRUE))

stopifnot(length(ids) == 15, !anyDuplicated(ids))

original <- read.delim(
    "GSE163044/results/primary/GSE163044_neocortex_minus_posterior_brainstem.tsv"
)

original$gene_id <- strip_id(original$gene_id)
stopifnot(!anyDuplicated(original$gene_id))

annot <- read.delim(
    "GSE163044/results/gene_level/GENCODE_v50_gene_annotation.tsv"
)

annot$gene_id <- strip_id(annot$gene_id)
stopifnot(!anyDuplicated(annot$gene_id))

panel <- data.frame(gene_id=ids)

panel$gene_symbol <- annot$gene_symbol[
    match(ids, annot$gene_id)
]

ix <- match(ids, original$gene_id)

for (v in c("base_mean","log2FC","SE","p_value","FDR")) {
    panel[[paste0("Salmon_",v)]] <- original[[v]][ix]
}

panel$Salmon_CI_low <- panel$Salmon_log2FC -
    1.96 * panel$Salmon_SE

panel$Salmon_CI_high <- panel$Salmon_log2FC +
    1.96 * panel$Salmon_SE

# ------------------------------------------------------------
# Three independent counting strategies
# ------------------------------------------------------------

modes <- c("standard","nonoverlapping","nonoverlapping90")
summaries <- list()

for (mode in modes) {

    cat("\n===== MODE:", mode, "=====\n")

    tables <- lapply(samples, function(s) {

        f <- file.path(R, "counts",
                       paste0(s, ".", mode, ".tsv"))

        x <- read.delim(f, comment.char="#",
                        check.names=FALSE)

        stopifnot(ncol(x) == 7)
        stopifnot(names(x)[1] == "Geneid")

        gene <- strip_id(x$Geneid)
        stopifnot(!anyDuplicated(gene))

        setNames(x[[7]], gene)
    })

    genes <- names(tables[[1]])

    stopifnot(all(vapply(tables, function(x)
        setequal(names(x), genes), logical(1))))

    mat <- do.call(cbind, lapply(tables, function(x) x[genes]))

    rownames(mat) <- genes
    colnames(mat) <- samples

    stopifnot(all(is.finite(mat)))
    stopifnot(all(mat >= 0))
    stopifnot(all(mat == round(mat)))

    storage.mode(mat) <- "integer"

    write_tsv(
        data.frame(gene_id=genes, mat, check.names=FALSE),
        paste0(mode, "_raw_counts.tsv")
    )

    # Original filtering criterion
    keep <- rowSums(mat) >= 10

    dds <- DESeqDataSetFromMatrix(
        countData=mat[keep,,drop=FALSE],
        colData=coldata,
        design=~embryo + region
    )

    dds <- DESeq(dds, quiet=TRUE)

    res <- results(
        dds,
        contrast=c("region","neocortex","posterior_brainstem"),
        independentFiltering=FALSE
    )

    resdf <- data.frame(
        gene_id=rownames(res),
        base_mean=res$baseMean,
        log2FC=res$log2FoldChange,
        SE=res$lfcSE,
        CI_low=res$log2FoldChange - 1.96*res$lfcSE,
        CI_high=res$log2FoldChange + 1.96*res$lfcSE,
        statistic=res$stat,
        p_value=res$pvalue,
        FDR=res$padj
    )

    resdf$gene_symbol <- annot$gene_symbol[
        match(resdf$gene_id, annot$gene_id)
    ]

    resdf$gene_biotype <- annot$gene_biotype[
        match(resdf$gene_id, annot$gene_id)
    ]

    write_tsv(resdf, paste0(mode, "_DE.tsv"))

    norm <- counts(dds, normalized=TRUE)

    write_tsv(
        data.frame(gene_id=rownames(norm),
                   norm, check.names=FALSE),
        paste0(mode, "_normalized_counts.tsv")
    )

    saveRDS(dds, file.path(OUT, paste0(mode, "_dds.rds")))

    # Preserve all 15 frozen candidates
    ix <- match(ids, resdf$gene_id)
    rawix <- match(ids, rownames(mat))

    for (v in c("base_mean","log2FC","SE","CI_low",
                "CI_high","p_value","FDR")) {

        panel[[paste0(mode,"_",v)]] <- resdf[[v]][ix]
    }

    panel[[paste0(mode,"_status")]] <- ifelse(
        is.na(rawix), "No_eligible_exons",
        ifelse(is.na(ix), "Below_count_filter",
               ifelse(is.na(resdf$p_value[ix]),
                      "Not_testable", "Tested"))
    )

    for (s in samples) {

        panel[[paste0(mode,"_raw_",s)]] <- mat[rawix,s]

        panel[[paste0(mode,"_norm_",s)]] <-
            norm[match(ids,rownames(norm)),s]
    }

    panel[[paste0(mode,"_direction_agreement")]] <-
        sign(panel$Salmon_log2FC) ==
        sign(panel[[paste0(mode,"_log2FC")]])

    summaries[[mode]] <- data.frame(
        mode=mode,
        genes_in_annotation=nrow(mat),
        genes_retained=sum(keep),
        FDR_005=sum(resdf$FDR < 0.05, na.rm=TRUE),
        FDR_005_absLFC1=sum(
            resdf$FDR < 0.05 & abs(resdf$log2FC) >= 1,
            na.rm=TRUE
        ),
        candidates_tested=sum(!is.na(ix)),
        candidates_direction_agree=sum(
            panel[[paste0(mode,"_direction_agreement")]],
            na.rm=TRUE
        ),
        candidates_FDR_005=sum(
            panel[[paste0(mode,"_FDR")]] < 0.05,
            na.rm=TRUE
        )
    )

    print(summaries[[mode]])
}

# ------------------------------------------------------------
# Candidate comparison
# ------------------------------------------------------------

write_tsv(panel, "Fetal_frozen15_full_comparison.tsv")

summary <- do.call(rbind, summaries)
write_tsv(summary, "Fetal_method_summary.tsv")

compact <- panel[,c(
    "gene_id","gene_symbol",
    "Salmon_log2FC","Salmon_FDR",
    "standard_log2FC","standard_FDR",
    "nonoverlapping_log2FC","nonoverlapping_FDR",
    "nonoverlapping90_log2FC",
    "nonoverlapping90_CI_low",
    "nonoverlapping90_CI_high",
    "nonoverlapping90_FDR",
    "nonoverlapping90_status",
    "nonoverlapping90_direction_agreement"
)]

write_tsv(compact, "Fetal_frozen15_compact.tsv")

writeLines(capture.output(sessionInfo()),
           file.path(OUT,"sessionInfo.txt"))

cat("\n===== METHOD SUMMARY =====\n")
print(summary, row.names=FALSE)

cat("\n===== FROZEN CANDIDATES =====\n")
print(compact, row.names=FALSE, digits=3)

cat("\n===== FETAL ANALYSIS COMPLETE =====\n")
