# Brain-ncRNAs v2.0.0 — proposed release

Olga Kovalchuk and Igor Kovalchuk

Persistent long noncoding RNA programs distinguish anterior and posterior human neural ectoderm progenitors.

This update preserves v1.0.0 (https://github.com/SlonikOlla/Brain-ncRNAs/releases/tag/v1.0.0; https://doi.org/10.5281/zenodo.23087048). The new DOI is pending publication.

## Data and analysis
- GSE163044: fetal regional RNA-seq; GSE286147: neural ectoderm RNA-seq; GSE286146: ATAC-seq. Obtain raw reads from GEO/SRA. Reference: GRCh38.p14, GENCODE v50 (https://www.gencodegenes.org/human/release_50.html).
- `revision_20261210/R01_strandedness`: strandedness audit, standard/nonoverlapping/90%-overlap counts and DE, cross-dataset convergence. Unstranded neural ectoderm libraries remain unstranded; overlap restriction mitigates ambiguity.
- `developmental_memory/D4_strict`: factorial DE and formal persistence. Six lncRNAs pass strong persistence in all three counting modes. No preferential lncRNA persistence is established.
- `developmental_memory/results` and `scripts`: preliminary persistence, locus audit and ATAC benchmarks. Preliminary candidate sets are not the final six. Published ATAC results are a same-data benchmark, not independent replication; exact D2 significance was not reproduced.
- `developmental_memory/M06_independent/Braun2023`: donor-matched radial glia validation (Science 2023, doi:10.1126/science.adf1226). HOTAIRM1 alone passes FDR; two candidates absent from annotation, one insufficiently detected. See upstream data README for processed HDF5 source.

## Execution and scope
Run original scripts from the project root after restoring their expected inputs. Original scripts are preserved unmodified, including historical pilot variants. Inspect paths and SLURM settings before execution. R/DESeq2 and GenomicRanges, Python/h5py/numpy/pandas/scipy, STAR 2.7.11b, Subread 2.0.6 and SAMtools 1.20 are used; see sessionInfo files and module declarations for exact recorded environments.

The full archive includes all 184 transferred Nibi files and the prior code/data archive. The lightweight GitHub update includes scripts and selected small tables; use the full archive for remaining files. See AUDIT.md for missing inputs and limitations. No raw reads, BAM, HDF5 or unpublished manuscript are included. This is an audited results/code snapshot, not a tested end-to-end workflow.
