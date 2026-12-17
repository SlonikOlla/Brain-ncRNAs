# Release audit and outstanding items

- Original Nibi archive SHA-256: 477ce1da0559038753453a87130934984dad2227a7d8d4392d40087eadac3e9b (matched). 184 regular files extracted.
- Missing from transferred revision: `revision_20261210/R01_strandedness/metadata/primary_samples.tsv`, `R01_remaining_array.tsv`, `D4_download_manifest.tsv` in the same metadata directory; `developmental_memory/D4_strict/metadata/samples.tsv`. Individual featureCounts files and their summaries in the revision counts directory are absent; merged raw count matrices are present.
- Original scripts additionally require earlier GSE163044/GSE286147 results, frozen candidate IDs, ATAC metadata and peak/count files. Prior archive is included as a separate historical snapshot; not all expected paths have been reconciled. Reference FASTA/GTF and Braun HDF5 must be obtained from original sources.
- Final manuscript figure-generation scripts and a verified figure-to-source map were not supplied in the Nibi archive. Do not claim exact figure regeneration. No new analysis was run; no end-to-end rerun was performed.
- Published ATAC-derived tables and upstream atlas documentation retain their original provenance; confirm redistribution terms before public upload. No new license is assigned to third-party materials.
- Publication should wait for missing small manifests and final figure provenance to be resolved or explicitly accepted as limitations by authors.
