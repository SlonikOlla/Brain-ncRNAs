#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=M04_ATAC
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=developmental_memory/logs/M04_published_counts_%j.log

set -euo pipefail

module load StdEnv/2023 gcc/12.3 subread/2.0.6 python/3.11

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

O=developmental_memory

python - <<'PY'
import csv
import gzip

O = "developmental_memory"

with gzip.open(
    O+"/metadata/Published_ATAC_D2.tsv.gz","rt"
) as f, open(
    O+"/metadata/Published_ATAC_peaks.saf","w"
) as g:
    r = csv.DictReader(f,delimiter="\t")
    w = csv.writer(g,delimiter="\t")
    w.writerow(["GeneID","Chr","Start","End","Strand"])

    n = 0
    for x in r:
        w.writerow([
            x["ID"],x["Chr"],
            x["Start"],x["End"],"."
        ])
        n += 1

    assert n == 450875
    print("Published intervals:",n)
PY

BAMS=(GSE286146/bam/*.dedup.sorted.bam)

test "${#BAMS[@]}" -eq 24

featureCounts \
  -T "$SLURM_CPUS_PER_TASK" \
  -p --countReadPairs \
  -F SAF \
  -a "$O/metadata/Published_ATAC_peaks.saf" \
  -o "$O/results/M04_published_peak_counts.tsv" \
  "${BAMS[@]}"

echo "===== COMPLETE ====="
