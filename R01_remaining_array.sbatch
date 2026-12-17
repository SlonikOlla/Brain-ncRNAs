#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_R01_full
#SBATCH --cpus-per-task=12
#SBATCH --mem=80G
#SBATCH --time=08:00:00
#SBATCH --array=1-8%2
#SBATCH --output=revision_20261210/R01_strandedness/logs/full_%A_%a.out
#SBATCH --error=revision_20261210/R01_strandedness/logs/full_%A_%a.err

set -euo pipefail

module load StdEnv/2023
module load star/2.7.11b
module load subread/2.0.6
module load samtools/1.20

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

R=revision_20261210/R01_strandedness
T=$SLURM_CPUS_PER_TASK

LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" \
    "$R/metadata/R01_remaining_array.tsv")

IFS=$'\t' read -r S STRAND URL1 URL2 MD1 MD2 <<< "$LINE"

[[ "$S" =~ ^SRR[0-9]+$ ]]
[[ "$STRAND" == 0 || "$STRAND" == 2 ]]

mkdir -p "$R"/{fastq,alignments,counts,qc}

exec 9>"$R/fastq/${S}.lock"
flock -n 9 || exit 1

echo "===== SAMPLE $S ====="
echo "Strandedness: $STRAND"
date

URL[1]=$URL1
URL[2]=$URL2
MD5[1]=$MD1
MD5[2]=$MD2

echo "===== DOWNLOAD AND INTEGRITY CHECK ====="

for i in 1 2; do
    F="$R/fastq/${S}_${i}.fastq.gz"

    if [ -f "$F" ] &&
       echo "${MD5[$i]}  $F" | md5sum -c --status; then
        echo "Reusing validated file: $F"
        continue
    fi

    rm -f "$F"
    OK=0

    for attempt in 1 2 3; do
        echo "Read $i, attempt $attempt"

        if curl -fL --retry 10 --retry-all-errors --retry-delay 30 --connect-timeout 60 \
            -C - -o "$F.part" "${URL[$i]}"; then

            if echo "${MD5[$i]}  $F.part" | md5sum -c; then
                mv "$F.part" "$F"
                OK=1
                break
            else
                echo "Checksum failed; restarting download"
                rm -f "$F.part"
            fi
        fi
    done

    [[ "$OK" == 1 ]] || exit 1
done

printf '%s  %s_1.fastq.gz\n%s  %s_2.fastq.gz\n' \
    "$MD1" "$S" "$MD2" "$S" > "$R/qc/${S}.md5"

(
    cd "$R/fastq"
    md5sum -c "../qc/${S}.md5"
)

echo "===== STAR ALIGNMENT ====="

STAR \
    --runThreadN "$T" \
    --genomeDir "$R/ref/STAR_index" \
    --readFilesIn \
        "$R/fastq/${S}_1.fastq.gz" \
        "$R/fastq/${S}_2.fastq.gz" \
    --readFilesCommand zcat \
    --outFileNamePrefix "$R/alignments/${S}." \
    --outSAMtype BAM SortedByCoordinate \
    --outFilterMultimapNmax 1 \
    --outSAMattributes NH HI AS nM \
    --limitBAMsortRAM 16000000000

BAM="$R/alignments/${S}.Aligned.sortedByCoord.out.bam"

samtools quickcheck -v "$BAM"
samtools index -@ 4 "$BAM"
samtools flagstat -@ 4 "$BAM" > "$R/qc/${S}.flagstat.txt"

echo "===== STANDARD COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "$R/ref/standard_exons.saf" \
    -o "$R/counts/${S}.standard.tsv" \
    -p --countReadPairs -B -C \
    --primary -s "$STRAND" "$BAM"

echo "===== NONOVERLAPPING COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "$R/ref/nonoverlapping_exons.saf" \
    -o "$R/counts/${S}.nonoverlapping.tsv" \
    -p --countReadPairs -B -C \
    --primary -s "$STRAND" "$BAM"

echo "===== STRINGENT NONOVERLAPPING COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "$R/ref/nonoverlapping_exons.saf" \
    -o "$R/counts/${S}.nonoverlapping90.tsv" \
    -p --countReadPairs -B -C \
    --primary -s "$STRAND" \
    --fracOverlap 0.90 "$BAM"

echo "===== SAVE QC ====="

cp "$R/alignments/${S}.Log.final.out" "$R/qc/"
cp "$R/alignments/${S}.SJ.out.tab" "$R/qc/"

for mode in standard nonoverlapping nonoverlapping90; do
    test -s "$R/counts/${S}.${mode}.tsv"
    test -s "$R/counts/${S}.${mode}.tsv.summary"
    cat "$R/counts/${S}.${mode}.tsv.summary"
done

echo "===== SAMPLE $S COMPLETED ====="
date > "$R/qc/${S}.complete"
date

