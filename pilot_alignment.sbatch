#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_R01_pilot
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=revision_20261210/R01_strandedness/logs/pilot_%j.out
#SBATCH --error=revision_20261210/R01_strandedness/logs/pilot_%j.err

set -euo pipefail

module load StdEnv/2023
module load star/2.7.11b
module load subread/2.0.6
module load samtools/1.20

cd /scratch/vasilisa/forebrain_hindbrain_ncrna

R=revision_20261210/R01_strandedness
S=SRR31935353
T=$SLURM_CPUS_PER_TASK

mkdir -p "$R"/{fastq,alignments,counts,qc}

BASE=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR319/053/$S

# Prevent concurrent processing of the same sample
exec 9>"$R/fastq/${S}.lock"
flock -n 9 || {
    echo "Another job is processing $S"
    exit 1
}

echo "===== DOWNLOAD AND INTEGRITY CHECK ====="

MD5[1]=3c692d4b470d14d2a91c4dbd4a71c4e5
MD5[2]=3c786f5a859b457af879a7973d6d29d4

for i in 1 2; do
    F="$R/fastq/${S}_${i}.fastq.gz"

    if [ -f "$F" ] &&        echo "${MD5[$i]}  $F" | md5sum -c --status; then
        echo "Reusing validated file: $F"
        continue
    fi

    echo "Downloading or resuming read $i"

    rm -f "$F"

    curl -fL --retry 5 --retry-delay 15         -C - -o "$F.part"         "$BASE/${S}_${i}.fastq.gz"

    echo "${MD5[$i]}  $F.part" | md5sum -c

    mv "$F.part" "$F"
done

echo "===== MD5 VALIDATION ====="

(
cd "$R/fastq"
echo "3c692d4b470d14d2a91c4dbd4a71c4e5  ${S}_1.fastq.gz"
echo "3c786f5a859b457af879a7973d6d29d4  ${S}_2.fastq.gz"
) > "$R/qc/${S}.md5"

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
    --primary -s 0 \
    "$BAM"

echo "===== NONOVERLAPPING COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "$R/ref/nonoverlapping_exons.saf" \
    -o "$R/counts/${S}.nonoverlapping.tsv" \
    -p --countReadPairs -B -C \
    --primary -s 0 \
    "$BAM"

echo "===== STRINGENT NONOVERLAPPING COUNTS ====="

featureCounts \
    -T "$T" -F SAF \
    -a "$R/ref/nonoverlapping_exons.saf" \
    -o "$R/counts/${S}.nonoverlapping90.tsv" \
    -p --countReadPairs -B -C \
    --primary -s 0 \
    --fracOverlap 0.90 \
    "$BAM"

echo "===== SAVE ALIGNMENT QC ====="

cp "$R/alignments/${S}.Log.final.out" "$R/qc/"
cp "$R/alignments/${S}.SJ.out.tab" "$R/qc/"

echo "===== COUNT SUMMARIES ====="

for f in "$R/counts/${S}".*.tsv.summary; do
    echo "===== $f ====="
    cat "$f"
done

echo "===== PILOT COMPLETE ====="

du -sh "$R"/{ref,fastq,alignments,counts,qc}

