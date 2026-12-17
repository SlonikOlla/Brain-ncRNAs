#!/bin/bash
#SBATCH --account=def-vasilisa
#SBATCH --job-name=Brain_download
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
#SBATCH --output=revision_20261210/R01_strandedness/logs/download_%j.out
#SBATCH --error=revision_20261210/R01_strandedness/logs/download_%j.err

set -euo pipefail

cd /scratch/vasilisa/forebrain_hindbrain_ncrna
R=revision_20261210/R01_strandedness

FAILED=0

while IFS=$'\t' read -r S STRAND URL1 URL2 MD1 MD2; do

    URL=("" "$URL1" "$URL2")
    MD5=("" "$MD1" "$MD2")

    for i in 1 2; do
        F="$R/fastq/${S}_${i}.fastq.gz"

        echo "===== $S READ $i ====="
        date

        if [[ ! "${MD5[$i]}" =~ ^[0-9a-fA-F]{32}$ ]]; then
            echo "INVALID CHECKSUM FORMAT"
            exit 1
        fi

        if [ -f "$F" ] && \
           printf '%s  %s\n' "${MD5[$i]}" "$F" | md5sum -c --status; then
            echo "EXISTING FILE VALID"
            continue
        fi

        OK=0

        for attempt in $(seq 1 10); do
            echo "Attempt $attempt"

            if curl -4 -fL \
                --connect-timeout 30 \
                --speed-limit 1024 \
                --speed-time 120 \
                --max-time 3600 \
                -C - \
                -o "$F.part" "${URL[$i]}"; then

                if printf '%s  %s\n' "${MD5[$i]}" "$F.part" | md5sum -c; then
                    mv "$F.part" "$F"
                    OK=1
                    break
                else
                    echo "CHECKSUM MISMATCH — restarting file"
                    rm -f "$F.part"
                fi
            fi

            sleep 60
        done

        if [ "$OK" -eq 1 ]; then
            echo "DOWNLOAD VALIDATED: $F"
        else
            echo "DOWNLOAD FAILED: $F"
            FAILED=$((FAILED+1))
        fi
    done

done < <(tail -n +2 "$R/metadata/R01_remaining_array.tsv")

echo "===== FINAL DOWNLOAD STATUS ====="
echo "Failed files: $FAILED"
date
exit "$((FAILED > 0))"
