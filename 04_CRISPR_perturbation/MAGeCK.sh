#!/bin/bash

# Directories
FASTQ_DIR="./fastq"
LIBRARY="./library/library.txt"
OUTDIR="./count"

mkdir -p ${OUTDIR}

# Collect 28 R1 FASTQ files
FASTQS=()
SAMPLES=()

for marker in CD44 CD69 IFN TH1 TH17 TNF Treg; do
    for group in hi lo; do
        for rep in 1 2; do
            sample="${marker}_${group}_${rep}"
            file="${FASTQ_DIR}/${marker}-${group}-${rep}_R1.fastq.gz"

            [[ -f "$file" ]] || { echo "Missing: $file"; exit 1; }

            SAMPLES+=("$sample")
            FASTQS+=("$file")
        done
    done
done

# MAGeCK count
mageck count \
    -l ${LIBRARY} \
    --fastq "${FASTQS[@]}" \
    --sample-label "$(IFS=,; echo "${SAMPLES[*]}")" \
    --trim-5 22 \
    --sgrna-len 20
    -n ${OUTDIR}/Tcell_screen 

# Directories
COUNT="./count/Tcell_screen.count.txt"
LIBRARY="./library/sgRNA_library.txt"
OUTDIR="./results"


mkdir -p ${OUTDIR}

# Run MAGeCK test for seven readouts
for marker in CD44 CD69 IFN TH1 TH17 TNF Treg; do

    mageck test \
        -k ${COUNT} \
        -t ${marker}_hi_1,${marker}_hi_2 \
        -c ${marker}_lo_1,${marker}_lo_2 \
        --norm-method control \
        --control-sgrna control_sgrna.txt \
        --gene-lfc-method alphamedian \
        -n ${OUTDIR}/${marker}
done
