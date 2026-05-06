process TRIM {

    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    path reads

    output:
    path "trimmed.fastq"

    script:
    """
    set -euo pipefail

    if ls *_1.fastq >/dev/null 2>&1 && ls *_2.fastq >/dev/null 2>&1; then

        trimmomatic PE \
            *_1.fastq *_2.fastq \
            trimmed_1.fastq trimmed_1.unpaired.fastq \
            trimmed_2.fastq trimmed_2.unpaired.fastq \
            SLIDINGWINDOW:4:20 MINLEN:50

        cat trimmed_1.fastq trimmed_2.fastq > trimmed.fastq

    else
        trimmomatic SE \
            $reads \
            trimmed.fastq \
            SLIDINGWINDOW:4:20 MINLEN:50
    fi
    """
}

