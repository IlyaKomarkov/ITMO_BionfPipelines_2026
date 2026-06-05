process TRIM {

    input:
    tuple val(acc), path(reads)

    output:
    tuple val(acc),
          path("${acc}_R1.fastq"),
          path("${acc}_R2.fastq"),
          emit: reads

    script:
    """
    set -euo pipefail

    if ls *_1.fastq >/dev/null 2>&1 && ls *_2.fastq >/dev/null 2>&1; then

        trimmomatic PE \
            *_1.fastq *_2.fastq \
            ${acc}_R1.fastq /dev/null \
            ${acc}_R2.fastq /dev/null \
            SLIDINGWINDOW:4:20 MINLEN:50

    else
        trimmomatic SE \
            *.fastq \
            ${acc}_R1.fastq
    fi
    """
    
    stub:
    """
    touch ${acc}_R1.fastq ${acc}_R2.fastq
    """
}
