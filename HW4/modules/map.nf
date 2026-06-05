process MAP {

    tag "$acc"

    input:
    tuple val(acc), path(r1), path(r2), path(ref)

    output:
    tuple val(acc), path("${acc}.bam"), emit: bam

    script:
    """
    set -euo pipefail

    # index reference (safe: only once per run, but harmless if cached)
    bwa index ${ref}

    bwa mem ${ref} ${r1} ${r2} > ${acc}.sam

    samtools view -Sb ${acc}.sam > ${acc}.bam.unsorted
    samtools sort ${acc}.bam.unsorted -o ${acc}.bam

    rm ${acc}.sam ${acc}.bam.unsorted
    """
    stub:
    """
    touch ${acc}.bam
    """
}
