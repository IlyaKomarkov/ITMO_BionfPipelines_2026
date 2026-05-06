process MAP {

    publishDir "${params.outdir}/mapping", mode: 'copy'

    input:
    path reads
    path ref

    output:
    path "mapped.bam"

    script:
    """
    set -euo pipefail

    bwa index $ref

    bwa mem $ref $reads \
        | samtools view -bS - \
        | samtools sort -o mapped.bam

    samtools index mapped.bam
    """
}

