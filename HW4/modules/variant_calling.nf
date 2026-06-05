process VARIANT_CALLING {

    tag "$acc"

    input:
    tuple val(acc), path(bam), path(ref)

    output:
    tuple val(acc), path("${acc}.vcf"), emit: vcf

    script:
    """
    set -euo pipefail

    # index reference (required for bcftools)
    samtools faidx ${ref}

    bcftools mpileup -f ${ref} ${bam} | \
        bcftools call -mv -Ov -o ${acc}.vcf
    """

    stub:
    """
    touch ${acc}.vcf
    """
}
