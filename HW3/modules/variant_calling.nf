process VARIANT_CALLING {

    tag "variant_calling"

    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path bam
    path ref

    output:
    path "variants.vcf"

    script:
    """
    set -euo pipefail

    # -----------------------------
    # Index reference (required)
    # -----------------------------
    samtools faidx $ref

    # -----------------------------
    # Call variants
    # -----------------------------
    bcftools mpileup -f $ref $bam | \
    bcftools call -mv -Ov -o variants.vcf
    """
}
