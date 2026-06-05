process FILTER_VARIANTS {
    tag "${sample_id}"
    publishDir "${params.outdir}/filtered_variants", mode: 'copy'
    
    input:
    tuple val(sample_id), path(vcf)
    
    output:
    tuple val(sample_id), path("${sample_id}_filtered.vcf"), emit: filtered_vcf
    
    script:
    """
    bcftools view -i 'QUAL>30 && DP>10' ${vcf} > ${sample_id}_filtered.vcf
    """
    
    stub:
    """
    echo "STUB: Filtering variants for ${sample_id}"
    touch ${sample_id}_filtered.vcf
    """
}
