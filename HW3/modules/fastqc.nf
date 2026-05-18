process FASTQC_RAW {

    publishDir "${params.outdir}/fastqc_raw", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    path "*_fastqc.zip", emit: fastqc_raw

    script:
    """
    set -euo pipefail

    fastqc ${reads}
    """
}


process FASTQC_TRIM {

    tag "$acc"

    input:
    tuple val(acc), path(r1), path(r2)

    output:
    tuple val(acc), path("*_fastqc.zip"), emit: fastqc

    script:
    """
    fastqc ${r1} ${r2}
    """
}
