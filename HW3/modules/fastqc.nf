process FASTQC_RAW {

    publishDir "${params.outdir}/qc_raw", mode: 'copy'

    input:
    path reads

    output:
    path "*_fastqc.*"

    script:
    """
    fastqc $reads -o .
    """
}

process FASTQC_TRIM {

    publishDir "${params.outdir}/qc_trim", mode: 'copy'

    input:
    path reads

    output:
    path "*_fastqc.*"

    script:
    """
    fastqc $reads -o .
    """
}
