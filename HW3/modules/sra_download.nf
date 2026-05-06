process SRA_DOWNLOAD {
    input:
    val id

    output:
    path "*.fastq"

    script:
    """
    fasterq-dump $id --split-files -O .
    cat ${id}_*.fastq > ${id}.fastq
    """
}
