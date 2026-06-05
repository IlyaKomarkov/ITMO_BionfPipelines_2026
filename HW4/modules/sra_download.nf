process SRA_DOWNLOAD {

    tag "${sample_id}"

    input:
    tuple val(sample_id), val(group), val(sra_id)

    output:
    tuple val(sample_id), val(group), path("*.fastq"), emit: reads

    script:
    """
    set -euo pipefail
    fasterq-dump ${sra_id} --split-files -O .
    """

    stub:
    """
    echo "STUB: Downloading ${sra_id}"
    echo "@SEQ_ID" > ${sample_id}_1.fastq
    echo "ACGTACGTACGT" >> ${sample_id}_1.fastq
    echo "+" >> ${sample_id}_1.fastq
    echo "IIIIIIIIIIII" >> ${sample_id}_1.fastq
    echo "@SEQ_ID" > ${sample_id}_2.fastq
    echo "TGCATGCATGCA" >> ${sample_id}_2.fastq
    echo "+" >> ${sample_id}_2.fastq
    echo "IIIIIIIIIIII" >> ${sample_id}_2.fastq
    """
}
