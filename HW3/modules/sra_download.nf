process SRA_DOWNLOAD {

    tag "$acc"

    input:
    val(acc)

    output:
    tuple val(acc), path("*.fastq"), emit: reads

    script:
    """
    set -euo pipefail
    fasterq-dump $acc --split-files -O .
    """
}
