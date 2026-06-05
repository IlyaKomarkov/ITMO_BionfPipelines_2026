process SPADES {

    tag "${sample_id}"

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}_contigs.fasta"), emit: contigs

    script:
    """
    set -euo pipefail

    spades.py \
        -1 $r1 \
        -2 $r2 \
        -o spades_out

    cp spades_out/contigs.fasta ${sample_id}_contigs.fasta
    """
    stub:
    """
    touch ${sample_id}_contigs.fasta
    """
}
