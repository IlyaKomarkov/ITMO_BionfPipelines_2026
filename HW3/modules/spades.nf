process SPADES {

    tag "$acc"

    input:
    tuple val(acc), path(r1), path(r2)

    output:
    path "spades_out/contigs.fasta", emit: contigs

    script:
    """
    set -euo pipefail

    spades.py \
        -1 $r1 \
        -2 $r2 \
        -o spades_out

    cp spades_out/contigs.fasta contigs.fasta
    """
}
