nextflow.enable.dsl=2

// =============================
// PARAMETERS
// =============================
params.input  = params.input  ?: null
params.ref    = params.ref    ?: null
params.outdir = params.outdir ?: "results"

// =============================
// WORKFLOW
// =============================
workflow {

    if (!params.input)
        error "ERROR: provide --input (FASTQ or SRR/DRR ID)"

    // -------------------------
    // INPUT (FASTQ or SRA)
    // -------------------------
    reads_ch = (file(params.input).exists())
        ? Channel.of(params.input)
        : SRA_DOWNLOAD(params.input)

    // -------------------------
    // RAW QC
    // -------------------------
    FASTQC_RAW(reads_ch)

    // -------------------------
    // TRIMMING
    // -------------------------
    trimmed_ch = TRIM(reads_ch)

    // -------------------------
    // TRIM QC
    // -------------------------
    FASTQC_TRIM(trimmed_ch)

    // -------------------------
    // REFERENCE
    // -------------------------
    ref_ch = params.ref
        ? Channel.of(params.ref)
        : SPADES(trimmed_ch)

    // -------------------------
    // MAPPING
    // -------------------------
    bam_ch = MAP(trimmed_ch, ref_ch)

    // -------------------------
    // COVERAGE
    // -------------------------
    COVERAGE(bam_ch)
}


// =====================================================
// SRA DOWNLOAD (STREAM SAFE)
// =====================================================
process SRA_DOWNLOAD {

    tag "$id"
    publishDir "${params.outdir}/input", mode: 'copy'

    input:
    val id

    output:
    path "*.fastq"

    script:
    """
    set -euo pipefail

    fasterq-dump $id --split-files -O .

    cat ${id}_*.fastq > ${id}.fastq
    """
}


// =====================================================
// FASTQC RAW
// =====================================================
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


// =====================================================
// TRIMMING (SE SAFE, PE COLLAPSED)
// =====================================================
process TRIM {

    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    path reads

    output:
    path "trimmed.fastq"

    script:
    """
    set -euo pipefail

    if ls *_1.fastq >/dev/null 2>&1 && ls *_2.fastq >/dev/null 2>&1; then

        trimmomatic PE \
            *_1.fastq *_2.fastq \
            trimmed_1.fastq trimmed_1.unpaired.fastq \
            trimmed_2.fastq trimmed_2.unpaired.fastq \
            SLIDINGWINDOW:4:20 MINLEN:50

        cat trimmed_1.fastq trimmed_2.fastq > trimmed.fastq

    else
        trimmomatic SE \
            $reads \
            trimmed.fastq \
            SLIDINGWINDOW:4:20 MINLEN:50
    fi
    """
}


// =====================================================
// FASTQC TRIMMED
// =====================================================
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


// =====================================================
// SPADES ASSEMBLY
// =====================================================
process SPADES {

    publishDir "${params.outdir}/assembly", mode: 'copy'

    input:
    path reads

    output:
    path "contigs.fasta"

    script:
    """
    set -euo pipefail

    spades.py \
        -s $reads \
        -o spades_out

    cp spades_out/contigs.fasta contigs.fasta
    """
}


// =====================================================
// MAPPING (FIXED BAM PIPELINE)
// =====================================================
process MAP {

    publishDir "${params.outdir}/mapping", mode: 'copy'

    input:
    path reads
    path ref

    output:
    path "mapped.bam"

    script:
    """
    set -euo pipefail

    bwa index $ref

    bwa mem $ref $reads \
        | samtools view -bS - \
        | samtools sort -o mapped.bam

    samtools index mapped.bam
    """
}


// =====================================================
// COVERAGE PLOT
// =====================================================
process COVERAGE {

    publishDir "${params.outdir}/coverage", mode: 'copy'

    input:
    path bam

    output:
    path "coverage_main_contig.pdf"
    path "coverage_histogram.pdf"
    path "coverage_stats.txt"

    script:
    """
    set -euo pipefail

    # Generate depth
    samtools depth $bam > depth.txt

    python - << 'EOF'
import matplotlib.pyplot as plt
from collections import defaultdict

depth = defaultdict(list)

# -----------------------------
# READ DEPTH FILE
# -----------------------------
with open("depth.txt") as f:
    for line in f:
        ref, pos, cov = line.split()
        depth[ref].append(int(cov))

# -----------------------------
# SELECT MAIN CONTIG
# -----------------------------
main_contig = max(depth, key=lambda x: len(depth[x]))

cov = depth[main_contig]
pos = list(range(1, len(cov) + 1))

# -----------------------------
# PLOT 1: COVERAGE CURVE
# -----------------------------
plt.figure()
plt.plot(pos, cov)
plt.xlabel("Position")
plt.ylabel("Coverage")
plt.title(f"Coverage: {main_contig}")
plt.tight_layout()
plt.savefig("coverage_main_contig.pdf")

# -----------------------------
# PLOT 2: HISTOGRAM
# -----------------------------
all_cov = [c for values in depth.values() for c in values]

plt.figure()
plt.hist(all_cov, bins=50)
plt.xlabel("Coverage")
plt.ylabel("Frequency")
plt.title("Coverage Distribution")
plt.tight_layout()
plt.savefig("coverage_histogram.pdf")

# -----------------------------
# STATS
# -----------------------------
mean_cov = sum(all_cov) / len(all_cov)
max_cov = max(all_cov)
min_cov = min(all_cov)

with open("coverage_stats.txt", "w") as out:
    out.write(f"Main contig: {main_contig}\\n")
    out.write(f"Mean coverage: {mean_cov:.2f}\\n")
    out.write(f"Min coverage: {min_cov}\\n")
    out.write(f"Max coverage: {max_cov}\\n")

EOF
    """
}
