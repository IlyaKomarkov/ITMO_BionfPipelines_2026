nextflow.enable.dsl=2

// =============================
// IMPORT MODULES
// =============================
include { SRA_DOWNLOAD }   from './modules/sra_download'
include { FASTQC_RAW; FASTQC_TRIM } from './modules/fastqc'
include { TRIM }           from './modules/trim'
include { SPADES }         from './modules/spades'
include { MAP }            from './modules/map'
include { COVERAGE }       from './modules/coverage'
include { VARIANT_CALLING } from './modules/variant_calling'


// =============================
// WORKFLOW
// =============================
workflow {

    // -------------------------
    // INPUT CHECK
    // -------------------------
    if (!params.input)
        error "ERROR: provide --input (FASTQ file or SRA ID)"

    // -------------------------
    // INPUT CHANNEL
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
    // TRIMMED QC
    // -------------------------
    FASTQC_TRIM(trimmed_ch)

    // -------------------------
    // REFERENCE (USER OR ASSEMBLY)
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

    // -------------------------
    // VARIANT CALLING
    // -------------------------
    VARIANT_CALLING(bam_ch, ref_ch)
}
