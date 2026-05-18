nextflow.enable.dsl=2

// =====================
// MODULES
// =====================
include { SRA_DOWNLOAD }    from './modules/sra_download'
include { FASTQC_RAW }      from './modules/fastqc'
include { FASTQC_TRIM }     from './modules/fastqc'
include { TRIM }            from './modules/trim'
include { SPADES }          from './modules/spades'
include { MAP }             from './modules/map'
include { COVERAGE }        from './modules/coverage'
include { VARIANT_CALLING } from './modules/variant_calling'


workflow {

    if (!params.input)
        error "Provide --input"

    // -------------------------
    // INPUT
    // -------------------------
    reads_ch = SRA_DOWNLOAD(Channel.of(params.input)).reads

    // -------------------------
    // RAW QC
    // -------------------------
    FASTQC_RAW(reads_ch)

    // -------------------------
    // TRIM
    // -------------------------
    trimmed_ch = TRIM(reads_ch).reads

    // -------------------------
    // TRIM QC
    // -------------------------
    FASTQC_TRIM(trimmed_ch)

    // -------------------------
    // REFERENCE
    // -------------------------
    // decide if reference is provided
    if( params.ref ) {

        ref_ch = Channel.fromPath(params.ref)

    } else {

        ref_ch = SPADES(trimmed_ch).contigs
    }



    // -------------------------
    // MAPPING
    // -------------------------
    bam_input = trimmed_ch.combine(ref_ch)

    bam_ch = MAP(bam_input)


   // -------------------------
   // COVERAGE
   // -------------------------
   COVERAGE(bam_ch)


   // -------------------------
   // VARIANT CALLING (FIXED)
   // -------------------------
   variant_input = bam_ch.combine(ref_ch)
   VARIANT_CALLING(variant_input)
}
