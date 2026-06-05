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
include { FILTER_VARIANTS } from './modules/filter_variants'


workflow {

    // -------------------------
    // INPUT
    // -------------------------
    if (params.csv) {
        // Multi-sample CSV input
        reads_ch = Channel
            .fromPath(params.csv)
            .splitCsv(header: true)
            .map { row -> 
                tuple(row.sample_id, row.group, row.sra_id) 
            }
            | SRA_DOWNLOAD
            | map { sample_id, group, sra_id, reads ->
                tuple(sample_id, group, reads)
            }
    } else if (params.input) {
        // Single sample (backward compatible)
        reads_ch = SRA_DOWNLOAD(Channel.of(params.input)).reads
            | map { reads -> 
                tuple("sample1", "default", reads) 
            }
    } else {
        error "Provide --input or --csv"
    }

    // -------------------------
    // RAW QC
    // -------------------------
    FASTQC_RAW(reads_ch.map { sample_id, group, reads -> reads })

    // -------------------------
    // TRIM
    // -------------------------
    trimmed_ch = TRIM(reads_ch.map { sample_id, group, reads -> reads }).reads
        | map { reads ->
            tuple("sample1", "default", reads)
        }

    // -------------------------
    // TRIM QC
    // -------------------------
    FASTQC_TRIM(trimmed_ch.map { sample_id, group, reads -> reads })

    // -------------------------
    // REFERENCE
    // -------------------------
    // decide if reference is provided
    if( params.ref ) {

        ref_ch = Channel.fromPath(params.ref)

    } else {

        ref_ch = SPADES(trimmed_ch.map { sample_id, group, reads -> reads }).contigs
    }


    // -------------------------
    // MAPPING
    // -------------------------
    bam_input = trimmed_ch
        .map { sample_id, group, reads -> reads }
        .combine(ref_ch)

    bam_ch = MAP(bam_input)


    // -------------------------
    // COVERAGE
    // -------------------------
    COVERAGE(bam_ch)


    // -------------------------
    // VARIANT CALLING
    // -------------------------
    variant_input = bam_ch.combine(ref_ch)
    VARIANT_CALLING(variant_input)


    // -------------------------
    // VARIANT FILTERING (NEW)
    // -------------------------
    FILTER_VARIANTS(VARIANT_CALLING.out.combine(ref_ch))
}
