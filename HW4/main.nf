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
        reads_ch = Channel
            .fromPath(params.csv)
            .splitCsv(header: true)
            .map { row -> 
                tuple(row.sample_id, row.group, row.sra_id) 
            }
            | SRA_DOWNLOAD
    } else if (params.input) {
        reads_ch = SRA_DOWNLOAD(Channel.of(tuple("sample1", "default", params.input)))
    } else {
        error "Provide --input or --csv"
    }

    // -------------------------
    // RAW QC
    // -------------------------
    FASTQC_RAW(
        reads_ch.map { sample_id, group, reads -> tuple(sample_id, reads) }
    )

    // -------------------------
    // TRIM
    // -------------------------
    trimmed_ch = TRIM(
        reads_ch.map { sample_id, group, reads -> tuple(sample_id, reads) }
    ).reads

    // -------------------------
    // TRIM QC
    // -------------------------
    FASTQC_TRIM(
        trimmed_ch.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2) }
    )

    // -------------------------
    // REFERENCE
    // -------------------------
    if( params.ref ) {
        ref_ch = Channel.fromPath(params.ref)
    } else {
        ref_ch = SPADES(
            trimmed_ch.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2) }
        ).contigs
    }

    // -------------------------
    // MAPPING
    // -------------------------
    bam_ch = MAP(
        trimmed_ch
            .map { sample_id, r1, r2 -> tuple(sample_id, r1, r2) }
            .join(ref_ch)
            .map { sample_id, r1, r2, ref -> tuple(sample_id, r1, r2, ref) }
    )

    // -------------------------
    // COVERAGE
    // -------------------------
    COVERAGE(
        bam_ch.map { sample_id, bam -> tuple(sample_id, bam) }
    )

    // -------------------------
    // VARIANT CALLING
    // -------------------------
    variant_input = bam_ch
        .map { sample_id, bam -> tuple(sample_id, bam) }
        .join(ref_ch)
        .map { sample_id, bam, ref -> tuple(sample_id, bam, ref) }
    
    VARIANT_CALLING(variant_input)

    // -------------------------
    // VARIANT FILTERING
    // -------------------------
    FILTER_VARIANTS(VARIANT_CALLING.out)
}
