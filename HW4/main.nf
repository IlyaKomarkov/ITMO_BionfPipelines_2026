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

    // =============================================
    // 1. READ ALL SAMPLES TO ONE CHANNEL
    // =============================================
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
    FASTQC_RAW(reads_ch.map { sample_id, group, reads -> tuple(sample_id, reads) })

    // -------------------------
    // TRIM
    // -------------------------
    trimmed_ch = TRIM(
        reads_ch.map { sample_id, group, reads -> tuple(sample_id, reads) }
    ).reads

    // -------------------------
    // TRIM QC
    // -------------------------
    FASTQC_TRIM(trimmed_ch.map { sample_id, r1, r2 -> tuple(sample_id, r1, r2) })

    // -------------------------
    // REFERENCE
    // -------------------------
    if( params.ref ) {
        ref_ch = Channel.fromPath(params.ref).map { ref -> tuple("shared", ref) }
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
            .combine(ref_ch)
            .map { sample_id, r1, r2, ref_id, ref -> tuple(sample_id, r1, r2, ref) }
    )

    // -------------------------
    // COVERAGE
    // -------------------------
    COVERAGE(bam_ch.map { sample_id, bam -> tuple(sample_id, bam) })

    // -------------------------
    // VARIANT CALLING
    // -------------------------
    variant_ch = VARIANT_CALLING(
        bam_ch
            .map { sample_id, bam -> tuple(sample_id, bam) }
            .join(ref_ch)
            .map { sample_id, bam, ref -> tuple(sample_id, bam, ref) }
    )

    // =============================================
    // 2. ADD GROUP INFO TO VARIANTS
    // =============================================
    variants_with_group = variant_ch
        .map { sample_id, vcf -> tuple(sample_id, vcf) }
        .combine(
            reads_ch.map { sample_id, group, reads -> tuple(sample_id, group) },
            by: 0
        )
        .map { sample_id, vcf, group -> tuple(group, sample_id, vcf) }

    // =============================================
    // 3. SPLIT BY GROUP (groupTuple)
    // =============================================
    variants_by_group = variants_with_group
        .map { group, sample_id, vcf -> 
            tuple(group, [[sample_id, vcf]])
        }
        .groupTuple(by: 0)
        .map { group, samples_list ->
            // Flatten the nested list
            def flat = samples_list.flatten()
            tuple(group, flat)
        }

    // =============================================
    // 4. VIEW GROUPS (process each group)
    // =============================================
    variants_by_group
        .map { group, samples ->
            println "Processing group: ${group}"
            println "  Samples in group:"
            (0..<samples.size()).step(2).each { i ->
                println "    - ${samples[i]} -> ${samples[i+1]}"
            }
            tuple(group, samples)
        }

    // =============================================
    // 5. JOIN BACK TO ONE CHANNEL (flatMap)
    // =============================================
    all_variants = variants_by_group
        .flatMap { group, samples ->
            def result = []
            (0..<samples.size()).step(2).each { i ->
                result.add([samples[i], samples[i+1]])
            }
            result
        }
        .map { sample_id, vcf -> tuple(sample_id, vcf) }

    // -------------------------
    // VARIANT FILTERING
    // -------------------------
    FILTER_VARIANTS(all_variants)
}
