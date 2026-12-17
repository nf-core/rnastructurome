// QC gate: checks reads, alignments, reactivity signal and replicate agreement, and reports each check as PASS, WARN or FAIL

include { QC_DMS_SIGNAL     } from '../../../modules/local/qc/dms_signal/main'
include { SAMTOOLS_COVERAGE } from '../../../modules/nf-core/samtools/coverage/main'
include {
    isSmallReference
    parseCoverageMeanDepth
    parseFlagstatMappedPct
    parseStarLogMappedPct
    parseRfcountSummaryRow
    parseRfcorrelateMatrix
    fastqcGateFails
    qcCheck
    qcGateMode
    qcRead
} from '../utils_nfcore_rnastructurome_pipeline'

workflow QC_GATE {

    take:
    ch_fastqc_post_zip      // channel: [ val(meta), path(zips) ], post-trim FastQC
    ch_mapped_stats         // channel: [ val(meta), path(stats) ], STAR Log.final.out on the genome route, samtools flagstat after deduplication on the transcriptome route
    ch_bam_bai              // channel: [ val(meta), path(bam), path(bai) ], after deduplication
    ch_reference_fasta_map  // channel: value map of reference key to [ meta, fasta ]
    ch_rfcount_summary      // channel: [ val(meta), path(summary.tsv) ]
    ch_rfcount_rc           // channel: [ val(meta), path(rc) ]
    ch_correlation_pearson  // channel: [ val(meta), path(matrix.csv) ]
    ch_correlation_spearman // channel: [ val(meta), path(matrix.csv) ]

    main:

    // FastQC modules that pass on healthy chemical-probing reads; Per tile sequence quality only warns
    def fastqcStopModules = [
        'Basic Statistics', 'Per base sequence quality',
        'Per sequence quality scores', 'Per base N content', 'Adapter Content'
    ]
    def minQualityReadsPct = params.qc_fastqc_quality_min_reads_pct as double

    def ch_fastqc_rows = ch_fastqc_post_zip.flatMap { meta, zips ->
        def subject = meta.id.toString()
        def (fails, err) = qcRead { fastqcGateFails(zips, fastqcStopModules, minQualityReadsPct) }
        if (err) {
            return [ qcCheck('FastQC', subject, false, "could not read the FastQC report: ${err}", false) ]
        }
        def rows = []
        def tileFails = fastqcGateFails(zips, ['Per tile sequence quality'])
        if (tileFails) {
            rows << qcCheck('FastQC per-tile quality', subject, false, 'Per tile sequence quality failed', false)
        }
        // Per-base quality that fails only where few reads reach (variable-length uploads) warns instead of failing
        if (fastqcGateFails(zips, ['Per base sequence quality']) - fails) {
            rows << qcCheck('FastQC read-tail quality', subject, false, "Per base sequence quality fails only on positions reached by fewer than ${minQualityReadsPct}% of reads", false)
        }
        rows << qcCheck('FastQC', subject, fails.isEmpty(), fails ? "failed: ${fails.unique().join(', ')}" : 'no failing module')
        rows
    }

    // Mapped %, except on viral genomes and under --qc_gate_on_depth, where the reference holds only part of the library
    // STAR leaves unmapped reads out of its BAM, so flagstat would always say 100% there: STAR samples use its log
    def ch_mapped_rows = ch_mapped_stats
        .combine(ch_reference_fasta_map)
        .filter { meta, _stats, ref_map -> !params.qc_gate_on_depth && !isSmallReference(meta, ref_map) }
        .map { meta, stats, _ref_map ->
            def subject = meta.id.toString()
            def fromStar = stats.name.endsWith('Log.final.out')
            def source = fromStar ? 'the STAR log' : 'samtools flagstat'
            def (pct, err) = qcRead { fromStar ? parseStarLogMappedPct(stats) : parseFlagstatMappedPct(stats) }
            if (err) {
                return qcCheck('Mapped reads', subject, false, "could not read ${source}: ${err}", false)
            }
            qcCheck('Mapped reads', subject, pct >= params.qc_min_mapped_pct, "${pct}% mapped, from ${source} (minimum ${params.qc_min_mapped_pct}%)")
        }

    SAMTOOLS_COVERAGE (
        ch_bam_bai
            .combine(ch_reference_fasta_map)
            .filter { meta, _bam, _bai, ref_map -> params.qc_gate_on_depth || isSmallReference(meta, ref_map) }
            .map { meta, bam, bai, _ref_map -> [ meta, bam, bai ] },
        channel.value([ [], [], [] ])
    )

    def ch_depth_rows = SAMTOOLS_COVERAGE.out.coverage
        .combine(ch_reference_fasta_map)
        .flatMap { meta, coverage, ref_map ->
            def subject = meta.id.toString()
            def (parsed, err) = qcRead { parseCoverageMeanDepth(coverage) }
            if (err) {
                return [ qcCheck('Mean read depth', subject, false, "could not read samtools coverage: ${err}", false) ]
            }
            def (depth, contig, contigDepth) = parsed
            def rows = []
            // Per record on viral genomes only, as in a many-record ncRNA set some records always get no reads
            if (isSmallReference(meta, ref_map) && contigDepth < params.qc_min_mean_depth) {
                rows << qcCheck('Mean read depth per record', subject, false, "${Math.round(contigDepth * 100) / 100.0d}x on ${contig} (minimum ${params.qc_min_mean_depth}x)", false)
            }
            rows << qcCheck('Mean read depth', subject, depth >= params.qc_min_mean_depth, "${depth}x over the reference (minimum ${params.qc_min_mean_depth}x)")
            rows
        }

    // Treated and untreated samples are matched on sample_group and replicate only
    def ch_rfcount_rows = ch_rfcount_summary
        .filter { meta, _tsv -> meta.sample_group && meta.replicate }
        .map { meta, tsv ->
            def (row, err) = qcRead { parseRfcountSummaryRow(tsv) }
            [ "${meta.sample_group}_${meta.replicate}".toString(), (meta.condition ?: 'treated').toString().toLowerCase(), row, err ]
        }
    def ch_rfcount_treated   = ch_rfcount_rows.filter { row -> row[1] == 'treated' }.map { group, _condition, row, err -> [ group, row, err ] }
    def ch_rfcount_untreated = ch_rfcount_rows.filter { row -> row[1] == 'untreated' }.map { group, _condition, row, err -> [ group, row, err ] }

    // Advisory only: per-base shares are not corrected for base composition, and pct_mutated saturates on long reads
    def ch_signal_rows = ch_rfcount_treated
        .join(ch_rfcount_untreated)
        .flatMap { group, treated, treatedErr, untreated, untreatedErr ->
            if (treatedErr || untreatedErr) {
                return [ qcCheck('Untreated background uniformity', group, false, "could not read the rf-count summary: ${treatedErr ?: untreatedErr}", false) ]
            }
            def shares = [ untreated.pct_a, untreated.pct_c, untreated.pct_g, untreated.pct_u ]
            def spread = Math.round((shares.max() - shares.min()) * 100) / 100.0d
            def rows = [
                qcCheck('Untreated background uniformity', group, spread <= params.qc_max_untreated_base_spread,
                    "untreated per-base mutation shares spread over ${spread} points (maximum ${params.qc_max_untreated_base_spread})", false)
            ]
            if (treated.pct_mutated != null && untreated.pct_mutated != null) {
                rows << qcCheck('Mutation rate', group, treated.pct_mutated > untreated.pct_mutated,
                    "${treated.pct_mutated}% of treated and ${untreated.pct_mutated}% of untreated alignments mutated", false)
                if (params.qc_min_treated_mutation_rate > 0) {
                    rows << qcCheck('Mutation rate floor', group, treated.pct_mutated >= params.qc_min_treated_mutation_rate,
                        "${treated.pct_mutated}% of treated alignments mutated (minimum ${params.qc_min_treated_mutation_rate}%)", false)
                }
            }
            rows
        }

    // rf-norm may borrow another group's control, but these checks compare only within a group, so say when one has none
    def ch_no_untreated_rows = ch_rfcount_treated
        .map { group, _row, _err -> [ group, true ] }
        .join(ch_rfcount_untreated.map { group, _row, _err -> [ group, true ] }, remainder: true)
        .filter { _group, treated, untreated -> treated && !untreated }
        .combine(ch_rfcount_untreated.count())
        .filter { _group, _treated, _untreated, untreated_samples -> untreated_samples > 0 }
        .map { group, _treated, _untreated, _untreated_samples ->
            qcCheck('Untreated control', group, false, 'no untreated sample with this sample_group and replicate, so the untreated background, mutation rate and DMS signal checks were not run', false)
        }

    // DMS below pH 8 modifies A and C, so they must carry more treated mutations than G and U
    def ch_rc_by_group = ch_rfcount_rc
        .filter { meta, _rc -> meta.sample_group && meta.replicate }
        .map { meta, rc -> [ "${meta.sample_group}_${meta.replicate}".toString(), (meta.condition ?: 'treated').toString().toLowerCase(), meta, rc ] }

    def ch_dms_treated_rc = ch_rc_by_group
        .filter { _group, condition, meta, _rc ->
            condition == 'treated' && (meta.method ?: '').toString().toLowerCase() == 'dms' && !(meta.pH && (meta.pH as Double) >= 8.0)
        }
        .map { group, _condition, meta, rc -> [ group, meta, rc ] }

    def ch_untreated_rc = ch_rc_by_group
        .filter { _group, condition, _meta, _rc -> condition == 'untreated' }
        .map { group, _condition, _meta, rc -> [ group, rc ] }

    QC_DMS_SIGNAL (
        ch_dms_treated_rc
            .combine(ch_untreated_rc, by: 0)
            .map { _group, meta, treated_rc, untreated_rc -> [ meta, treated_rc, untreated_rc ] }
    )

    def ch_dms_rows = QC_DMS_SIGNAL.out.tsv.map { meta, tsv ->
        def subject = meta.id.toString()
        def (fields, err) = qcRead { tsv.readLines()[1].split('\t') }
        if (err) {
            return qcCheck('DMS signal', subject, false, "could not read the DMS signal table: ${err}", false)
        }
        def skipped = fields[1] as Integer
        def (a, c, g, u) = fields[2..5].collect { pct -> pct as Double }
        qcCheck('DMS signal', subject, a + c > g + u,
            "A+C ${String.format('%.2f', a + c)}% and G+U ${String.format('%.2f', g + u)}% of treated mutations (${skipped} sites mutated in over ${params.qc_max_untreated_site_rate} of untreated reads skipped)")
    }

    def ch_correlation_rows = ch_correlation_pearson
        .map { meta, matrix -> [ 'Replicate correlation (Pearson)', meta, matrix ] }
        .mix(ch_correlation_spearman.map { meta, matrix -> [ 'Replicate correlation (Spearman)', meta, matrix ] })
        .map { check, meta, matrix ->
            def subject = meta.id.toString()
            def (stats, err) = qcRead { parseRfcorrelateMatrix(matrix) }
            if (err) {
                return qcCheck(check, subject, false, "could not read the rf-correlate matrix: ${err}", false)
            }
            if (!stats.pairs) {
                return qcCheck(check, subject, false, 'no replicate pair could be compared, as rf-correlate gave NaN for every pair', false)
            }
            qcCheck(check, subject, stats.min_corr >= params.qc_min_correlation, "lowest pairwise correlation ${stats.min_corr} (minimum ${params.qc_min_correlation})")
        }

    // Under --qc_gate stop the first FAIL ends the run, after it is recorded in pipeline_info/qc_gate/qc_gate_failed.tsv
    def stopOnFail = qcGateMode() == 'stop'
    def ch_rows = ch_fastqc_rows
        .mix(ch_mapped_rows, ch_depth_rows, ch_signal_rows, ch_no_untreated_rows, ch_dms_rows, ch_correlation_rows)
        .map { row ->
            if (stopOnFail && row[2] == 'FAIL') {
                def failed = file("${params.outdir}/pipeline_info/qc_gate/qc_gate_failed.tsv")
                // A storage error here must not hide the QC failure; S3 and GCS cannot append, so the file is written whole
                try {
                    failed.parent.mkdirs()
                    failed.text = row.join('\t') + '\n'
                } catch (Exception e) {
                    log.warn("[QC gate] Could not write ${failed}: ${e.message}")
                }
                error("[QC gate] ${row[0]} failed for ${row[1]}: ${row[3]}. Use --qc_gate warn to finish the run and report it instead.")
            }
            row
        }

    def ch_report = ch_rows
        .map { check, subject, status, details -> "${check}\t${subject}\t${status}\t${details}" }
        .collectFile(
            name: 'qc_gate_report.tsv',
            seed: "check\tsubject\tstatus\tdetails",
            newLine: true,
            sort: true,
            storeDir: "${params.outdir}/pipeline_info/qc_gate"
        )

    def mqcHeader = [
        "# id: 'qc_gate'",
        "# section_name: 'QC gate'",
        "# description: 'Checks run by --qc_gate. A FAIL stops the run under --qc_gate stop; a WARN never does.'",
        "# plot_type: 'table'",
        "# pconfig:",
        "#     id: 'qc_gate_table'",
        "#     namespace: 'QC gate'",
        "Row\tSample or group\tCheck\tStatus\tDetails"
    ].join('\n')

    def ch_multiqc = ch_rows
        .map { check, subject, status, details -> "${subject}: ${check}\t${subject}\t${check}\t${status}\t${details}" }
        .collectFile(name: 'qc_gate_mqc.tsv', seed: mqcHeader, newLine: true, sort: true)

    emit:
    report  = ch_report  // channel: path(qc_gate_report.tsv)
    multiqc = ch_multiqc // channel: path(qc_gate_mqc.tsv)
}
