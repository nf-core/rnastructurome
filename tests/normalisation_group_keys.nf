// Run with -stub and -C tests/normalisation_group_keys.config. No sequencing data or containers needed.
include { NORMALISE_REACTIVITIES } from '../subworkflows/local/normalise_reactivities/main'
include { normalisationGroupId } from '../subworkflows/local/utils_nfcore_rnastructurome_pipeline/main'

workflow {
    assert workflow.stubRun : 'This smoke test requires -stub'

    assert normalisationGroupId(['A_rep', '1']) == 'A_rep_1'
    assert normalisationGroupId(['A', 'rep_1']) == 'A_rep%5F1'
    assert normalisationGroupId(['A', 'rep%5F1']) == 'A_rep%255F1'
    assert normalisationGroupId(['HEK293T', 'rep1']) == 'HEK293T_rep1'

    // Check that underscores and literal escape sequences remain distinct at either boundary.
    def components = ['A', 'A_rep', 'rep_1', 'rep%5F1', '_', '%']
    def pairs = components.collectMany { group -> components.collect { replicate -> [group, replicate] } }
    assert pairs.collect { pair -> normalisationGroupId(pair) }.toSet().size() == pairs.size()

    def fixtureDir = file(params.outdir).resolve('inputs')
    java.nio.file.Files.createDirectories(fixtureDir)
    def samples = [
        [id: 'a_treated', sample_group: 'A_rep', replicate: '1', condition: 'treated'],
        [id: 'b_treated', sample_group: 'A', replicate: 'rep_1', condition: 'treated'],
        [id: 'b_untreated', sample_group: 'A', replicate: 'rep_1', condition: 'untreated'],
        [id: 'b_denatured', sample_group: 'A', replicate: 'rep_1', condition: 'denatured']
    ].collect { entry ->
        def meta = entry + [organism: 'human', principle: 'MaP', method: 'SHAPE']
        def rc = fixtureDir.resolve("${meta.id}.rc")
        def rci = fixtureDir.resolve("${meta.id}.rc.rci")
        rc.text = 'stub RC\n'
        rci.text = 'stub RCI\n'
        [meta, rc, rci]
    }

    NORMALISE_REACTIVITIES(
        channel.fromList(samples).map { meta, rc, _rci -> [meta, rc] },
        channel.fromList(samples).map { meta, _rc, rci -> [meta, rci] }
    )

    NORMALISE_REACTIVITIES.out.norm_groups
        .collect(flat: false)
        .subscribe { rows ->
            assert rows.size() == 4
            assert rows.collect { row -> row[0] }.toSet() == [['A_rep', '1'], ['A', 'rep_1']] as Set
        }

    NORMALISE_REACTIVITIES.out.xml
        .collect(flat: false)
        .subscribe { rows ->
            assert rows.size() == 2 : 'Distinct normalisation groups were merged'
            assert rows.collect { row -> row[0].id }.toSet() == ['A_rep_1', 'A_rep%5F1'] as Set

            rows.each { meta, xml ->
                def isA = meta.sample_group == 'A_rep'
                def expectsControls = !isA || !params.exact_untreated_pairing
                assert meta.replicate == (isA ? '1' : 'rep_1')
                assert meta.rfnorm_has_untreated == expectsControls
                assert meta.rfnorm_has_denatured == expectsControls
                assert meta.rfnorm_scoring_method == (expectsControls ? 3 : 4)

                // Inspect staged files as well as metadata to check which controls the task receives.
                def xmlFile = xml instanceof List ? xml[0] : xml
                def taskDir = xmlFile.parent.parent
                assert taskDir.resolve(isA ? 'a_treated.rc' : 'b_treated.rc').exists()
                assert !taskDir.resolve(isA ? 'b_treated.rc' : 'a_treated.rc').exists()
                assert taskDir.resolve('b_untreated.rc').exists() == expectsControls
                assert taskDir.resolve('b_denatured.rc').exists() == expectsControls
                assert taskDir.resolve(isA ? 'a_treated.rc.rci' : 'b_treated.rc.rci').exists()
            }

            def mode = params.exact_untreated_pairing ? 'exact' : 'fuzzy'
            println "PASS: distinct output IDs, structured keys, and ${mode} control pairing"
        }
}
