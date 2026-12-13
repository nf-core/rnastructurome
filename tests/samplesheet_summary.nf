// Local regression check: NXF_SYNTAX_PARSER=v2 nextflow -C tests/samplesheet_summary.config run tests/samplesheet_summary.nf
// Uses the real samplesheet parser and summary helpers; no analysis tasks or containers are launched.
include { samplesheetToList } from 'plugin/nf-schema'
include { summariseSamplesheetMetadata; addModuleOptionsSummary } from '../subworkflows/local/utils_nfcore_rnastructurome_pipeline/main'
include { paramsSummaryMultiqc } from '../subworkflows/nf-core/utils_nfcore_pipeline/main'

workflow {
    def fixtureDir = file(params.outdir)
    java.nio.file.Files.createDirectories(fixtureDir)
    def fastq = fixtureDir.resolve('reads.fastq.gz')
    fastq.withOutputStream { stream ->
        new java.util.zip.GZIPOutputStream(stream).withCloseable { gzip ->
            gzip.write('@read\nACGT\n+\nIIII\n'.bytes)
        }
    }

    def header = 'sample,fastq_1,method,principle,condition,sample_group,replicate,adapter_3p,adapter_5p,pH'
    def quotedHeader = '"sample","fastq_1","method","principle","condition","sample_group","replicate","adapter_3p","adapter_5p","pH"'
    def cases = [
        [name: 'plain', header: header, adapter: 'ACGT', ph: 8.5,
         rows: "s1,${fastq},DMS,MaP,treated,line,1,ACGT,,8.5\ns2,${fastq},DMS,MaP,untreated,line,1,ACGT,,9\n"],
        [name: 'quoted_ph', header: header, adapter: 'ACGT', ph: 8.5,
         rows: "s1,${fastq},DMS,MaP,treated,line,1,ACGT,,\"8.5\"\ns2,${fastq},DMS,MaP,untreated,line,1,ACGT,,\"9\"\n"],
        [name: 'quoted_headers', header: quotedHeader, adapter: 'ACGT', ph: 8.5,
         rows: "\"s1\",\"${fastq}\",\"DMS\",\"MaP\",\"treated\",\"line\",\"1\",\"ACGT\",\"\",\"8.5\"\r\n\"s2\",\"${fastq}\",\"DMS\",\"MaP\",\"untreated\",\"line\",\"1\",\"ACGT\",\"\",\"9\"\r\n"],
        [name: 'quoted_comma', header: header, adapter: 'ACGT,TGCA', ph: 8.5,
         rows: "s1,${fastq},DMS,MaP,treated,line,1,\"ACGT,TGCA\",,\"8.5\"\ns2,${fastq},DMS,MaP,untreated,line,1,\"ACGT,TGCA\",,9\n"],
        [name: 'blank_ph', header: header, adapter: 'ACGT', ph: params.pH != null ? Math.min(params.pH as double, 9.0d) : null,
         rows: "s1,${fastq},DMS,MaP,treated,line,1,ACGT,,\"\"\ns2,${fastq},DMS,MaP,untreated,line,1,ACGT,,9\n"],
        [name: 'missing_ph_column', header: 'sample,fastq_1,method,principle,condition,sample_group,replicate,adapter_3p', adapter: 'ACGT', ph: params.pH != null ? (params.pH as Double) : null,
         rows: "s1,${fastq},DMS,MaP,treated,line,1,ACGT\ns2,${fastq},DMS,MaP,untreated,line,1,ACGT\n"]
    ]

    def schema = file("${projectDir}/../assets/schema_input.json", checkIfExists: true)
    cases.each { testCase ->
        def sheet = fixtureDir.resolve("${testCase.name}.csv")
        sheet.text = testCase.header + '\n' + testCase.rows
        def sampleMetas = samplesheetToList(sheet.toString(), schema.toString()).collect { row -> row[0] }
        def summary = summariseSamplesheetMetadata(sampleMetas)
        assert summary == [principles: ['MaP'], conditions: ['treated', 'untreated'], methods: ['DMS'],
                           adapter_3p: [testCase.adapter], adapter_5p: [], pH: testCase.ph] : "${testCase.name}: ${summary}"

        def report = addModuleOptionsSummary(['Input': [samples: 2]], false, sampleMetas)
        assert report.Input.samples == 2
        assert report['Module options'].cutadapt_adapter_3p == testCase.adapter
        assert report['Module options'].rfnorm_mode == 'MAP with untreated'
        assert paramsSummaryMultiqc(report).contains(testCase.adapter)
        println "PASS: ${testCase.name}"
    }

    def decoded = summariseSamplesheetMetadata([[adapter_3p: 'ACGT,TGCA', adapter_5p: 'AC"GT\nTGCA']])
    assert decoded.adapter_3p == ['ACGT,TGCA']
    assert decoded.adapter_5p == ['AC"GT\nTGCA']
    assert summariseSamplesheetMetadata([]) == [principles: [], conditions: [], methods: [], adapter_3p: [], adapter_5p: [], pH: null]
    println 'PASS: decoded punctuation and empty metadata'
}
