process GTF_CHECK_GENOME {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12.12'
        : 'quay.io/biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(gtf), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.gtf_genome_check.tsv"), emit: report
    tuple val("${task.process}"), val('python'), eval("python3 --version 2>&1 | sed 's/^Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    // fails the task when a GTF contig is missing from the genome or a feature runs past its contig end
    """
    check_gtf_genome.py \\
        --gtf "${gtf}" \\
        --fasta "${fasta}" \\
        --name "${meta.id}" \\
        --report "${meta.id}.gtf_genome_check.tsv"
    """

    stub:
    """
    printf '%s\\tOK: stub\\n' "${meta.id}" > ${meta.id}.gtf_genome_check.tsv
    """
}
