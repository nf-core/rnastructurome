process RNAFRAMEWORK_RFJACKKNIFE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/rnaframework_viennarna_findutils:b45ef244a4b76e70' :
        'community.wave.seqera.io/library/rnaframework_viennarna_findutils:bacfe0c5d334edde' }"

    input:
    tuple val(meta), path(xml, stageAs: "input*/*")
    path reference

    output:
    tuple val(meta), path("${prefix}_jackknife/*.csv"), emit: csv
    tuple val(meta), path("${prefix}_jackknife/*.pdf"), emit: heatmap, optional: true
    tuple val(meta), path("${prefix}_jackknife/rfjackknife.log"), emit: log, optional: true
    tuple val("${task.process}"), val('rnaframework'), eval("rf-jackknife -h 2>&1 | sed -nE 's/.*v([0-9]+\\.[0-9]+\\.[0-9]+).*/\\1/p' | head -1 | grep . || echo unknown"), topic: versions, emit: versions_rnaframework

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    // XMLs per experiment, in staging order; without it every XML belongs to one experiment.
    def sizes = meta.jackknife_experiment_sizes ?: [ xml instanceof List ? xml.size() : 1 ]
    """
    export TERM="\${TERM:-xterm}"
    log_tmp="\$(mktemp "${prefix}_jackknife.XXXXXX.log")"

    # Each XML is staged in its own input*/ folder; rebuild one folder per experiment, which --only-common compares.
    sizes=(${sizes.join(' ')})
    _input_dirs=()
    while IFS= read -r d; do
        _input_dirs+=( "\${d}" )
    done < <(printf '%s\\n' input*/ | sort -t t -k2,2n)
    if [[ \${#_input_dirs[@]} -ne ${sizes.sum()} ]]; then
        echo "[RNAFRAMEWORK_RFJACKKNIFE] staged input dir count (\${#_input_dirs[@]}) != expected (${sizes.sum()})." >&2
        exit 1
    fi
    idx=0
    for k in "\${!sizes[@]}"; do
        expdir="experiment\$((k + 1))"
        mkdir -p "\${expdir}"
        targets=()
        for ((j = 0; j < sizes[k]; j++)); do
            for x in "\${_input_dirs[idx]}"*.xml; do
                [[ -e "\${x}" ]] && targets+=( "\${PWD}/\${x}" )
            done
            idx=\$((idx + 1))
        done
        if [[ \${#targets[@]} -gt 0 ]]; then
            printf '%s\\0' "\${targets[@]}" | xargs -0 sh -c '[ \$# -eq 0 ] || ln -sf -- "\$@" "\$0"' "\${expdir}"
        fi
    done

    rf-jackknife \\
        -p ${task.cpus} \\
        -o ${prefix}_jackknife \\
        -ow \\
        -r ${reference} \\
        ${args} \\
        experiment*/ 2>&1 | tee "\${log_tmp}"

    # Strip CR-based progress animation and ANSI escape codes; keep only results
    perl -pe 's/\\r/\\n/g; s/\\e\\[[0-9;]*[A-Za-z]//g' "\${log_tmp}" \\
        | grep -v 'Jackknifing folding parameters' \\
        | cat -s \\
        > "\${log_tmp}.clean"
    mv "\${log_tmp}.clean" "\${log_tmp}"

    mkdir -p ${prefix}_jackknife
    mv "\${log_tmp}" ${prefix}_jackknife/rfjackknife.log
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}_jackknife

    cat <<-END_CSV > ${prefix}_jackknife/FMI.csv
    FMI;-2;-1;0
    1.0;0.72;0.75;0.60
    1.2;0.70;0.78;0.65
    END_CSV

    touch ${prefix}_jackknife/rfjackknife.log
    """
}
