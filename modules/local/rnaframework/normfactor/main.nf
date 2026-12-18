process RNAFRAMEWORK_RFNORMFACTOR {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/rnaframework_viennarna_findutils:b45ef244a4b76e70' :
        'community.wave.seqera.io/library/rnaframework_viennarna_findutils:bacfe0c5d334edde' }"

    input:
    tuple val(meta), path(treated), path(untreated), path(denatured), path(rci_files)

    output:
    tuple val(meta), path("${prefix}.norm_factors.txt"), emit: factors, optional: true
    tuple val(meta), path("${prefix}.rfnormfactor.log"), emit: log, optional: true
    tuple val("${task.process}"), val('rnaframework'), eval("rf-normfactor -h 2>&1 | grep -oE 'v[0-9]+\\.[0-9]+\\.[0-9]+' | sed 's/v//' | head -1 | grep . || echo unknown"), topic: versions, emit: versions_rnaframework

    when:
    task.ext.when == null || task.ext.when

    script:
    def args           = task.ext.args ?: ''
    prefix             = task.ext.prefix ?: "${meta.id}"
    // Staged file names are unique (a shared control can't be staged twice under the same name), so the
    // positional -t/-u/-d order (which repeats a shared control per treated sample) is carried in meta.
    def treatedNames   = (treated instanceof List ? treated : [treated]).collect { f -> f.name }
    def untreatedNames = untreated ? (untreated instanceof List ? untreated : [untreated]).collect { f -> f.name } : []
    def denaturedNames = denatured ? (denatured instanceof List ? denatured : [denatured]).collect { f -> f.name } : []
    def alignNames     = (treatedNames + untreatedNames + denaturedNames).unique()
    def treatedOrder   = meta.nf_treated_order   ?: treatedNames
    def untreatedOrder = meta.nf_untreated_order ?: untreatedNames
    def denaturedOrder = meta.nf_denatured_order ?: denaturedNames
    """
    export TERM="\${TERM:-xterm}"
    rfnormfactor_log_tmp="${prefix}.rfnormfactor.log"

    # rf-normfactor requires every input RC file to contain the SAME transcript set (it errors with
    # "Provided RC files have unequal sizes" otherwise). On the genome route, the per-sample coverage
    # pre-filter in rf-rctools extract leaves treated/untreated covering different transcripts. Align
    # the UNIQUE staged RC files to their common transcript set by re-extracting them
    # (see bin/rfnormfactor_align_rc.sh); transcript order is identical across outputs.
    align_files=(${alignNames.collect { n -> "\"${n}\"" }.join(' ')})
    set +e
    rfnormfactor_align_rc.sh "${prefix}" aligned "\${align_files[@]}"
    align_status=\$?
    set -e

    # Build the positionally-paired -t/-u/-d lists from the meta order (repeats a shared control once
    # per treated sample). Each name points at its aligned copy; repeats reuse the same aligned file.
    aligned_list() { local out=""; for f in "\$@"; do out+="aligned/\${f},"; done; echo "\${out%,}"; }
    treated_order=(${treatedOrder.collect { n -> "\"${n}\"" }.join(' ')})
    untreated_order=(${untreatedOrder ? untreatedOrder.collect { n -> "\"${n}\"" }.join(' ') : ''})
    denatured_order=(${denaturedOrder ? denaturedOrder.collect { n -> "\"${n}\"" }.join(' ') : ''})
    treated_arg="-t \$(aligned_list "\${treated_order[@]}")"
    untreated_arg=""
    [[ \${#untreated_order[@]} -gt 0 ]] && untreated_arg="-u \$(aligned_list "\${untreated_order[@]}")"
    denatured_arg=""
    [[ \${#denatured_order[@]} -gt 0 ]] && denatured_arg="-d \$(aligned_list "\${denatured_order[@]}")"

    # Best-effort: rf-normfactor can legitimately fail to produce factors (e.g. "No bases covered
    # across all samples" when no base meets -mc across every sample). Cross-experiment normalisation
    # is auto-enabled, so a shortfall must NOT break the run — capture the status, warn, and emit no
    # factor file. The subworkflow then leaves rf-norm to normalise this reference per-sample.
    # No transcript covered in every sample is the same shortfall.
    set +e
    if [[ "\${align_status}" -eq 0 ]]; then
        rf-normfactor \\
            -p ${task.cpus} \\
            -o ${prefix}.norm_factors.txt \\
            -ow \\
            ${args} \\
            \${treated_arg} \\
            \${untreated_arg} \\
            \${denatured_arg} 2>&1 | tee "\${rfnormfactor_log_tmp}"
        nf_status="\${PIPESTATUS[0]}"
    else
        nf_status="\${align_status}"
    fi
    set -e

    mv "\${rfnormfactor_log_tmp}" ${prefix}.rfnormfactor.log || true

    # A thread that dies drops its transcripts from the calculation, so factors written after a crash are not used
    if grep -q "terminated abnormally" ${prefix}.rfnormfactor.log 2>/dev/null; then
        echo "[RNAFRAMEWORK_RFNORMFACTOR] rf-normfactor threads crashed for '${prefix}' (see ${prefix}.rfnormfactor.log); discarding its factors" >&2
        nf_status=1
    fi

    if [[ "\${nf_status}" -ne 0 || ! -s "${prefix}.norm_factors.txt" ]]; then
        echo "[RNAFRAMEWORK_RFNORMFACTOR] rf-normfactor did not produce normalisation factors for '${prefix}' (exit \${nf_status}); rf-norm will fall back to per-sample normalisation for this reference. If coverage is the cause, lower --rfnorm_normfactor_min_coverage." >&2
        rm -f "${prefix}.norm_factors.txt"
    fi

    # rf-norm cannot scale by a factor of 0 or NaN, so stop here with the samples named instead of failing in rf-norm
    if [[ -s "${prefix}.norm_factors.txt" ]]; then
        zero_factor_samples="\$(awk -F'\\t' 'NR == 1 { perbase = (\$2 ~ /^[ACGTU]\$/); next } /^#/ || NF < 2 { next } { bad = 0; if (perbase) { for (i = 2; i <= NF; i++) { if (\$i == "NaN") continue; n = split(\$i, p, ","); if (!(p[n] + 0 > 0)) bad = 1 } } else if (!(\$NF + 0 > 0)) bad = 1; if (bad) print \$1 }' "${prefix}.norm_factors.txt" | paste -sd, - | sed 's/,/, /g')"
        if [[ -n "\${zero_factor_samples}" ]]; then
            echo "[RNAFRAMEWORK_RFNORMFACTOR] rf-normfactor gave a normalisation factor of 0 or NaN for \${zero_factor_samples} (reference '${prefix}'; factors in ${prefix}.norm_factors.txt). Over the bases used for normalisation, these treated samples have no reactivity above 0: they show no more modification than their untreated control, often because they are sequenced much less deeply than the other samples, lack signal, or are mislabelled. rf-norm cannot scale by 0, so the run stops here. Check those samples, then leave them out of the samplesheet, or rerun with --rfnorm_use_normfactor false to normalise each sample on its own." >&2
            exit 1
        fi
    fi

    # rf-normfactor prints its version banner only under -h and exits non-zero; capture with '|| true'
    # so 'set -o pipefail' does not abort, and fall back to 'unknown' if no version is found.
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "${args}"
    touch ${prefix}.norm_factors.txt
    touch ${prefix}.rfnormfactor.log
    """
}
