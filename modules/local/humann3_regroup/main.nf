// Local copy of nf-core/humann3/regroup, patched for HUMAnN 3.9.
// Changes vs nf-core: container/conda pin 3.9, versions.yml, groups carried on
// the sample tuple, utility mapping set in-memory (HUMAnN 3.9 config file is
// not writable in non-root containers).

process HUMANN3_REGROUP {
    tag "${meta.id}:${group}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/humann:3.9--py312hdfd78af_0'
        : 'quay.io/biocontainers/humann:3.9--py312hdfd78af_0'}"

    input:
    tuple val(meta), path(input), val(group)
    path utility_db

    output:
    tuple val(meta), path("${prefix}.tsv.gz"), emit: regroup
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_regroup"
    """
    if [[ ${input} == *.gz ]]; then
        gunzip -c ${input} > input.tsv
    else
        cp ${input} input.tsv
    fi

    UTIL_DB="${utility_db}"
    if [ -d "${utility_db}/utility_mapping" ]; then
        UTIL_DB="${utility_db}/utility_mapping"
    fi

    export HOME="\${HOME:-/tmp}"
    export HUMANN_UTILITY_MAPPING="\${UTIL_DB}"

    printf '%s\\n' \\
        'import os, sys' \\
        'import humann.config as config' \\
        'config.utility_mapping_database = os.environ["HUMANN_UTILITY_MAPPING"]' \\
        'from humann.tools.regroup_table import main' \\
        'sys.exit(main())' \\
        > run_regroup.py

    python run_regroup.py \\
        --input input.tsv \\
        --output ${prefix}.tsv \\
        --groups ${group} \\
        ${args}

    gzip -n ${prefix}.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_regroup"
    """
    echo -e "# Feature\\t${meta.id}\\nUNMAPPED\\t1.0\\nRXN-UNMAPPED\\t0.0" | gzip > ${prefix}.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """
}
