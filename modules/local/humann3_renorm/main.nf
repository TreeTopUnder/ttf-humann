// Local copy of nf-core/humann3/renorm, patched for HUMAnN 3.9.
// Changes vs nf-core: container/conda pin 3.9, versions.yml, output named
// ${prefix}.tsv.gz (prefix set in modules.config).

process HUMANN3_RENORM {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/humann:3.9--py312hdfd78af_0'
        : 'quay.io/biocontainers/humann:3.9--py312hdfd78af_0'}"

    input:
    tuple val(meta), path(input)

    output:
    tuple val(meta), path("${prefix}.tsv.gz"), emit: renorm
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}_renorm"
    """
    export HOME="\${HOME:-/tmp}"
    if [[ ${input} == *.gz ]]; then
        gunzip -c ${input} > input.tsv
    else
        cp ${input} input.tsv
    fi

    humann_renorm_table \\
        --input input.tsv \\
        --output ${prefix}.tsv \\
        ${args}

    gzip -n ${prefix}.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}_renorm"
    """
    echo -e "# Feature\\t${meta.id}\\nUNMAPPED\\t1.0" | gzip > ${prefix}.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """
}
