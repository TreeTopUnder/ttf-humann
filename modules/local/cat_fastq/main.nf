process CAT_FASTQ {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.fastq.gz"), emit: reads
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def inputs = reads instanceof List ? reads : [reads]
    if (meta.single_end || inputs.size() == 1) {
        """
        if echo "${inputs[0]}" | grep -qE '\\.gz\$'; then
            cp ${inputs[0]} ${prefix}.fastq.gz
        else
            gzip -c ${inputs[0]} > ${prefix}.fastq.gz
        fi

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            gzip: \$(gzip --version 2>&1 | head -n1 | sed 's/gzip //')
        END_VERSIONS
        """
    } else {
        """
        cat ${inputs[0]} ${inputs[1]} > ${prefix}.fastq.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            gzip: \$(gzip --version 2>&1 | head -n1 | sed 's/gzip //')
        END_VERSIONS
        """
    }

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gzip: \$(gzip --version 2>&1 | head -n1 | sed 's/gzip //')
    END_VERSIONS
    """
}
