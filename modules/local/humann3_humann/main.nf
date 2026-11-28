// Local copy of nf-core/humann3/humann, patched for HUMAnN 3.9.
// Changes vs nf-core: container/conda pin 3.9, versions.yml (not topic versions),
// concatenated FASTQ + taxonomic profile as one tuple, --remove-temp-output,
// nucleotide/protein DB path resolution for both v201901 (*.ffn.gz) and demo DBs.
// See README.md "Modules".

process HUMANN3_HUMANN {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/humann:3.9--py312hdfd78af_0'
        : 'quay.io/biocontainers/humann:3.9--py312hdfd78af_0'}"

    input:
    tuple val(meta), path(input), path(profile)
    path nucleotide_db
    path protein_db

    output:
    tuple val(meta), path("*_genefamilies.tsv.gz") , emit: genefamilies
    tuple val(meta), path("*_pathabundance.tsv.gz"), emit: pathabundance
    tuple val(meta), path("*_pathcoverage.tsv.gz") , emit: pathcoverage, optional: true
    tuple val(meta), path("*.log")                 , emit: log
    path "versions.yml"                            , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    resolve_nuc_db() {
        local root="\$1"
        if [ -d "\${root}/chocophlan" ]; then
            echo "\${root}/chocophlan"
            return
        fi
        echo "\${root}"
    }

    resolve_prot_db() {
        local root="\$1"
        if [ -d "\${root}/uniref" ]; then
            echo "\${root}/uniref"
            return
        fi
        local dmnd
        dmnd=\$(find -L "\${root}" -name "*.dmnd" -print -quit || true)
        if [ -n "\$dmnd" ]; then
            dirname "\$dmnd"
            return
        fi
        echo "\${root}"
    }

    NUCS_DB=\$(resolve_nuc_db "${nucleotide_db}")
    PROTS_DB=\$(resolve_prot_db "${protein_db}")
    export HOME="\${HOME:-/tmp}"

    humann \\
        ${args} \\
        --threads ${task.cpus} \\
        --input ${input} \\
        --taxonomic-profile ${profile} \\
        --nucleotide-database \${NUCS_DB} \\
        --protein-database \${PROTS_DB} \\
        --output-basename ${prefix} \\
        --remove-temp-output \\
        --o-log ${prefix}.log \\
        --output .

    gzip -n --force *_genefamilies.tsv *_pathabundance.tsv *_pathcoverage.tsv 2>/dev/null || true
    if [ ! -f ${prefix}_genefamilies.tsv.gz ] && [ -f ${prefix}_genefamilies.tsv ]; then
        gzip -n ${prefix}_genefamilies.tsv
    fi
    if [ ! -f ${prefix}_pathabundance.tsv.gz ] && [ -f ${prefix}_pathabundance.tsv ]; then
        gzip -n ${prefix}_pathabundance.tsv
    fi
    if [ ! -f ${prefix}_pathcoverage.tsv.gz ] && [ -f ${prefix}_pathcoverage.tsv ]; then
        gzip -n ${prefix}_pathcoverage.tsv
    fi

    rm -rf ${prefix}_humann_temp || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e "# Gene Family\\t${prefix}_Abundance-RPKs\\nUNMAPPED\\t1.0" | gzip > ${prefix}_genefamilies.tsv.gz
    echo -e "# Pathway\\t${prefix}_Abundance\\nUNMAPPED\\t1.0" | gzip > ${prefix}_pathabundance.tsv.gz
    echo -e "# Pathway\\t${prefix}_Coverage\\nUNMAPPED\\t1.0" | gzip > ${prefix}_pathcoverage.tsv.gz
    touch ${prefix}.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        humann: \$(humann --version 2>&1 | sed 's/humann v//')
    END_VERSIONS
    """
}
