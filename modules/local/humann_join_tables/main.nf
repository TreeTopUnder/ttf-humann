process HUMANN_JOIN_TABLES {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.9--1'
        : 'biocontainers/python:3.9--1'}"

    input:
    path genefamilies, stageAs: "raw_gf/*"
    path pathabundance, stageAs: "raw_pa/*"
    path pathcoverage, stageAs: "raw_pc/*"
    path genefamilies_renorm, stageAs: "renorm_gf/*"
    path pathabundance_renorm, stageAs: "renorm_pa/*"
    path regroup, stageAs: "regroup/*"
    path regroup_renorm, stageAs: "regroup_renorm/*"
    val units

    output:
    path "*.tsv"       , emit: joined
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir -p raw_gf raw_pa raw_pc renorm_gf renorm_pa regroup regroup_renorm
    join_humann_tables.py \\
        --out-dir . \\
        --units ${units} \\
        --genefamilies raw_gf \\
        --pathabundance raw_pa \\
        --pathcoverage raw_pc \\
        --genefamilies-renorm renorm_gf \\
        --pathabundance-renorm renorm_pa \\
        --regroup regroup \\
        --regroup-renorm regroup_renorm

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p raw_gf raw_pa raw_pc renorm_gf renorm_pa regroup regroup_renorm
    join_humann_tables.py \\
        --out-dir . \\
        --units ${units} \\
        --genefamilies raw_gf \\
        --pathabundance raw_pa \\
        --pathcoverage raw_pc \\
        --genefamilies-renorm renorm_gf \\
        --pathabundance-renorm renorm_pa \\
        --regroup regroup \\
        --regroup-renorm regroup_renorm

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
