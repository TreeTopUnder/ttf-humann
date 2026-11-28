include { FASTP } from '../modules/nf-core/fastp/main'
include { BOWTIE2_ALIGN } from '../modules/nf-core/bowtie2/align/main'
include { UNTAR as UNTAR_HOST_INDEX } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_METAPHLAN_DB } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_HUMANN_NUCLEOTIDE } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_HUMANN_PROTEIN } from '../modules/nf-core/untar/main'
include { UNTAR as UNTAR_HUMANN_UTILITY } from '../modules/nf-core/untar/main'
include { METAPHLAN_METAPHLAN } from '../modules/nf-core/metaphlan/metaphlan/main'
include { MULTIQC } from '../modules/nf-core/multiqc/main'
include { CAT_FASTQ } from '../modules/local/cat_fastq/main'
include { HUMANN3_HUMANN } from '../modules/local/humann3_humann/main'
include { HUMANN3_RENORM as HUMANN3_RENORM_GF } from '../modules/local/humann3_renorm/main'
include { HUMANN3_RENORM as HUMANN3_RENORM_PA } from '../modules/local/humann3_renorm/main'
include { HUMANN3_RENORM as HUMANN3_RENORM_REGROUP } from '../modules/local/humann3_renorm/main'
include { HUMANN3_REGROUP } from '../modules/local/humann3_regroup/main'
include { HUMANN_JOIN_TABLES } from '../modules/local/humann_join_tables/main'

def isArchivePath(path) {
    if (path == null) {
        return false
    }
    def value = path.toString().trim()
    def idx = Math.max(value.lastIndexOf('/'), value.lastIndexOf('\\'))
    def base = (idx >= 0 ? value.substring(idx + 1) : value).toLowerCase()
    return base.endsWith('.tar.gz') || base.endsWith('.tgz') || base.endsWith('.tar')
}

def resolveTaxonomicProfile(id, raw) {
    def value = raw.toString().trim()
    def candidate = file(value)
    if (!candidate.exists()) {
        candidate = file("${workflow.projectDir}/${value}")
    }
    if (candidate.isFile()) {
        return candidate
    }
    if (!candidate.isDirectory()) {
        error "Parameter --taxonomic_profiles must be an existing file or directory: ${raw}"
    }
    def names = [
        "${id}_profile.txt",
        "${id}.txt",
        "${id}_profile.tsv",
        "${id}.tsv"
    ]
    def found = names.collect { name -> file("${candidate}/${name}") }.find { it.exists() }
    if (!found) {
        error "No precomputed MetaPhlAn profile for sample '${id}' in ${candidate} (expected ${id}_profile.txt)"
    }
    return found
}

workflow TTF_HUMANN {
    take:
    ch_input
    ch_host_index_archive
    ch_host_index_dir
    ch_metaphlan_db_archive
    ch_metaphlan_db_dir
    ch_humann_nuc_archive
    ch_humann_nuc_dir
    ch_humann_prot_archive
    ch_humann_prot_dir
    ch_humann_util_archive
    ch_humann_util_dir
    regroup_list
    host_index_path

    main:
    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    FASTP(
        ch_input,
        [],
        false,
        false,
        false
    )
    ch_versions      = ch_versions.mix(FASTP.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(FASTP.out.json.collect { it[1] })
    ch_reads         = FASTP.out.reads

    if (!params.skip_host_removal) {
        if (isArchivePath(host_index_path)) {
            UNTAR_HOST_INDEX(ch_host_index_archive)
            ch_host_index = UNTAR_HOST_INDEX.out.untar
            ch_versions   = ch_versions.mix(UNTAR_HOST_INDEX.out.versions)
        } else {
            ch_host_index = ch_host_index_dir
        }

        BOWTIE2_ALIGN(
            ch_reads,
            ch_host_index,
            [[:], []],
            true,
            false
        )
        ch_versions      = ch_versions.mix(BOWTIE2_ALIGN.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(BOWTIE2_ALIGN.out.log.collect { it[1] })
        ch_reads         = BOWTIE2_ALIGN.out.fastq
    }

    if (params.taxonomic_profiles) {
        ch_profiles = ch_input.map { meta, _reads -> [meta, resolveTaxonomicProfile(meta.id, params.taxonomic_profiles)] }
    } else {
        if (isArchivePath(params.metaphlan_db)) {
            UNTAR_METAPHLAN_DB(ch_metaphlan_db_archive)
            ch_metaphlan_db = UNTAR_METAPHLAN_DB.out.untar.map { _meta, dir -> dir }
            ch_versions     = ch_versions.mix(UNTAR_METAPHLAN_DB.out.versions)
        } else {
            ch_metaphlan_db = ch_metaphlan_db_dir
        }
        ch_metaphlan_db_value = ch_metaphlan_db.collect().map { dirs -> dirs[0] }

        METAPHLAN_METAPHLAN(
            ch_reads,
            ch_metaphlan_db_value,
            false
        )
        ch_versions = ch_versions.mix(METAPHLAN_METAPHLAN.out.versions)
        ch_profiles = METAPHLAN_METAPHLAN.out.profile
    }

    if (isArchivePath(params.humann_nucleotide_db)) {
        UNTAR_HUMANN_NUCLEOTIDE(ch_humann_nuc_archive)
        ch_nuc      = UNTAR_HUMANN_NUCLEOTIDE.out.untar.map { _meta, dir -> dir }
        ch_versions = ch_versions.mix(UNTAR_HUMANN_NUCLEOTIDE.out.versions)
    } else {
        ch_nuc = ch_humann_nuc_dir
    }

    if (isArchivePath(params.humann_protein_db)) {
        UNTAR_HUMANN_PROTEIN(ch_humann_prot_archive)
        ch_prot     = UNTAR_HUMANN_PROTEIN.out.untar.map { _meta, dir -> dir }
        ch_versions = ch_versions.mix(UNTAR_HUMANN_PROTEIN.out.versions)
    } else {
        ch_prot = ch_humann_prot_dir
    }

    def has_utility = params.humann_utility_mapping ? true : false
    if (has_utility && isArchivePath(params.humann_utility_mapping)) {
        UNTAR_HUMANN_UTILITY(ch_humann_util_archive)
        ch_util     = UNTAR_HUMANN_UTILITY.out.untar.map { _meta, dir -> dir }
        ch_versions = ch_versions.mix(UNTAR_HUMANN_UTILITY.out.versions)
    } else if (has_utility) {
        ch_util = ch_humann_util_dir
    } else {
        ch_util = Channel.value([])
    }

    ch_nuc_value  = ch_nuc.collect().map { dirs -> dirs[0] }
    ch_prot_value = ch_prot.collect().map { dirs -> dirs[0] }
    ch_util_value = ch_util.collect().map { dirs -> dirs[0] }

    CAT_FASTQ(ch_reads)
    ch_versions = ch_versions.mix(CAT_FASTQ.out.versions)

    ch_humann_in = CAT_FASTQ.out.reads
        .map { meta, reads -> [meta.id, meta, reads] }
        .join(ch_profiles.map { meta, profile -> [meta.id, profile] })
        .map { _id, meta, reads, profile -> [meta, reads, profile] }

    HUMANN3_HUMANN(
        ch_humann_in,
        ch_nuc_value,
        ch_prot_value
    )
    ch_versions = ch_versions.mix(HUMANN3_HUMANN.out.versions)

    HUMANN3_RENORM_GF(HUMANN3_HUMANN.out.genefamilies)
    ch_versions = ch_versions.mix(HUMANN3_RENORM_GF.out.versions)

    HUMANN3_RENORM_PA(HUMANN3_HUMANN.out.pathabundance)
    ch_versions = ch_versions.mix(HUMANN3_RENORM_PA.out.versions)

    ch_regrouped        = Channel.empty()
    ch_regrouped_renorm = Channel.empty()
    if (regroup_list) {
        ch_groups = Channel.fromList(regroup_list)
        ch_regroup_in = HUMANN3_HUMANN.out.genefamilies
            .combine(ch_groups)
            .map { meta, tsv, group -> [meta + [group: group], tsv, group] }

        HUMANN3_REGROUP(
            ch_regroup_in,
            ch_util_value
        )
        ch_versions  = ch_versions.mix(HUMANN3_REGROUP.out.versions)
        ch_regrouped = HUMANN3_REGROUP.out.regroup

        HUMANN3_RENORM_REGROUP(HUMANN3_REGROUP.out.regroup)
        ch_versions         = ch_versions.mix(HUMANN3_RENORM_REGROUP.out.versions)
        ch_regrouped_renorm = HUMANN3_RENORM_REGROUP.out.renorm
    }

    ch_no_table = file("${projectDir}/assets/NO_TABLE")

    HUMANN_JOIN_TABLES(
        HUMANN3_HUMANN.out.genefamilies.map { _meta, tsv -> tsv }.toList(),
        HUMANN3_HUMANN.out.pathabundance.map { _meta, tsv -> tsv }.toList(),
        HUMANN3_HUMANN.out.pathcoverage.map { _meta, tsv -> tsv }.toList(),
        HUMANN3_RENORM_GF.out.renorm.map { _meta, tsv -> tsv }.toList(),
        HUMANN3_RENORM_PA.out.renorm.map { _meta, tsv -> tsv }.toList(),
        ch_regrouped.map { _meta, tsv -> tsv }.ifEmpty { ch_no_table }.toList(),
        ch_regrouped_renorm.map { _meta, tsv -> tsv }.ifEmpty { ch_no_table }.toList(),
        params.humann_renorm_units
    )
    ch_versions = ch_versions.mix(HUMANN_JOIN_TABLES.out.versions)

    ch_collated_versions = ch_versions
        .map { path -> path.text }
        .unique()
        .mix(
            Channel.of(
                """
                Workflow:
                    ttf-humann: ${workflow.manifest.version}
                    nextflow: ${workflow.nextflow.version}
                """.stripIndent()
            )
        )
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.outdir}/pipeline_info",
            sort: true,
            newLine: true
        )
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)

    MULTIQC(
        ch_multiqc_files.collect(),
        file("${projectDir}/assets/multiqc_config.yml"),
        [],
        [],
        [],
        []
    )

    emit:
    versions = ch_versions
}
