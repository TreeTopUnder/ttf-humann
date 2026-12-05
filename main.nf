#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { TTF_HUMANN } from './workflows/humann'

def helpMessage() {
    log.info(
        """
        ttf-humann ${workflow.manifest.version}
        Shotgun functional profiling (HUMAnN 3.9) for TreeTopFlow

        Research use only. Not for clinical or diagnostic use.

        Required:
          --input             Samplesheet CSV with columns sample,fastq_1,fastq_2
          --outdir            Output directory

        Optional:
          --genome            iGenomes key for host removal (e.g. CanFam3.1, GRCh38, GRCm38)
          --igenomes_base     Locally pre-staged iGenomes tree (required with --genome; unset by default)
          --skip_host_removal Skip Bowtie2 host read removal (default: false)
          --humann_renorm_units  cpm | relab (default: cpm)
          --humann_regroup       Comma-separated regroup mappings (default: uniref90_rxn)

        Host index precedence: explicit --host_bowtie2_index, else --genome iGenomes
        Bowtie2 dir, else the default GRCh38_noalt_as prefix.

        Databases are hidden defaults (override only if you host local copies):
          --host_bowtie2_index      s3://codonyat/refdb/public/host/GRCh38_noalt_as
          --metaphlan_db            s3://codonyat/refdb/public/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403
          --humann_nucleotide_db    s3://codonyat/refdb/public/humann/v201901_v31/chocophlan/
          --humann_protein_db       s3://codonyat/refdb/public/humann/v201901b/uniref90_diamond/
          --humann_utility_mapping  s3://codonyat/refdb/public/humann/v201901b/utility_mapping/
        """.stripIndent()
    )
}

def normalizeRefPath(path) {
    if (path == null) {
        return null
    }
    def raw = path.toString().trim()
    if (!raw) {
        return null
    }
    def value = raw.replaceAll(/\/+$/, '')
    if (raw.contains('://') && value.endsWith(':')) {
        return value + '//'
    }
    return value
}

def isArchive(path) {
    def value = normalizeRefPath(path)
    if (!value) {
        return false
    }
    def idx = Math.max(value.lastIndexOf('/'), value.lastIndexOf('\\'))
    def base = (idx >= 0 ? value.substring(idx + 1) : value).toLowerCase()
    return base.endsWith('.tar.gz') || base.endsWith('.tgz') || base.endsWith('.tar')
}

def asRefFile(path) {
    def value = normalizeRefPath(path)
    if (!value) {
        return null
    }
    return isArchive(value) ? file(value) : file(value, type: 'dir')
}

def resolveInputPath(raw) {
    if (raw == null) {
        return null
    }
    def value = raw.toString().trim()
    if (!value) {
        return null
    }
    def candidate = file(value)
    if (candidate.exists()) {
        return candidate
    }
    def fromProject = file("${workflow.projectDir}/${value}")
    if (fromProject.exists()) {
        return fromProject
    }
    return candidate
}

def createFastqChannel(LinkedHashMap row) {
    def meta = [:]
    meta.id = row.sample?.toString()?.trim()
    if (!meta.id) {
        error "Samplesheet rows must include a non-empty 'sample' value"
    }
    if (!(meta.id ==~ /^[A-Za-z0-9._-]{1,100}$/)) {
        error "Sample name '${meta.id}' must match ^[A-Za-z0-9._-]{1,100}\$"
    }

    def fastq_1 = resolveInputPath(row.fastq_1)
    if (!fastq_1) {
        error "Sample ${meta.id} is missing fastq_1"
    }

    def fastq_2 = resolveInputPath(row.containsKey('fastq_2') ? row.fastq_2 : null)
    meta.single_end = fastq_2 == null
    if (meta.single_end) {
        return [meta, [fastq_1]]
    }
    return [meta, [fastq_1, fastq_2]]
}

def parseRegroupList(raw) {
    if (raw == null || raw instanceof Boolean) {
        return []
    }
    return raw.toString().split(',').collect { it.trim() }.findAll { token ->
        token && !['none', 'skip', 'false', 'true', 'null'].contains(token.toLowerCase())
    }
}

def isUnsetParam(raw) {
    if (raw == null || raw instanceof Boolean) {
        return true
    }
    def value = raw.toString().trim()
    return !value || ['none', 'null', 'false', 'true', 'skip'].contains(value.toLowerCase())
}

def availableIgenomesBowtie2Keys() {
    def genomes = params.genomes ?: [:]
    return genomes.findAll { _key, spec -> spec instanceof Map && spec.bowtie2 }.keySet().sort()
}

def isForbiddenNgiIgenomesBase(raw) {
    if (isUnsetParam(raw)) {
        return false
    }
    return raw.toString().trim().startsWith('s3://ngi-igenomes')
}

def requireIgenomesBaseForGenome(genomeKey) {
    if (isForbiddenNgiIgenomesBase(params.igenomes_base)) {
        error "Parameter --igenomes_base must not start with s3://ngi-igenomes. That bucket is not allowed (AWS Batch returns 403). Pass --igenomes_base pointing at a locally pre-staged iGenomes copy, or use --host_bowtie2_index instead of --genome."
    }
    if (isUnsetParam(params.igenomes_base)) {
        error "Parameter --igenomes_base is required when --genome is set (got --genome ${genomeKey}). This pipeline does not ship a default iGenomes bucket. Pass --igenomes_base pointing at a locally pre-staged iGenomes copy so --genome ${genomeKey} resolves to <base>/<Species>/<Source>/<Build>/Sequence/Bowtie2Index/, or use --host_bowtie2_index for a custom Bowtie2 index."
    }
}

def igenomesBowtie2Dir(genomeKey) {
    requireIgenomesBaseForGenome(genomeKey)
    def genomes = params.genomes ?: [:]
    if (!genomes.containsKey(genomeKey)) {
        def keys = availableIgenomesBowtie2Keys().join(', ')
        error "Unknown genome key '${genomeKey}'. Available iGenomes keys with a Bowtie2 index: ${keys}. Pass --host_bowtie2_index for a custom index, or --skip_host_removal to skip host filtering. GRCm39 is not in Illumina iGenomes."
    }
    def spec = genomes[genomeKey]
    def bowtie2 = spec instanceof Map ? spec.bowtie2 : null
    if (!bowtie2) {
        error "Genome '${genomeKey}' is defined in conf/igenomes.config but has no bowtie2 index. Pass --host_bowtie2_index for a custom index."
    }
    return bowtie2.toString()
}

def resolveHostBowtie2Index() {
    def defaultHost = 's3://codonyat/refdb/public/host/GRCh38_noalt_as'
    if (params.skip_host_removal) {
        return null
    }

    def explicit = isUnsetParam(params.host_bowtie2_index) ? null : normalizeRefPath(params.host_bowtie2_index)
    def usingDefaultHost = !explicit || explicit == defaultHost
    def genomeKey = isUnsetParam(params.genome) ? null : params.genome.toString().trim()

    if (explicit && !usingDefaultHost) {
        return explicit
    }

    if (genomeKey) {
        if (params.igenomes_ignore) {
            log.warn "Ignoring --genome ${genomeKey} because --igenomes_ignore is set; using ${explicit ?: defaultHost}"
        } else {
            return normalizeRefPath(igenomesBowtie2Dir(genomeKey))
        }
    }

    return explicit ?: defaultHost
}

def stageBowtie2Index(path) {
    def dir = normalizeRefPath(path)
    if (!dir) {
        return null
    }
    if (isArchive(dir)) {
        return file(dir)
    }

    def collected = []
    ['bt2', 'bt2l'].each { ext ->
        def matches = file("${dir}/*.${ext}")
        if (matches instanceof Collection) {
            collected.addAll(matches)
        } else if (matches) {
            collected.add(matches)
        }
    }
    def existing = collected.findAll { f ->
        def value = f.toString()
        value.contains('://') || f.exists()
    }
    if (existing) {
        return existing
    }
    return file(dir, type: 'dir')
}

workflow {
    workflow.onComplete = {
        log.info(workflow.success ? "ttf-humann completed successfully (research use only)" : "ttf-humann failed")
    }

    if (params.help) {
        helpMessage()
        exit 0
    }

    if (!params.input) {
        error "Missing required parameter --input (samplesheet CSV)"
    }
    if (!params.outdir) {
        error "Missing required parameter --outdir"
    }
    if (isForbiddenNgiIgenomesBase(params.igenomes_base)) {
        error "Parameter --igenomes_base must not start with s3://ngi-igenomes. That bucket is not allowed (AWS Batch returns 403). Pass --igenomes_base pointing at a locally pre-staged iGenomes copy, or use --host_bowtie2_index instead of --genome."
    }
    def host_bowtie2_index = resolveHostBowtie2Index()
    if (!params.skip_host_removal && !host_bowtie2_index) {
        error "Missing --host_bowtie2_index (required unless --skip_host_removal or --genome)"
    }
    if (!params.skip_host_removal) {
        log.info "Host Bowtie2 index: ${host_bowtie2_index}"
    }
    if (!params.taxonomic_profiles && !params.metaphlan_db) {
        error "Missing --metaphlan_db (required unless --taxonomic_profiles is set)"
    }
    if (!params.humann_nucleotide_db) {
        error "Missing --humann_nucleotide_db"
    }
    if (!params.humann_protein_db) {
        error "Missing --humann_protein_db"
    }
    if (!(params.humann_renorm_units in ['cpm', 'relab'])) {
        error "Parameter --humann_renorm_units must be one of: cpm, relab"
    }
    if (!(params.analysis_type in ['rel_ab_w_read_stats', 'rel_ab'])) {
        error "Parameter --analysis_type must be one of: rel_ab_w_read_stats, rel_ab"
    }

    ch_input = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> createFastqChannel(row) }

    def host_index_staged = host_bowtie2_index ? stageBowtie2Index(host_bowtie2_index) : null
    ch_host_index_archive = (!params.skip_host_removal && host_index_staged && isArchive(host_bowtie2_index)) ? Channel.of([[id: 'host_index'], host_index_staged]) : Channel.empty()
    ch_host_index_dir     = (!params.skip_host_removal && host_index_staged && !isArchive(host_bowtie2_index)) ? Channel.value([[id: 'host_index'], host_index_staged]) : Channel.empty()

    def metaphlan_db_file = params.metaphlan_db ? asRefFile(params.metaphlan_db) : null
    ch_metaphlan_db_archive = (!params.taxonomic_profiles && metaphlan_db_file && isArchive(params.metaphlan_db)) ? Channel.of([[id: 'metaphlan_db'], metaphlan_db_file]) : Channel.empty()
    ch_metaphlan_db_dir     = (!params.taxonomic_profiles && metaphlan_db_file && !isArchive(params.metaphlan_db)) ? Channel.value(metaphlan_db_file) : Channel.empty()

    def nuc_file = asRefFile(params.humann_nucleotide_db)
    ch_humann_nuc_archive = isArchive(params.humann_nucleotide_db) ? Channel.of([[id: 'humann_nucleotide'], nuc_file]) : Channel.empty()
    ch_humann_nuc_dir     = isArchive(params.humann_nucleotide_db) ? Channel.empty() : Channel.value(nuc_file)

    def prot_file = asRefFile(params.humann_protein_db)
    ch_humann_prot_archive = isArchive(params.humann_protein_db) ? Channel.of([[id: 'humann_protein'], prot_file]) : Channel.empty()
    ch_humann_prot_dir     = isArchive(params.humann_protein_db) ? Channel.empty() : Channel.value(prot_file)

    def util_file = params.humann_utility_mapping ? asRefFile(params.humann_utility_mapping) : null
    ch_humann_util_archive = (util_file && isArchive(params.humann_utility_mapping)) ? Channel.of([[id: 'humann_utility'], util_file]) : Channel.empty()
    ch_humann_util_dir     = (util_file && !isArchive(params.humann_utility_mapping)) ? Channel.value(util_file) : Channel.empty()

    TTF_HUMANN(
        ch_input,
        ch_host_index_archive,
        ch_host_index_dir,
        ch_metaphlan_db_archive,
        ch_metaphlan_db_dir,
        ch_humann_nuc_archive,
        ch_humann_nuc_dir,
        ch_humann_prot_archive,
        ch_humann_prot_dir,
        ch_humann_util_archive,
        ch_humann_util_dir,
        parseRegroupList(params.humann_regroup),
        host_bowtie2_index ?: ''
    )
}
