# ttf-humann

Shotgun functional profiling (HUMAnN 3.9) — a Nextflow DSL2 pipeline for TreeTopFlow.

**Research use only. Not for clinical or diagnostic use.**

Version `0.1.2` profiles Illumina shotgun metagenomes: fastp QC/trimming, optional Bowtie2 host removal (explicit index, `--genome` iGenomes key with a local `--igenomes_base`, or the default GRCh38_noalt_as prefix), MetaPhlAn 4.1.1 taxonomic profiling, HUMAnN 3.9 gene-family and pathway tables, regroup/renorm, cohort join, MultiQC, and a pipeline versions file.

## Inputs

`--input` samplesheet CSV (required):

```csv
sample,fastq_1,fastq_2
SAMPLE_PE,/path/to/SAMPLE_PE_R1.fastq.gz,/path/to/SAMPLE_PE_R2.fastq.gz
SAMPLE_SE,/path/to/SAMPLE_SE.fastq.gz,
```

- Paired-end: set `fastq_1` and `fastq_2`
- Single-end: leave `fastq_2` blank
- Paths may be local, `s3://`, or `https://`

The only required CLI parameters are `--input` and `--outdir`. Database locations are hidden defaults.

## Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV |
| `--outdir` | required | Output directory (local or `s3://`) |
| `--genome` | unset | iGenomes key for host removal (e.g. `CanFam3.1`, `GRCh38`, `GRCm38`). See [docs/usage.md](docs/usage.md) |
| `--skip_host_removal` | `false` | Skip Bowtie2 host removal |
| `--humann_renorm_units` | `cpm` | `humann_renorm_table --units` (`cpm` or `relab`) |
| `--humann_regroup` | `uniref90_rxn` | Comma-separated `humann_regroup_table --groups` (e.g. `uniref90_ko,uniref90_level4ec`). `--humann_regroup none` skips regrouping |

Host Bowtie2 index precedence: an explicit `--host_bowtie2_index` wins; otherwise `--genome` selects the iGenomes `Bowtie2Index` under `--igenomes_base` (a locally pre-staged iGenomes copy; unset by default); otherwise the default GRCh38_noalt_as prefix is used. `--genome` fails if `--igenomes_base` is unset. `--host_bowtie2_index` does not need `--igenomes_base`. The index may be a directory of `*.bt2` / `*.bt2l` files (iGenomes basename is `genome`) or a `.tar` / `.tar.gz` archive.

Hidden database defaults (override only for local copies or tests):

| Parameter | Default |
|---|---|
| `--host_bowtie2_index` | `s3://codonyat/refdb/public/host/GRCh38_noalt_as` |
| `--igenomes_base` | unset (required with `--genome`; pass a local pre-staged iGenomes copy) |
| `--igenomes_ignore` | `false` |
| `--metaphlan_db` | `s3://codonyat/refdb/public/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403` |
| `--metaphlan_index` | `mpa_vJun23_CHOCOPhlAnSGB_202403` |
| `--humann_nucleotide_db` | `s3://codonyat/refdb/public/humann/v201901_v31/chocophlan/` |
| `--humann_protein_db` | `s3://codonyat/refdb/public/humann/v201901b/uniref90_diamond/` |
| `--humann_utility_mapping` | `s3://codonyat/refdb/public/humann/v201901b/utility_mapping/` |
| `--min_read_len` | `70` (`fastp --length_required`) |
| `--taxonomic_profiles` | unset (test-only; see CI) |

Host indexes and databases may be an unpacked directory (local or `s3://`, trailing slash optional) or a `.tar` / `.tar.gz` archive.

## Outputs

```
outdir/
  qc/fastp/*.fastp.json
  qc/fastp/*.fastp.html
  host_removal/*.bowtie2.log
  metaphlan/*_profile.txt
  metaphlan/*.biom
  humann/<sample>/*_genefamilies.tsv.gz
  humann/<sample>/*_pathabundance.tsv.gz
  humann/<sample>/*_pathcoverage.tsv.gz
  humann/<sample>/*_genefamilies_cpm.tsv.gz
  humann/<sample>/*_pathabundance_cpm.tsv.gz
  humann/<sample>/*_genefamilies_<group>.tsv.gz
  humann/<sample>/*.log
  humann/joined/genefamilies.tsv
  humann/joined/pathabundance.tsv
  humann/joined/pathcoverage.tsv
  humann/joined/genefamilies_cpm.tsv
  humann/joined/pathabundance_cpm.tsv
  humann/joined/genefamilies_<group>.tsv
  multiqc/multiqc_report.html
  pipeline_info/software_versions.yml
  pipeline_info/execution_trace.txt
  pipeline_info/execution_timeline.html
  pipeline_info/execution_report.html
```

Host-aligned BAMs and host reads are **never** published. HUMAnN temp directories (`*_humann_temp`) are removed (`--remove-temp-output`) and not published. Only unmapped reads continue to MetaPhlAn and HUMAnN.

Paired-end reads are concatenated (gzip-concat) into one FASTQ before HUMAnN, which is the HUMAnN-recommended layout.

## Reference databases

Defaults are unpacked prefixes on S3 (`s3://codonyat/refdb/public/...`), mirrored at `https://refdb.treetopunder.com`. `-profile test` points them at `tests/fixtures/` so stub-runs stay offline.

| Resource | Version | Default S3 prefix |
|---|---|---|
| Host genome | GRCh38_noalt_as (or `--genome` iGenomes Bowtie2) | `s3://codonyat/refdb/public/host/GRCh38_noalt_as` |
| MetaPhlAn 4 | `mpa_vJun23_CHOCOPhlAnSGB_202403` | `s3://codonyat/refdb/public/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403` |
| HUMAnN nucleotide | ChocoPhlAn **v201901_v31** | `s3://codonyat/refdb/public/humann/v201901_v31/chocophlan/` |
| HUMAnN protein | UniRef90 **v201901b** (Diamond) | `s3://codonyat/refdb/public/humann/v201901b/uniref90_diamond/` |
| HUMAnN utility mapping | **v201901b** | `s3://codonyat/refdb/public/humann/v201901b/utility_mapping/` |

## Resources

Labels match ttf-metaphlan (`process_single` / `_low` / `_medium` / `_high`). **HUMAnN** (`HUMANN3_HUMANN`, including fully-qualified `*:HUMANN3_HUMANN` names) requests **16 cpus / 64 GB / 24 h**. Requests are scaled by `process.resourceLimits` (`--max_cpus` / `--max_memory` / `--max_time`). The test profile caps everything at 2 cpus / 4 GB / 1 h.

## Run

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  -profile docker
```

Dog host (Illumina iGenomes CanFam3.1 Bowtie2 index). `--genome` needs `--igenomes_base` pointing at a locally pre-staged iGenomes copy so the index resolves as `<base>/Canis_familiaris/Ensembl/CanFam3.1/Sequence/Bowtie2Index/`:

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --genome CanFam3.1 \
  --igenomes_base /path/to/igenomes \
  -profile docker
```

Skip host removal:

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --skip_host_removal \
  -profile docker
```

AWS Batch (TreeTopFlow controllers pass the worker config with `-c`; do not require `--aws_queue`):

```bash
nextflow run . \
  -profile awsbatch \
  -c /path/to/worker/awsbatch.config \
  -work-dir s3://bucket/work \
  --input samplesheet.csv \
  --outdir s3://bucket/results
```

Stub-run (DAG compile, no containers required):

```bash
nextflow run . -profile test -stub-run --outdir results_host
nextflow run . -profile test -stub-run --skip_host_removal --outdir results_nohost
nextflow run . -profile test -stub-run --genome CanFam3.1 --host_bowtie2_index none --outdir results_genome
nextflow run . -profile test -stub-run --taxonomic_profiles tests/fixtures/profiles --outdir results_profiles
```

Helper-script tests:

```bash
python tests/test_scripts.py
```

### Test MetaPhlAn / CI databases

Full MetaPhlAn and HUMAnN indexes are **not** downloaded in CI.

- Hidden `--taxonomic_profiles` is a directory of precomputed MetaPhlAn profiles named `{sample}_profile.txt` (or a single profile file used for every sample). When set, MetaPhlAn is skipped and HUMAnN is run with `--taxonomic-profile`.
- The Docker CI job downloads HUMAnN **demo** databases only (`humann_databases --download chocophlan DEMO` and `uniref DEMO_diamond`) and runs with `--skip_host_removal --taxonomic_profiles tests/fixtures/profiles`.

## Modules

Standard `nf-core/modules` (see `modules.json`):

- `nf-core/fastp` (`--length_required 70`)
- `nf-core/bowtie2/align` (`save_unaligned = true`)
- `nf-core/untar`
- `nf-core/metaphlan/metaphlan` (container `biocontainers/metaphlan:4.1.1--pyhdfd78af_0`)
- `nf-core/multiqc`

HUMAnN processes started from `nf-core/humann3/{humann,renorm,regroup}` and were moved to `modules/local` with a note: nf-core's current modules emit Nextflow topic versions, which this pipeline does not use, and they pin HUMAnN 3.6.1. Local copies bump the container/conda pin to HUMAnN 3.9 (`quay.io/biocontainers/humann:3.9--py312hdfd78af_0`, depot singularity equivalent), write `versions.yml`, pass `--taxonomic-profile`, and drop temp dirs.

Local helper modules: `CAT_FASTQ`, `HUMANN_JOIN_TABLES`.

This pipeline does **not** use the `nf-schema` / `nf-validation` plugin and has no `validation { }` block. Samplesheets are parsed with Groovy/CSV in `main.nf`. `nextflow_schema.json` is still present so TreeTopFlow can render the parameter UI.

## License

MIT. nf-core modules retain their upstream MIT license. HUMAnN, MetaPhlAn, Bowtie2, fastp, and MultiQC retain their respective licenses.
