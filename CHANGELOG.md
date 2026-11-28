# Changelog

All notable changes to this project are documented in this file.

## 0.1.1 - 2026-11-28

Optional iGenomes-based host filtering (nf-core convention).

- `--genome` selects a host Bowtie2 index by Illumina iGenomes key (`CanFam3.1`, `GRCh38`, `GRCh37`, `GRCm38`, `hg38`, `mm10`, and the other standard nf-core keys in `conf/igenomes.config`). `--igenomes_base` defaults to `s3://ngi-igenomes/igenomes`. `--igenomes_ignore` skips the iGenomes lookup.
- Precedence: explicit `--host_bowtie2_index` (non-default path) wins; else `--genome` iGenomes `Bowtie2Index`; else `s3://codonyat/refdb/public/host/GRCh38_noalt_as`. `--skip_host_removal` still skips Bowtie2 entirely.
- Host indexes may be a directory of `*.bt2` / `*.bt2l` files (iGenomes basename `genome`) or a tarball (`UNTAR_HOST_INDEX`). Unknown `--genome` keys fail in Groovy with the available key list. `GRCm39` is not in Illumina iGenomes.
- CI stub-run covers `--genome CanFam3.1` against a tiny local `igenomes_base` (no S3 download) and `--skip_host_removal`.
- No `nf-schema` plugin and no `validation { }` block.

## 0.1.0 - 2026-11-28

Initial TreeTopFlow HUMAnN 3.9 functional-profiling pipeline. Research use only. Not for clinical or diagnostic use.

- Samplesheet contract: CSV header `sample,fastq_1,fastq_2` (`fastq_2` blank for single-end). Required CLI params are `--input` and `--outdir` only.
- fastp QC/trimming with `--length_required 70`.
- Optional Bowtie2 host removal (`save_unaligned=true`) against `--host_bowtie2_index` (default `s3://codonyat/refdb/public/host/GRCh38_noalt_as`). `--skip_host_removal` supported. Host BAMs are never published; logs only.
- MetaPhlAn 4.1.1 (`biocontainers/metaphlan:4.1.1--pyhdfd78af_0`) with `-t rel_ab_w_read_stats`; profiles are passed to HUMAnN as `--taxonomic-profile` and published.
- HUMAnN 3.9 (`quay.io/biocontainers/humann:3.9--py312hdfd78af_0`) nucleotide/protein/utility databases default to ChocoPhlAn v201901_v31, UniRef90 v201901b, utility mapping v201901b. Temp directories are not published (`--remove-temp-output`).
- `humann_renorm_table` (default `cpm`) and `humann_regroup_table` (default `uniref90_rxn`, comma-separated list allowed).
- Local `HUMANN_JOIN_TABLES` joins per-sample genefamilies, pathabundance and pathcoverage (raw, renormed, regrouped) into cohort tables.
- MultiQC (fastp, bowtie2) and `pipeline_info/software_versions.yml`.
- HUMAnN process: 16 cpus / 64.GB / 24.h, capped by `max_cpus` / `max_memory` / `max_time`. Test profile caps at 2 cpus / 4.GB / 1.h.
- Hidden `--taxonomic_profiles` (directory of `{sample}_profile.txt` or a single file) skips MetaPhlAn for CI. Docker CI uses HUMAnN demo ChocoPhlAn / UniRef Diamond databases, not the full indexes.
- No `nf-schema` / `nf-validation` plugin and no `validation { }` block (samplesheet parsed in Groovy). `nextflow_schema.json` is kept for the platform UI.
