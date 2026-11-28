# Local modules

`humann3_humann`, `humann3_renorm`, and `humann3_regroup` started from
`nf-core/humann3/{humann,renorm,regroup}`. They were moved here rather than
patched in `modules/nf-core` because:

1. The nf-core modules pin HUMAnN 3.6.1; this pipeline needs 3.9
   (`quay.io/biocontainers/humann:3.9--py312hdfd78af_0`,
   `https://depot.galaxyproject.org/singularity/humann:3.9--py312hdfd78af_0`,
   conda `bioconda::humann=3.9`).
2. Current nf-core copies emit Nextflow topic versions, which this pipeline
   does not use (it collates `versions.yml` like ttf-metaphlan).
3. HUMAnN is given a concatenated FASTQ plus `--taxonomic-profile`, and
   temp dirs are deleted (`--remove-temp-output`). Utility mapping for
   regroup is pointed at `--humann_utility_mapping` in-memory (the HUMAnN
   config file is not writable in non-root containers).

`cat_fastq` concatenates paired FASTQs (gzip-concat) for HUMAnN.
`humann_join_tables` builds cohort tables from per-sample outputs.
