# ttf-humann usage

Shotgun functional profiling (HUMAnN 3.9) for TreeTopFlow. **Research use only. Not for clinical or diagnostic use.**

The only required CLI parameters are `--input` (samplesheet CSV) and `--outdir`.

## Host-read removal

Bowtie2 host filtering is on by default (`save_unaligned=true`). Host-aligned BAMs and host reads are never published; only the Bowtie2 log is.

### Precedence

1. `--skip_host_removal` — skip Bowtie2 entirely and send trimmed reads to MetaPhlAn/HUMAnN.
2. An explicit `--host_bowtie2_index` (any path other than the default GRCh38_noalt_as prefix, and not `none` / empty) — use that directory or archive.
3. `--genome <iGenomes key>` — use the Illumina iGenomes Bowtie2 index under `--igenomes_base` (a locally pre-staged copy; required when `--genome` is set).
4. Otherwise the default unpacked prefix `s3://codonyat/refdb/public/host/GRCh38_noalt_as`.

Unknown `--genome` keys fail in Groovy with the list of keys that have a Bowtie2 index. `GRCm39` is **not** in Illumina iGenomes; pass `--host_bowtie2_index` for a custom mouse GRCm39 index.

`--igenomes_ignore` skips the iGenomes lookup even if `--genome` is set (a warning is logged) and falls through to `--host_bowtie2_index` / the default prefix.

### iGenomes keys

`--genome` follows nf-core conventions. Common keys:

| Key | Species | Bowtie2 directory under `--igenomes_base` |
|---|---|---|
| `GRCh38` | Human | `Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/` |
| `GRCh37` | Human | `Homo_sapiens/Ensembl/GRCh37/Sequence/Bowtie2Index/` |
| `hg38` / `hg19` | Human (UCSC) | `Homo_sapiens/UCSC/.../Sequence/Bowtie2Index/` |
| `GRCm38` | Mouse | `Mus_musculus/Ensembl/GRCm38/Sequence/Bowtie2Index/` |
| `mm10` | Mouse (UCSC) | `Mus_musculus/UCSC/mm10/Sequence/Bowtie2Index/` |
| `CanFam3.1` | Dog | `Canis_familiaris/Ensembl/CanFam3.1/Sequence/Bowtie2Index/` |
| `canFam3` | Dog (UCSC) | `Canis_familiaris/UCSC/canFam3/Sequence/Bowtie2Index/` |

`--igenomes_base` is unset by default. Pass a locally pre-staged Illumina iGenomes tree (the platform config supplies this at runtime). Do not point it at an external iGenomes S3 bucket. `--genome` without `--igenomes_base` fails fast. iGenomes Bowtie2 files use basename `genome` (`genome.1.bt2`, `genome.rev.1.bt2`, …). The pipeline stages `*.bt2` / `*.bt2l` (or the directory) and the nf-core Bowtie2 module auto-detects the basename. Tarball indexes still go through `UNTAR_HOST_INDEX`. `--host_bowtie2_index` still works when `--igenomes_base` is unset.

## Examples

Human default (no extra flags):

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  -profile docker
```

Dog host via iGenomes (`--igenomes_base` is required with `--genome`):

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --genome CanFam3.1 \
  --igenomes_base /data/igenomes \
  -profile docker
```

Human GRCh38 iGenomes (NCBI, basename `genome`) instead of the default `GRCh38_noalt_as` prefix:

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --genome GRCh38 \
  --igenomes_base /data/igenomes \
  -profile docker
```

Custom local Bowtie2 index (wins over `--genome`):

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --host_bowtie2_index /data/host/CanFam3.1_bowtie2 \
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

Locally pre-staged iGenomes copy (required for `--genome`; CI / air-gapped):

```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results \
  --genome CanFam3.1 \
  --igenomes_base /data/igenomes \
  --host_bowtie2_index none \
  -profile docker
```

`--host_bowtie2_index none` is needed only when a config profile already sets a custom index (for example `-profile test`). A default-prefix `--host_bowtie2_index` plus `--genome` uses iGenomes.

## Samplesheet

```csv
sample,fastq_1,fastq_2
SAMPLE_PE,/path/to/SAMPLE_PE_R1.fastq.gz,/path/to/SAMPLE_PE_R2.fastq.gz
SAMPLE_SE,/path/to/SAMPLE_SE.fastq.gz,
```
