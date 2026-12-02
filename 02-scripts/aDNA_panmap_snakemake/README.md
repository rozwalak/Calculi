# Ancient DNA Panmap workflow

This folder contains a Snakemake workflow for mapping ancient metagenomic reads to a PanMAN pangenome with Panmap. It produces alignments, consensus sequences, mapping and coverage statistics, pyDamage results, and project summaries.

## Requirements

- Linux
- Conda or Mamba
- Snakemake 7 or newer
- Panmap v0.2.1 installed locally ([release page](https://github.com/amkram/panmap/releases/tag/v0.2.1))
- FASTQ reads, a PanMAN pangenome, and the matching Panmap index
- Enough disk space for intermediate BAM files and results (BAM files can be large)

Install Panmap v0.2.1 locally before running the workflow. The default configuration expects the executable at `panmap/build/bin/panmap`; if you install it elsewhere, update `panmap.executable` in `config/config.yaml`. Snakemake creates Conda environments for the other workflow tools when run with `--use-conda`.

## 1. Install Snakemake

Create an environment with Snakemake and activate it:

```bash
conda create -n panmap-workflow -c conda-forge -c bioconda snakemake
conda activate panmap-workflow
```

Mamba can be used in place of Conda.

## 2. Add your data and configure the workflow

The folder includes a tiny paired-end test dataset and a matching example configuration. For your own analysis, place your PanMAN file, its compatible index, sample sheet, and FASTQ files in this folder (or use absolute paths). Edit `config/config.yaml` to set the pangenome, index, projects, and Panmap parameters. Paths in the configuration are relative to this folder when Snakemake is run from here.

Each project entry points to a CSV or TSV sample sheet. Start from `input/samplesheet_template.tsv`. It must have these four columns:

| Column | Meaning |
| --- | --- |
| `sample` | Unique sample ID within the project |
| `R0` | Single-end FASTQ path; leave blank for paired-end data |
| `R1` | First paired-end FASTQ path; leave blank for single-end data |
| `R2` | Second paired-end FASTQ path; leave blank for single-end data |

For single-end data, fill `R0`. For paired-end data, fill both `R1` and `R2`. Read paths are resolved relative to the directory from which you run Snakemake (normally this folder). The pangenome index must match the pangenome and the seeding parameters configured under `panmap`.

The checked-in configuration uses the small test sample. Replace its paths and sample sheet for your own data. Do not commit human sequencing reads or other restricted data to a public repository.

## 3. Run

Run all configured projects from this folder:

```bash
snakemake --cores 16 --use-conda
```

To check that configuration and input paths resolve before starting the analysis:

```bash
snakemake --cores 16 --use-conda --dry-run
```

Results are written under `results/`. Use `--rerun-incomplete` to retry jobs that were interrupted:

```bash
snakemake --cores 16 --use-conda --rerun-incomplete
```

The main combined summary is `results/all_summary.tsv`; per-project and per-sample outputs are under `results/projects/`.

## Folder contents

- `Snakefile`: workflow entry point
- `config/config.yaml`: project paths and analysis parameters
- `input/samplesheet_template.tsv`: sample sheet example
- `workflow/rules/`: Snakemake rules
- `workflow/scripts/`: helper scripts used by the rules
- `workflow/envs/`: Conda environments for rule tools
- Supporting command-line tools are installed into rule-specific Conda environments from `workflow/envs/`
