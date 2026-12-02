import csv
import os
from pathlib import Path

from snakemake.exceptions import WorkflowError


def _read_samplesheet(path, project):
    """Read and validate one tabular manifest at DAG construction time."""
    path = Path(path)
    if not path.is_file():
        raise WorkflowError(f"Sample sheet for {project} does not exist: {path}")

    with path.open(newline="") as handle:
        sample = handle.read(4096)
        delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
        try:
            delimiter = csv.Sniffer().sniff(sample, delimiters="\t,").delimiter
        except csv.Error:
            pass
        dialect = csv.excel_tab if delimiter == "\t" else csv.excel
        handle.seek(0)
        rows = list(csv.DictReader(handle, dialect=dialect))

    required_columns = {"sample", "R0", "R1", "R2"}
    if not rows:
        raise WorkflowError(f"Sample sheet for {project} contains no samples: {path}")
    missing = required_columns - set(rows[0])
    if missing:
        raise WorkflowError(f"Sample sheet {path} is missing required column(s): {', '.join(sorted(missing))}")

    samples = {}
    for row_number, row in enumerate(rows, start=2):
        sample = (row.get("sample") or "").strip()
        if not sample:
            raise WorkflowError(f"Sample sheet {path}, row {row_number}: empty sample ID")
        if sample in samples:
            raise WorkflowError(f"Sample sheet {path}: duplicate sample ID '{sample}'")
        r0 = (row.get("R0") or "").strip()
        r1 = (row.get("R1") or "").strip()
        r2 = (row.get("R2") or "").strip()
        if r1 and r2:
            reads, library_type = [r1, r2], "paired"
        elif r0:
            reads, library_type = [r0], "single"
        else:
            raise WorkflowError(
                f"Sample sheet {path}, sample '{sample}': provide R0 or both R1 and R2"
            )
        samples[sample] = {"reads": reads, "library_type": library_type}
    return samples


PROJECTS = config["projects"]
SAMPLES_BY_PROJECT = {
    project: _read_samplesheet(spec["samplesheet"], project)
    for project, spec in PROJECTS.items()
}
SAMPLE_PAIRS = [(project, sample) for project, samples in SAMPLES_BY_PROJECT.items() for sample in samples]


def reads_for_sample(wildcards):
    reads = SAMPLES_BY_PROJECT[wildcards.project][wildcards.sample]["reads"]
    missing = [read for read in reads if not Path(read).is_file()]
    if missing:
        raise WorkflowError(
            f"Required FASTQ file(s) for {wildcards.project}/{wildcards.sample} are absent: "
            + ", ".join(missing)
        )
    return reads


def samples_for_project(wildcards):
    return list(SAMPLES_BY_PROJECT[wildcards.project])


def fastq_for_project(wildcards):
    """Return every raw FASTQ used by a project's samples.

    Keeping these files in the summary rule's input makes the summary depend
    on the same files that were used for mapping and causes missing inputs to
    be reported while Snakemake builds the DAG.
    """
    return [
        read
        for sample in SAMPLES_BY_PROJECT[wildcards.project].values()
        for read in sample["reads"]
    ]


def library_type_for_sample(wildcards):
    return SAMPLES_BY_PROJECT[wildcards.project][wildcards.sample]["library_type"]


def panmap_path(wildcards, suffix):
    return os.path.join("results", "projects", wildcards.project, wildcards.sample, "panmap", wildcards.sample + "." + suffix)


def mapping_statistics_dir(wildcards):
    return os.path.join("results", "projects", wildcards.project, wildcards.sample, "mapping_statistics")


def sample_status_path(wildcards, step):
    return os.path.join("results", "projects", wildcards.project, wildcards.sample, "logs", "status", step + ".json")


def sample_metadata_path(wildcards):
    return os.path.join("results", "projects", wildcards.project, wildcards.sample, "logs", "metadata.json")


def sample_metadata_status_path(wildcards):
    return sample_status_path(wildcards, "metadata")


def project_samplesheet(wildcards):
    return PROJECTS[wildcards.project]["samplesheet"]


PANGENOME = config["pangenome"]
PANMAP_INDEX = config["panmap_index"]
for required_file in (PANGENOME, PANMAP_INDEX):
    if not Path(required_file).is_file():
        raise WorkflowError(f"Required pangenome resource is absent: {required_file}")
