rule sample_metadata:
    input:
        reads=reads_for_sample
    output:
        metadata="results/projects/{project}/{sample}/logs/metadata.json",
        status="results/projects/{project}/{sample}/logs/status/metadata.json"
    params:
        library_type=library_type_for_sample,
        samplesheet=lambda wc: PROJECTS[wc.project]["samplesheet"]
    log: "results/projects/{project}/{sample}/logs/metadata.log"
    benchmark: "results/projects/{project}/{sample}/logs/benchmarks/metadata.tsv"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project {wildcards.project} --sample {wildcards.sample} --step metadata --samplesheet {params.samplesheet} --log {log} --status {output.status} --outputs {output.metadata} --command \"python3 workflow/scripts/sample_metadata.py --fastq {input.reads} --library-type {params.library_type} --output {output.metadata}\""
