rule pydamage:
    input:
        bam=lambda wc: panmap_path(wc, "bam"), bai=lambda wc: panmap_path(wc, "bam.bai"), upstream=lambda wc: sample_status_path(wc, "panmap")
    output:
        result="results/projects/{project}/{sample}/pydamage/pydamage_results.csv",
        status="results/projects/{project}/{sample}/logs/status/pydamage.json"
    params:
        outdir="results/projects/{project}/{sample}/pydamage",
        samplesheet=lambda wc: PROJECTS[wc.project]["samplesheet"]
    threads: config["pydamage"]["threads"]
    conda: "../envs/pydamage.yaml"
    log: "results/projects/{project}/{sample}/logs/pydamage.log.pydamage"
    benchmark: "results/projects/{project}/{sample}/logs/benchmarks/pydamage.tsv"
    shell: "python3 workflow/scripts/run_safe_command.py --project {wildcards.project} --sample {wildcards.sample} --step pydamage --samplesheet {params.samplesheet} --log {log} --status {output.status} --skip-if-failed {input.upstream} --outputs {output.result} --command \"python workflow/scripts/run_pydamage.py --bam {input.bam} --outdir {params.outdir} --threads {threads}\""
