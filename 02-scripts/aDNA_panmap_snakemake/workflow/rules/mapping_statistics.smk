rule mapping_statistics:
    input:
        bam=lambda wc: panmap_path(wc, "bam"),
        bai=lambda wc: panmap_path(wc, "bam.bai"),
        fastq=reads_for_sample,
        metadata=sample_metadata_path,
        upstream=lambda wc: sample_status_path(wc, "panmap")
    output:
        stats="results/projects/{project}/{sample}/mapping_statistics/{sample}_stats.tsv",
        reads="results/projects/{project}/{sample}/mapping_statistics/{sample}_read_stats.tsv",
        coverage="results/projects/{project}/{sample}/mapping_statistics/{sample}_covered_positions.tsv",
        plot="results/projects/{project}/{sample}/mapping_statistics/{sample}_mapping_stats.png",
        plot_svg="results/projects/{project}/{sample}/mapping_statistics/{sample}_mapping_stats.svg",
        status="results/projects/{project}/{sample}/logs/status/mapping_statistics.json"
    params:
        outdir=lambda wc: mapping_statistics_dir(wc), window=config["mapping_statistics"]["window_size"], minimum=config["mapping_statistics"]["minimum_depth"], samplesheet=lambda wc: PROJECTS[wc.project]["samplesheet"]
    conda: "../envs/mapping_statistics.yaml"
    log: "results/projects/{project}/{sample}/logs/mapping_statistics.log"
    benchmark: "results/projects/{project}/{sample}/logs/benchmarks/mapping_statistics.tsv"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project {wildcards.project} --sample {wildcards.sample} --step mapping_statistics --samplesheet {params.samplesheet} --log {log} --status {output.status} --skip-if-failed {input.upstream} --outputs {output.stats} {output.reads} {output.coverage} {output.plot} {output.plot_svg} --command \"python workflow/scripts/mapping_statistics.py --bam {input.bam} --fastq {input.fastq} --read-counts {input.metadata} --output-dir {params.outdir} --sample {wildcards.sample} --window-size {params.window} --minimum-depth {params.minimum}\""
