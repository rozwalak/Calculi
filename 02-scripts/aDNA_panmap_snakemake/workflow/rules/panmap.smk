rule panmap:
    input:
        panman=PANGENOME,
        index=PANMAP_INDEX,
        reads=reads_for_sample
    output:
        bam="results/projects/{project}/{sample}/panmap/{sample}.bam",
        bai="results/projects/{project}/{sample}/panmap/{sample}.bam.bai",
        consensus="results/projects/{project}/{sample}/panmap/{sample}.consensus.fa",
        vcf="results/projects/{project}/{sample}/panmap/{sample}.vcf.gz",
        vcf_index="results/projects/{project}/{sample}/panmap/{sample}.vcf.gz.tbi",
        placement="results/projects/{project}/{sample}/panmap/{sample}.placement.tsv",
        reference="results/projects/{project}/{sample}/panmap/{sample}.ref.fa",
        status="results/projects/{project}/{sample}/logs/status/panmap.json"
    params:
        prefix="results/projects/{project}/{sample}/panmap/{sample}",
        samplesheet=lambda wc: PROJECTS[wc.project]["samplesheet"],
        dedup="--dedup" if config["panmap"]["deduplicate"] else "",
        clip="--clip" if config["panmap"]["clip"] else "",
        trim_start=config["panmap"]["trim_start"] if config["panmap"]["clip"] else 0,
        trim_end=config["panmap"]["trim_end"] if config["panmap"]["clip"] else 0,
        mask_left=config["panmap"]["mask_left"] if config["panmap"]["clip"] else 0,
        mask_right=config["panmap"]["mask_right"] if config["panmap"]["clip"] else 0,
        force_leaf="--force-leaf" if config["panmap"]["force_leaf"] else ""
    threads: config["panmap"]["threads"]
    conda:
        "../envs/panmap.yaml"
    log:
        "results/projects/{project}/{sample}/logs/panmap.log"
    benchmark:
        "results/projects/{project}/{sample}/logs/benchmarks/panmap.tsv"
    shell:
        """
        python3 workflow/scripts/run_safe_command.py \\
          --project {wildcards.project} --sample {wildcards.sample} --step panmap \\
          --samplesheet {params.samplesheet} --log {log} --status {output.status} \\
          --outputs {output.bam} {output.bai} {output.consensus} {output.vcf} {output.vcf_index} {output.placement} {output.reference} \\
          --command "{config[panmap][executable]} {input.panman} {input.reads} -i {input.index} -t {threads} -o {params.prefix} \\
            -a {config[panmap][aligner]} {params.dedup} \\
            --min-seed-quality {config[panmap][min_seed_quality]} \\
            --trim-start {params.trim_start} --trim-end {params.trim_end} \\
            --mask-left {params.mask_left} --mask-right {params.mask_right} {params.clip} \\
            --min-depth {config[panmap][min_depth]} {params.force_leaf} \\
            -k {config[panmap][kmer]} -s {config[panmap][syncmer]} -l {config[panmap][lmer]} && \\
            if [ '{params.clip}' = '--clip' ]; then \\
              mv {params.prefix}.masked.bam {output.bam} && \\
              mv {params.prefix}.masked.bam.bai {output.bai}; \\
            fi"
        """
