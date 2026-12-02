rule summarize_project:
    input:
        stats=lambda wc: [os.path.join("results", "projects", wc.project, s, "mapping_statistics", s+"_stats.tsv") for s in samples_for_project(wc)],
        damage=lambda wc: [os.path.join("results", "projects", wc.project, s, "pydamage", "pydamage_results.csv") for s in samples_for_project(wc)],
        fastq=fastq_for_project,
        metadata=lambda wc: [sample_metadata_path(type("W", (), {"project": wc.project, "sample": s})()) for s in samples_for_project(wc)],
        status=lambda wc: [sample_status_path(type("W", (), {"project": wc.project, "sample": s})(), "mapping_statistics") for s in samples_for_project(wc)]
    output: "results/projects/{project}/{project}_summary.tsv"
    params:
        samples=lambda wc: samples_for_project(wc),
        samplesheet=lambda wc: PROJECTS[wc.project]["samplesheet"]
    conda: "../envs/summary.yaml"
    log: "results/projects/{project}/logs/summary.log"
    benchmark: "results/projects/{project}/logs/benchmarks/summary.tsv"
    shell: "python3 workflow/scripts/run_safe_command.py --project {wildcards.project} --sample __project__ --step summarize_project --log {log} --status results/projects/{wildcards.project}/logs/status/summary.json --outputs {output} --command \"python workflow/scripts/summarize_project.py --samples {params.samples} --stats {input.stats} --damage {input.damage} --status {input.status} --metadata {input.metadata} --samplesheet {params.samplesheet} --output {output}\""

rule all_summary:
    input: [os.path.join("results", "projects", p, p+"_summary.tsv") for p in PROJECTS]
    output: "results/all_summary.tsv"
    conda: "../envs/summary.yaml"
    shell: "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_summary --log results/logs/all_summary.log --status results/logs/status/all_summary.json --outputs {output} --command \"python workflow/scripts/aggregate_outputs.py summaries --inputs {input} --output {output}\""

rule project_consensus:
    input:
        aggregator="workflow/scripts/aggregate_outputs.py",
        stats=lambda wc: [os.path.join("results", "projects", wc.project, s, "mapping_statistics", s+"_stats.tsv") for s in samples_for_project(wc)],
        consensus=lambda wc: [os.path.join("results", "projects", wc.project, s, "panmap", s+".consensus.fa") for s in samples_for_project(wc)],
        status=lambda wc: [sample_status_path(type("W", (), {"project": wc.project, "sample": s})(), "mapping_statistics") for s in samples_for_project(wc)]
    output: "results/projects/{project}/{project}_consensus_breadth50.fna"
    params: threshold=config["mapping_statistics"]["breadth_threshold"], column=config["mapping_statistics"]["breadth_column"]
    conda: "../envs/summary.yaml"
    shell: "python3 workflow/scripts/run_safe_command.py --project {wildcards.project} --sample __project__ --step project_consensus --log results/projects/{wildcards.project}/logs/project_consensus.log --status results/projects/{wildcards.project}/logs/status/project_consensus.json --outputs {output} --command \"python workflow/scripts/aggregate_outputs.py consensus --stats {input.stats} --consensus {input.consensus} --status {input.status} --threshold {params.threshold} --column {params.column} --output {output}\""

rule all_consensus:
    input:
        project_consensus=[os.path.join("results", "projects", p, p+"_consensus_breadth50.fna") for p in PROJECTS],
        aggregator="workflow/scripts/aggregate_outputs.py"
    output: "results/all_consensus_breadth50_depth3.fna"
    conda: "../envs/summary.yaml"
    shell: "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_consensus --log results/logs/all_consensus.log --status results/logs/status/all_consensus.json --outputs {output} --command \"python workflow/scripts/aggregate_outputs.py fasta --inputs {input.project_consensus} --output {output}\""

rule all_consensus_sequences:
    input: [os.path.join("results", "projects", project, sample, "panmap", sample+".consensus.fa") for project, sample in SAMPLE_PAIRS]
    output: "results/all_consensus.fna"
    conda: "../envs/summary.yaml"
    shell: "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_consensus_sequences --log results/logs/all_consensus_sequences.log --status results/logs/status/all_consensus_sequences.json --outputs {output} --command \"python workflow/scripts/aggregate_outputs.py fasta --inputs {input} --output {output}\""

rule all_plots:
    input:
        stats=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_stats.tsv") for project, sample in SAMPLE_PAIRS],
        png=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_mapping_stats.png") for project, sample in SAMPLE_PAIRS],
        svg=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_mapping_stats.svg") for project, sample in SAMPLE_PAIRS],
        status=[sample_status_path(type("W", (), {"project": project, "sample": sample})(), "mapping_statistics") for project, sample in SAMPLE_PAIRS],
        consolidator="workflow/scripts/consolidate_mapping_plots.py"
    output: directory("results/all_plots")
    conda: "../envs/summary.yaml"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_plots --log results/logs/all_plots.log --status results/logs/status/all_plots.json --output-dirs {output} --command \"python workflow/scripts/consolidate_mapping_plots.py --projects-dir results/projects --all-plots --output-dir {output}\""

rule all_vcf:
    input:
        vcfs=[os.path.join("results", "projects", project, sample, "panmap", sample+".vcf.gz") for project, sample in SAMPLE_PAIRS],
        status=[sample_status_path(type("W", (), {"project": project, "sample": sample})(), "panmap") for project, sample in SAMPLE_PAIRS]
    output: directory("results/all_vcf")
    conda: "../envs/summary.yaml"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_vcf --log results/logs/all_vcf.log --status results/logs/status/all_vcf.json --output-dirs {output} --command \"python workflow/scripts/collect_vcfs.py --vcf {input.vcfs} --status {input.status} --output-dir {output}\""

rule all_damage_plots:
    input:
        results=[os.path.join("results", "projects", project, sample, "pydamage", "pydamage_results.csv") for project, sample in SAMPLE_PAIRS],
        status=[sample_status_path(type("W", (), {"project": project, "sample": sample})(), "pydamage") for project, sample in SAMPLE_PAIRS]
    output: directory("results/all_damage_plots")
    conda: "../envs/summary.yaml"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_damage_plots --log results/logs/all_damage_plots.log --status results/logs/status/all_damage_plots.json --output-dirs {output} --command \"python workflow/scripts/collect_damage_plots.py --results {input.results} --status {input.status} --output-dir {output}\""

rule all_consensus_plots:
    input:
        stats=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_stats.tsv") for project, sample in SAMPLE_PAIRS],
        png=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_mapping_stats.png") for project, sample in SAMPLE_PAIRS],
        svg=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_mapping_stats.svg") for project, sample in SAMPLE_PAIRS],
        consensus="results/all_consensus_breadth50_depth3.fna",
        status=[sample_status_path(type("W", (), {"project": project, "sample": sample})(), "mapping_statistics") for project, sample in SAMPLE_PAIRS],
        consolidator="workflow/scripts/consolidate_mapping_plots.py"
    output: directory("results/all_consensus_breadth50_depth3_plots")
    conda: "../envs/summary.yaml"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project __global__ --sample __global__ --step all_consensus_plots --log results/logs/all_consensus_plots.log --status results/logs/status/all_consensus_plots.json --output-dirs {output} --command \"python workflow/scripts/consolidate_mapping_plots.py --projects-dir results/projects --consensus {input.consensus} --output-dir {output}\""

rule all_covered_positions:
    input:
        covered=[os.path.join("results", "projects", project, sample, "mapping_statistics", sample+"_covered_positions.tsv") for project, sample in SAMPLE_PAIRS],
        consolidator="workflow/scripts/consolidate_covered_positions.py"
    output: directory("results/all_covered_positions")
    conda: "../envs/summary.yaml"
    shell:
        "python3 workflow/scripts/consolidate_covered_positions.py --projects-dir results/projects --output-dir {output}"

rule project_consensus_plots:
    input:
        stats=lambda wc: [os.path.join("results", "projects", wc.project, s, "mapping_statistics", s+"_stats.tsv") for s in samples_for_project(wc)],
        png=lambda wc: [os.path.join("results", "projects", wc.project, s, "mapping_statistics", s+"_mapping_stats.png") for s in samples_for_project(wc)],
        svg=lambda wc: [os.path.join("results", "projects", wc.project, s, "mapping_statistics", s+"_mapping_stats.svg") for s in samples_for_project(wc)],
        status=lambda wc: [sample_status_path(type("W", (), {"project": wc.project, "sample": s})(), "mapping_statistics") for s in samples_for_project(wc)],
        consensus=lambda wc: os.path.join("results", "projects", wc.project, wc.project+"_consensus_breadth50.fna")
    output: directory("results/projects/{project}/{project}_breadth50_plots")
    conda: "../envs/summary.yaml"
    shell:
        "python3 workflow/scripts/run_safe_command.py --project {wildcards.project} --sample __project__ --step project_consensus_plots --log results/projects/{wildcards.project}/logs/project_consensus_plots.log --status results/projects/{wildcards.project}/logs/status/project_consensus_plots.json --output-dirs {output} --command \"python workflow/scripts/consolidate_mapping_plots.py --stats {input.stats} --png {input.png} --svg {input.svg} --status {input.status} --consensus {input.consensus} --output-dir {output}\""
