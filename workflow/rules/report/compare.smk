rule report__compare:
    """Report on the module compare: results, data volume and resources"""
    input:
        module_results(rules.compare, "compare"),
    output:
        pdf=PIPELINE_REPORT / "compare.pdf",
        folder=directory(PIPELINE_REPORT / "compare"),
    log:
        PIPELINE_REPORT / "compare.log",
    benchmark:
        PIPELINE_REPORT / "compare_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("compare"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__compare")
    resources:
        runtime=esc("runtime", "report__compare"),
        mem_mb=esc("mem_mb", "report__compare"),
        cpus_per_task=esc("cpus", "report__compare"),
        slurm_partition=esc("partition", "report__compare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__compare')['nvme']}",
        attempt=esc("attempt", "report__compare"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=compare project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
