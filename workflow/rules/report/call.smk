rule report__call:
    """Report on the module call: results, data volume and resources"""
    input:
        module_results(rules.call, "call"),
    output:
        pdf=PIPELINE_REPORT / "call.pdf",
        folder=directory(PIPELINE_REPORT / "call"),
    log:
        PIPELINE_REPORT / "call.log",
    benchmark:
        PIPELINE_REPORT / "call_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("call"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__call")
    resources:
        runtime=esc("runtime", "report__call"),
        mem_mb=esc("mem_mb", "report__call"),
        cpus_per_task=esc("cpus", "report__call"),
        slurm_partition=esc("partition", "report__call"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__call')['nvme']}",
        attempt=esc("attempt", "report__call"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=call project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
