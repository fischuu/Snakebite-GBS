rule report__mock:
    """Report on the module mock: results, data volume and resources"""
    input:
        module_results(rules.mock, "mock"),
    output:
        pdf=PIPELINE_REPORT / "mock.pdf",
        folder=directory(PIPELINE_REPORT / "mock"),
    log:
        PIPELINE_REPORT / "mock.log",
    benchmark:
        PIPELINE_REPORT / "mock_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("mock"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__mock")
    resources:
        runtime=esc("runtime", "report__mock"),
        mem_mb=esc("mem_mb", "report__mock"),
        cpus_per_task=esc("cpus", "report__mock"),
        slurm_partition=esc("partition", "report__mock"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__mock')['nvme']}",
        attempt=esc("attempt", "report__mock"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=mock project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
