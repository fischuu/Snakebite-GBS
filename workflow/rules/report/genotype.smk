rule report__genotype:
    """Report on the module genotype: results, data volume and resources"""
    input:
        module_results(rules.genotype, "genotype"),
    output:
        pdf=PIPELINE_REPORT / "genotype.pdf",
        folder=directory(PIPELINE_REPORT / "genotype"),
    log:
        PIPELINE_REPORT / "genotype.log",
    benchmark:
        PIPELINE_REPORT / "genotype_benchmark.tsv"
    container:
        REPORT_IMAGE
    params:
        script=REPORT_SCRIPT,
        pipeline_folder=config["pipeline_folder"],
        features=config["features-file"],
        sample_file=config["sample-file"],
        project_folder=WD,
        rule_table=lambda wc: report_rule_table("genotype"),
        version=version,
        snakemake_version=SNAKEMAKE_VERSION,
    threads: esc("cpus", "report__genotype")
    resources:
        runtime=esc("runtime", "report__genotype"),
        mem_mb=esc("mem_mb", "report__genotype"),
        cpus_per_task=esc("cpus", "report__genotype"),
        slurm_partition=esc("partition", "report__genotype"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'report__genotype')['nvme']}",
        attempt=esc("attempt", "report__genotype"),
    shell:
        """
        exec > {log} 2>&1
        Rscript {params.script} module=genotype project={params.project_folder} \
            pipeline={params.pipeline_folder} features={params.features} samples={params.sample_file} \
            output={output.pdf} version={params.version} snakemake={params.snakemake_version} \
            rules={params.rule_table:q}
        """
