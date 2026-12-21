rule preprocess__multiqc__run:
    """One interactive page for the quality of the raw and the trimmed reads, and for what the trimming removed"""
    input:
        rules.reads__fastqc.input,
        rules.preprocess__merge.input,
        rules.preprocess__fastqc.input,
    output:
        html=MULTIQC / "multiqc_report.html",
        data=directory(MULTIQC / "multiqc_report_data"),  # MultiQC names it after --filename
    log:
        MULTIQC / "multiqc.log",
    benchmark:
        MULTIQC / "benchmark/multiqc.tsv"
    container:
        docker["multiqc"]
    params:
        folder=MULTIQC,
        folders=f"{READS} {CUTADAPT} {TRIMMOMATIC} {TRIMMED}",
        name=f"Snakebite-GBS {version}",
        extra=params["preprocess"]["multiqc"]["extra"],
    threads: esc("cpus", "preprocess__multiqc__run")
    resources:
        runtime=esc("runtime", "preprocess__multiqc__run"),
        mem_mb=esc("mem_mb", "preprocess__multiqc__run"),
        cpus_per_task=esc("cpus", "preprocess__multiqc__run"),
        slurm_partition=esc("partition", "preprocess__multiqc__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__multiqc__run')['nvme']}",
        attempt=esc("attempt", "preprocess__multiqc__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "folders={params.folders} extra={params.extra}"
        # Folders and not files, as the names of some hundred samples would be too long for one command
        multiqc --force --no-version-check --title "{params.name}" --filename multiqc_report.html --outdir {params.folder} \
            {params.extra} {params.folders}
        """


rule preprocess__multiqc:
    """The page of MultiQC"""
    input:
        rules.preprocess__multiqc__run.output.html,
