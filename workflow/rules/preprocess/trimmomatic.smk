rule preprocess__trimmomatic__adapters:
    """Write the adapters of params.yaml as the FASTA file that Trimmomatic needs"""
    input:
        ADAPTER_FILE or [],
    output:
        TRIMMOMATIC / "adapters.fa",
    log:
        TRIMMOMATIC / "adapters.log",
    benchmark:
        TRIMMOMATIC / "benchmark/adapters.tsv"
    container:
        docker["python"]
    params:
        text=ADAPTER_TEXT,
    threads: esc("cpus", "preprocess__trimmomatic__adapters")
    resources:
        runtime=esc("runtime", "preprocess__trimmomatic__adapters"),
        mem_mb=esc("mem_mb", "preprocess__trimmomatic__adapters"),
        cpus_per_task=esc("cpus", "preprocess__trimmomatic__adapters"),
        slurm_partition=esc("partition", "preprocess__trimmomatic__adapters"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__trimmomatic__adapters')['nvme']}",
        attempt=esc("attempt", "preprocess__trimmomatic__adapters"),
    shell:
        """
        exec 2> {log}
        debug "file={input} text={params.text}"
        if [ -n "{input}" ]; then
            cat {input} > {output}
        else
            printf '{params.text}\\n' > {output}
        fi
        """


rule preprocess__trimmomatic__run:
    """Remove adapters and bases of low quality from the reads of one library"""
    input:
        reads=rules.preprocess__cutadapt__run.output,
        adapters=rules.preprocess__trimmomatic__adapters.output,
    output:
        reads=temp([TRIMMOMATIC / f"{LIBRARY}_{end}.fq.gz" for end in ENDS]),
        unpaired=[
            TRIMMOMATIC / f"{LIBRARY}_{end}.unpaired.fq.gz" for end in ENDS if PAIRED
        ],
    log:
        TRIMMOMATIC / f"{LIBRARY}.log",
    benchmark:
        TRIMMOMATIC / f"benchmark/{LIBRARY}.tsv"
    container:
        docker["gbs"]
    params:
        mode="PE" if PAIRED else "SE",
        # Each end has its pairs, and then the reads that lost their mate
        files=lambda wildcards, output: " ".join(
            str(path)
            for pair in zip(output.reads, output.unpaired or [""])
            for path in pair
        ),
        illuminaclip=params["preprocess"]["trimmomatic"]["illuminaclip"],
        min_length=params["preprocess"]["trimmomatic"]["min_length"],
        leading=params["preprocess"]["trimmomatic"]["leading"],
        sliding_window=params["preprocess"]["trimmomatic"]["sliding_window"],
        trailing=params["preprocess"]["trimmomatic"]["trailing"],
    threads: esc("cpus", "preprocess__trimmomatic__run")
    resources:
        runtime=esc("runtime", "preprocess__trimmomatic__run"),
        mem_mb=esc("mem_mb", "preprocess__trimmomatic__run"),
        cpus_per_task=esc("cpus", "preprocess__trimmomatic__run"),
        slurm_partition=esc("partition", "preprocess__trimmomatic__run"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__trimmomatic__run')['nvme']}",
        attempt=esc("attempt", "preprocess__trimmomatic__run"),
    shell:
        """
        exec > {log} 2>&1
        debug "library={wildcards.sample_id}.{wildcards.library_id} threads={threads} mode={params.mode}"
        # Without a limit, Java takes a quarter of the memory of the whole node
        java -Xmx$(( {resources.mem_mb} * 3 / 4 ))m -jar /Trimmomatic-0.38/trimmomatic-0.38.jar {params.mode} -phred33 -threads {threads} \
            {input.reads} {params.files} \
            MINLEN:{params.min_length} \
            ILLUMINACLIP:{input.adapters}:{params.illuminaclip} \
            LEADING:{params.leading} \
            SLIDINGWINDOW:{params.sliding_window} \
            TRAILING:{params.trailing}
        """


rule preprocess__trimmomatic:
    """The trimmed reads of all libraries. They are temporary, as preprocess__merge has them for each sample"""
    input:
        [
            TRIMMOMATIC / f"{sample_id}.{library_id}_{end}.fq.gz"
            for sample_id, library_id in SAMPLE_LIBRARY
            for end in ENDS
        ],
