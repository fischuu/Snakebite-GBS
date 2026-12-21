rule reference__genome__prepare:
    """Link the genome into the results, or decompress it, so that its indexes are written there and not into a shared folder"""
    input:
        genome_file,
    output:
        GENOME_FASTA,
    log:
        GENOME_FOLDER / "genome.log",
    benchmark:
        GENOME_FOLDER / "benchmark/prepare.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "reference__genome__prepare")
    resources:
        runtime=esc("runtime", "reference__genome__prepare"),
        mem_mb=esc("mem_mb", "reference__genome__prepare"),
        cpus_per_task=esc("cpus", "reference__genome__prepare"),
        slurm_partition=esc("partition", "reference__genome__prepare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__genome__prepare')['nvme']}",
        attempt=esc("attempt", "reference__genome__prepare"),
    shell:
        """
        exec > {log} 2>&1
        debug "genome={input}"
        # By content and not by name, as a wrong ending would give a genome that no tool can read
        if [ "$(head -c 2 {input} | od -An -tx1 | tr -d ' ')" = "1f8b" ]; then
            echo "Decompressing {input}"
            gzip --decompress --stdout {input} > {output}
        else
            ln --symbolic "$(readlink --canonicalize {input})" {output}
        fi
        if [ "$(head -c 1 {output})" != ">" ]; then
            echo "ERROR: {input} isn't a FASTA file, as it doesn't start with >"
            exit 1
        fi
        """


rule reference__genome:
    """The genome with its index"""
    input:
        GENOME_FASTA,
        f"{GENOME_FASTA}.fai",
