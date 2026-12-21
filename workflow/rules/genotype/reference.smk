rule genotype__reference__prepare:
    """Link the existing mock reference into the results, or decompress it, so that its indexes are written there"""
    input:
        lambda wildcards: existing_file(EXISTING_MOCK),
    output:
        EXISTING_FASTA,
    log:
        GENOTYPE / "reference" / "reference.log",
    benchmark:
        GENOTYPE / "reference" / "benchmark/prepare.tsv"
    container:
        docker["python"]
    threads: esc("cpus", "genotype__reference__prepare")
    resources:
        runtime=esc("runtime", "genotype__reference__prepare"),
        mem_mb=esc("mem_mb", "genotype__reference__prepare"),
        cpus_per_task=esc("cpus", "genotype__reference__prepare"),
        slurm_partition=esc("partition", "genotype__reference__prepare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'genotype__reference__prepare')['nvme']}",
        attempt=esc("attempt", "genotype__reference__prepare"),
    shell:
        """
        exec > {log} 2>&1
        debug "reference={input}"
        if [ "$(head -c 2 {input} | od -An -tx1 | tr -d ' ')" = "1f8b" ]; then
            gzip --decompress --stdout {input} > {output}
        else
            ln --symbolic "$(readlink --canonicalize {input})" {output}
        fi
        if [ "$(head -c 1 {output})" != ">" ]; then
            echo "ERROR: {input} isn't a FASTA file, as it doesn't start with >"
            exit 1
        fi
        """


rule genotype__reference:
    """The existing mock reference with its index"""
    input:
        EXISTING_FASTA,
        f"{EXISTING_FASTA}.fai",
