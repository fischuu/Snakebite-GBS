def _reads_sample_row(wildcards):
    """Look up the samples.tsv row matching a sample/library wildcard pair"""
    matches = samples.query(
        "sample_id == @wildcards.sample_id and library_id == @wildcards.library_id"
    )
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one samples.tsv row for sample={wildcards.sample_id!r}, "
            f"library={wildcards.library_id!r}; found {len(matches)}"
        )
    return matches.iloc[0]


def raw_reads(wildcards):
    """The FASTQ files listed in samples.tsv for this sample/library: two, or one for single-end reads"""
    row = _reads_sample_row(wildcards)
    return [
        row[column] for column in ("forward_filename", "reverse_filename")[: len(ENDS)]
    ]


def libraries_of_sample(folder, wildcards):
    """The files of one end of all libraries of a sample in a folder, in the order of samples.tsv"""
    return [
        folder / f"{sample_id}.{library_id}_{wildcards.end}.fq.gz"
        for sample_id, library_id in SAMPLE_LIBRARY
        if sample_id == wildcards.sample_id
    ]
