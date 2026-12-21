def fasta_of_reference(wildcards):
    """The sequences that the wildcard {reference} stands for"""
    return REFERENCE_FASTA[wildcards.reference]


def index_files(reference):
    """The files of BWA's index for one of the references"""
    return [
        BWA_INDEX / f"{reference}.{end}" for end in ("amb", "ann", "bwt", "pac", "sa")
    ]
