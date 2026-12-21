def fasta_of_query(wildcards):
    """What is compared with the genome: the clusters of the draft, or the mock reference"""
    return REFERENCE_FASTA[wildcards.query]


# The genome, all its fragments, and the ones of the size selection
COMPARE_WITH = ["genome", "digest", "digest_selected"]
