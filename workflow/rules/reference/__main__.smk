include: "__functions__.smk"
include: "genome.smk"
include: "digest.smk"


rule reference:
    """Index the genome, and predict the fragments that the enzymes cut it into"""
    input:
        rules.reference__genome.input,
        rules.reference__digest.input,
        PIPELINE_REPORT / "reference.pdf",
