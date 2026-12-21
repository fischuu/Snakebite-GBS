include: "__functions__.smk"
include: "bwa.smk"


rule align:
    """Map the reads to the mock reference and its draft, and to the genome and its fragments if there is one"""
    input:
        rules.align__bwa.input,
        PIPELINE_REPORT / "align.pdf",
