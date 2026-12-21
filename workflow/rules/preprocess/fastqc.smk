rule preprocess__fastqc:
    """FastQC reports of the trimmed reads of every sample"""
    input:
        [
            TRIMMED / f"{sample_id}_{end}_fastqc.zip"
            for sample_id in SAMPLES
            for end in ENDS
        ],
