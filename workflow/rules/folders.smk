# Generate more configuration keys
# Define the script_folder dynamically based on the pipeline_folder
SCRIPT_FOLDER = os.path.join(config["pipeline_folder"], "workflow", "scripts")
GSC_SCRIPTS = os.path.join(SCRIPT_FOLDER, "gbs_snp_crop")

WD = os.getcwd()

# Files that several rules or modules read, so that each path is only spelled out once
LIBRARY = "{sample_id}.{library_id}"

# reads
READS = Path("results/reads")
RAW_MERGED = READS / "merge"

# reference
REFERENCE = Path("results/reference")
GENOME_FOLDER = REFERENCE / "genome"
GENOME_FASTA = GENOME_FOLDER / "genome.fa"
DIGEST = REFERENCE / "digest"

# preprocess
PREPROCESS = Path("results/preprocess")
CUTADAPT = PREPROCESS / "cutadapt"
TRIMMOMATIC = PREPROCESS / "trimmomatic"
TRIMMED = PREPROCESS / "merge"
FASTX = PREPROCESS / "fastx"
MULTIQC = PREPROCESS / "multiqc"

# mock
MOCK = Path("results/mock")
MOCK_DRAFT = MOCK / "gbs_snp_crop"
MOCK_REFINE = MOCK / "refine"
SAMPLE_LIST = MOCK_DRAFT / "samples.txt"
DRAFT_GENOME = MOCK_DRAFT / "draft.fa"
DRAFT_CLUSTERS = MOCK_DRAFT / "clusters.fa"
MOCK_FASTA = MOCK_REFINE / "mock_reference.fa"

# align
ALIGN = Path("results/align")
BWA = ALIGN / "bwa"
BWA_INDEX = ALIGN / "index"

# call
CALL = Path("results/call")
PILEUP = CALL / "samtools"
GSC = CALL / "gbs_snp_crop"
VCF = CALL / "vcf"
FLANKS = CALL / "flanks"

# compare
COMPARE = Path("results/compare")
MINIMAP2 = COMPARE / "minimap2"
LOCI = COMPARE / "loci"
READ_ENDS = COMPARE / "read_ends"
STRINGTIE = COMPARE / "stringtie"
SUBREAD = COMPARE / "subread"
VARIANTS_ON_GENOME = COMPARE / "variants"
SIMILARITY = COMPARE / "similarity"
TRANSANNO = COMPARE / "transanno"

# genotype
GENOTYPE = Path("results/genotype")
EXISTING_FASTA = GENOTYPE / "reference" / "mock_reference.fa"
BCFTOOLS = GENOTYPE / "bcftools"

# reports
PIPELINE_REPORT = Path("Rreports")

# The sequences that reads are mapped to and variants are called in, by the value of the wildcard {reference}
REFERENCE_FASTA = {
    "draft": DRAFT_GENOME,
    "clusters": DRAFT_CLUSTERS,
    "mock": MOCK_FASTA,
    "genome": GENOME_FASTA,
    "digest": DIGEST / "digest.fa",
    "digest_selected": DIGEST / "digest_selected.fa",
    "existing": EXISTING_FASTA,
}
