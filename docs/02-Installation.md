# Requirements

- A Linux system with SLURM
- Snakemake 9 with the SLURM executor plugin (`snakemake-executor-plugin-slurm`)
- Singularity or Apptainer

Snakemake downloads the containers at the first start. The largest are the one for the reports and the one with minimap2 and StringTie.

# Installation

```
# Go to the folder where you would like to keep the pipeline
cd <folder>

git clone https://github.com/fischuu/Snakebite-GBS.git

# The folder of the pipeline, for the commands below
export PIPELINEFOLDER=$(pwd)/Snakebite-GBS
```

# Creating a project

```
# Each data set gets a project folder of its own
mkdir -p <project folder>
cd <project folder>

cp -r $PIPELINEFOLDER/config .
cp $PIPELINEFOLDER/run_Snakebite-GBS.sh .
mkdir -p reads resources
```

# Reference files

None is needed. With these, the pipeline does more. The paths go into `config/features.yaml`:

| Key | What it is | What it gives |
|-----|------------|---------------|
| `genome` | The genome of the species, or of a close relative (FASTA, plain or gzipped) | Variants with a place in the genome, and the modules `reference` and `compare` |
| `mock_reference` | The mock reference of an earlier project (FASTA) | Together with `existing_variants`, the module `genotype` |
| `existing_variants` | The variants that were called in this mock reference (VCF, not compressed) | The same |

[Ensembl](https://www.ensembl.org/info/data/ftp/index.html) and [NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/) have the genomes of
many species. Take one where **repeats aren't in small letters**, as the recognition sites are only found in capital letters. At Ensembl,
this is the file with `.dna.` in its name, and not the one with `.dna_sm.`. A file with small letters can be changed like this:

```
zcat genome_sm.fa.gz | awk '/^>/ { print; next } { print toupper($0) }' | gzip > resources/genome.fa.gz
```

The files of an earlier project are `results/mock/refine/mock_reference.fa` and `results/call/vcf/mock.filtered.vcf` there. If it was run
with a version before 0.24, they are `MockReference/MockReference.fa` and `VCF/FinalSetVariants_finalMock.vcf`.

# Next steps

[Setup](03-Setup.md)
