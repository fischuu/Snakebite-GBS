# Overview

The pipeline starts with the FASTQ files of a GBS library that was cut with two enzymes (ddRAD), of one or many samples, paired or
single-end. It ends with a VCF file that has the genotypes of all samples.

| Module | What it does |
|--------|--------------|
| `reads` | Links the raw reads, and checks their quality with FastQC |
| `reference` | Indexes the genome, and predicts which fragments the two enzymes cut it into. Runs if `genome` is set |
| `preprocess` | Removes recognition sites, adapters and poor bases (cutadapt, Trimmomatic), and joins the libraries of each sample |
| `mock` | Builds the mock reference: merges the read pairs (PEAR), clusters them (VSEARCH), and keeps the clusters with enough reads in enough samples |
| `align` | Maps the reads of all samples to the mock reference and its draft, and to the genome and its fragments if there is one (BWA) |
| `call` | Finds the variants and calls the genotypes (SAMtools, GBS-SNP-CROP), in the mock reference and in the genome |
| `compare` | Compares the mock reference with the genome: which places it covers, and where its variants are. Runs if `genome` is set |
| `genotype` | Genotypes the samples at the variants of an earlier project. Runs if `mock_reference` and `existing_variants` are set |

![Flow diagram of the pipeline](../flowchart/flowchart.png)

The yellow steps need a genome or the results of an earlier project.

# Four ways to use it

| You have | Set in `config/features.yaml` | You get |
|----------|-------------------------------|---------|
| Only reads | nothing | A mock reference, and the variants in it |
| Reads and a genome | `genome` | The same, the variants in the genome, and how well the mock reference fits to it |
| Reads, and the mock reference and variants of an earlier project | `mock_reference`, `existing_variants` | The same as with only reads, and the genotypes of the new samples at the old variants |
| All of it | all three | All of it |

# The steps, and why they are done in this way

**The recognition sites are cut off first.** Every read starts with the site of an enzyme, so these bases are the same everywhere and say
nothing about the sample.

**A read pair becomes one piece.** PEAR merges the two reads of a pair if they overlap. If they don't, the piece between them is unknown, and
they are joined with 20 T in place of it. Such a cluster is not as long as the real fragment.

**Similar pieces become a cluster, and each cluster a piece of the mock reference.** `identity` decides how similar they have to be. It
is a compromise: with a high value, the two alleles of a locus go apart, and no variant is found between them. With a low one, different loci
fall together, and their differences look like variants.

**Only some of the samples are needed for this.** `use_for_mock` in the sample sheet chooses them. More samples give rare loci too, but also
more clusters from errors, and a much longer run.

**The draft is refined.** All samples are mapped to the draft, and only clusters with enough reads in enough samples stay
(`mock: refine`). The report of the module shows how many clusters other limits would leave.

**Variants are called in the draft, the mock reference and the genome.** Take the ones in the mock reference. The draft shows what the
refinement changes, and the genome gives the variants a place. Each has a version with and one without the filters: the filtered one
is made for analyses, and the unfiltered one shows what was removed.

**The genome is cut in the computer too.** The module `reference` looks for the sites of both enzymes and takes the fragments with the right
length. A good library has reads on most of these, and few elsewhere.

# What to know before you use the results

GBS-SNP-CROP finds a variant only if at least one sample is heterozygous there. This and other known problems of the method are in
[Troubleshooting](10-Troubleshooting.md), and worth reading before you draw conclusions from a missing variant.

# What the pipeline doesn't do

- Libraries with one enzyme only. The trimming would work, but the prediction of the fragments needs two.
- Demultiplexing. The reads have to be in one file or pair of files per sample and lane.
- Species with more than two copies of their genome, and pools. The genotypes are those of diploids.
- Analyses of the population, imputation, or association tests. The report shows principal components and the similarity of the samples as a
  check, and the VCF and the formats of `other_formats` are the way to other tools.

# Next steps

[Installation](02-Installation.md)
