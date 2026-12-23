# Overview

Snakebite-GBS goes from the reads of a GBS or ddRAD library to the genotypes of all samples. It needs no reference genome: it builds a
mock reference from the reads themselves, following GBS-SNP-CROP. If there is a genome, the pipeline calls the variants in both, and shows how
well the mock reference covers the genome.

- **Four ways to use it**, by what you have: only reads, reads and a genome, reads and the mock reference of an earlier project, or all of it.
- **A mock reference that is checked.** Clusters that few samples have are removed, and the report shows what other limits would give.
- **New samples in old variants.** The module `genotype` looks at the variants of an earlier project in new samples, so that both can be
  compared.
- **With a genome, a look behind the scenes.** The genome is cut by the same enzymes in the computer. This shows which fragments were to be
  expected, and which of them the library has.

![Flow diagram of the pipeline](flowchart/flowchart.png)

The yellow steps need a genome or the results of an earlier project.

The pipeline is organised in modules, which can run one-by-one, and the user can also run individual tools. It runs on HPC
systems with SLURM, and all required software is bundled in containers. Each module has a PDF report.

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

# Installation, Setup and running the pipeline

- What the modules do, and what to know about the method: [Overview](docs/01-Overview.md)
- Install the pipeline and its reference files: [Installation](docs/02-Installation.md)
- Prepare the configuration files: [Setup](docs/03-Setup.md)
- Run the pipeline, and find your way in the results: [Usage](docs/04-Usage.md)
- The most common errors, and the known problems of the method: [Troubleshooting](docs/10-Troubleshooting.md)

**If you used a version before 0.24**, everything has another name and place now. The [CHANGELOG](CHANGELOG) has a table of the old and the new
ones, and the old version is still there under the tag or commit that you used.

# Demo run

To see the whole pipeline work before you have data of your own, there is a demo with public data: GBS libraries of five families of European
whitefish, each with dam, sire and one offspring.

```bash
python3 workflow/scripts/setup_demo.py --project <new folder> --account <SLURM account>
```

It downloads the reads and the genome from ENA, checks them and sets up the project folder. See [demo/README.md](demo/README.md) for the data, what to
expect and how to cite them.

# Contact

Please use the issue tracker on GitHub.

## References

The method:
- GBS-SNP-CROP: [Melo et al. 2016](https://doi.org/10.1186/s12859-016-0879-y), [code](https://github.com/halelab/GBS-SNP-CROP)
- The cuts of the enzymes follow [SimRAD](https://CRAN.R-project.org/package=SimRAD)

Reads and mock reference:
- [`FastQC`](https://github.com/s-andrews/FastQC)
- [`cutadapt`](https://github.com/marcelm/cutadapt)
- [`Trimmomatic`](https://github.com/usadellab/Trimmomatic)
- [`FASTX-Toolkit`](https://github.com/agordon/fastx_toolkit)
- [`MultiQC`](https://github.com/MultiQC/MultiQC)
- [`PEAR`](https://cme.h-its.org/exelixis/web/software/pear/)
- [`VSEARCH`](https://github.com/torognes/vsearch)

Alignments and variants:
- [`BWA`](https://github.com/lh3/bwa)
- [`SAMtools` and `BCFtools`](https://github.com/samtools/samtools)
- [`BEDTools`](https://github.com/arq5x/bedtools2)
- [`minimap2`](https://github.com/lh3/minimap2)
- [`StringTie`](https://github.com/gpertea/stringtie)
- [`featureCounts`](https://subread.sourceforge.net) (Subread)
- [`transanno`](https://github.com/informationsea/transanno)

The report of each module lists its tools with their versions and their papers. Please cite them.

# Provenance and acknowledgements

The analysis is the one of Snakebite-GBS up to version 0.23, which extended GBS-SNP-CROP. Version 0.24 gave it the layout that all Snakebite
pipelines share, and took over the commands and parameters of the tools. Five scripts of GBS-SNP-CROP are in
`workflow/scripts/gbs_snp_crop/`, with changes from earlier versions of this pipeline, see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

The layout, the configuration, the resource escalation and the report code come from
[Snakebite-Holoruminant-MetaG](https://github.com/fischuu/Snakebite-Holoruminant-MetaG) (version
0.7.0), which was re-implemented from code that was originally derived from
[`mg_assembly`](https://github.com/3d-omics/mg_assembly). Its README describes this in detail. The module layout, the rule naming
scheme and some helper code are shared with `mg_quant`, whose notice is in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

The conversion was done with AI assistance (Claude Code).

# Funding

The development of this pipeline received funding from the [ARCTAQUA project](https://site.nord.no/arctaqua/) and from GENOTYPE,
[Natural Resources Institute Finland (Luke)](https://www.luke.fi).
