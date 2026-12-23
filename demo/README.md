# Demo run

A fixed public dataset that goes through the whole pipeline. Use it to see every step and every result before you have data of your own,
and to try a change of the pipeline, of its settings or of the cluster on something known.

```bash
python3 workflow/scripts/setup_demo.py --list
python3 workflow/scripts/setup_demo.py \
    --project /scratch/project_XXXXXXX/GBS_demo \
    --account project_XXXXXXX
```

The first command shows what would be downloaded. The second one makes the project folder as for any project, downloads the reads and the
genome on the computer where you call it, so on a login node, checks them, and writes the sample sheet and the settings. It starts nothing:
it ends with the commands to go on with. If a download breaks, call it again with the same folder.

**In Snakekeeper**, the button **Demo** of this pipeline does all of this and starts the run when everything is there. It offers the runs of
`runs.tsv`: `all` and `extra`. By hand, `--run <name>` prepares one of them.

## The data

Five families of farmed European whitefish (*Coregonus lavaretus*) from the Finnish breeding programme, each with a mother (dam), a father (sire)
and one of their offspring. The reads are from the European Nucleotide Archive (ENA), study
[PRJEB66491](https://www.ebi.ac.uk/ena/browser/view/PRJEB66491): "Optimisation of Genotyping-by-Sequencing pipeline using Cattle and European
whitefish data". This is the study in which Snakebite-GBS was described. It has 36 libraries of cattle and 66 of whitefish, and the demo takes the 15
of the families, all of them whole:

| Run | Sample in the study | Sample in the demo | Read pairs | Bases | File with the EcoRI end |
|-----|---------------------|--------------------|------------|-------|-------------------------|
| [ERR12530334](https://www.ebi.ac.uk/ena/browser/view/ERR12530334) | Fam_4_dam_532 | fam04_dam | 1,621,338 | 245 Mb | `_2` |
| [ERR12530335](https://www.ebi.ac.uk/ena/browser/view/ERR12530335) | Fam_4_sire_12012 | fam04_sire | 1,428,762 | 216 Mb | `_1` |
| [ERR12530333](https://www.ebi.ac.uk/ena/browser/view/ERR12530333) | Fam_4_533_385 | fam04_offspring | 1,540,368 | 233 Mb | `_1` |
| [ERR12530337](https://www.ebi.ac.uk/ena/browser/view/ERR12530337) | Fam_5_dam_507 | fam05_dam | 1,307,054 | 197 Mb | `_1` |
| [ERR12530338](https://www.ebi.ac.uk/ena/browser/view/ERR12530338) | Fam_5_sire_12014 | fam05_sire | 1,445,830 | 218 Mb | `_1` |
| [ERR12530336](https://www.ebi.ac.uk/ena/browser/view/ERR12530336) | Fam_5_507_127 | fam05_offspring | 1,507,691 | 228 Mb | `_1` |
| [ERR12530340](https://www.ebi.ac.uk/ena/browser/view/ERR12530340) | Fam_7_dam_515 | fam07_dam | 1,600,934 | 242 Mb | `_1` |
| [ERR12530341](https://www.ebi.ac.uk/ena/browser/view/ERR12530341) | Fam_7_sire_12019 | fam07_sire | 1,483,889 | 224 Mb | `_1` |
| [ERR12530339](https://www.ebi.ac.uk/ena/browser/view/ERR12530339) | Fam_7_515_229 | fam07_offspring | 1,470,750 | 222 Mb | `_1` |
| [ERR12530343](https://www.ebi.ac.uk/ena/browser/view/ERR12530343) | Fam_9_dam_504 | fam09_dam | 1,809,355 | 273 Mb | `_2` |
| [ERR12530344](https://www.ebi.ac.uk/ena/browser/view/ERR12530344) | Fam_9_sire_12023 | fam09_sire | 1,594,667 | 241 Mb | `_1` |
| [ERR12530342](https://www.ebi.ac.uk/ena/browser/view/ERR12530342) | Fam_9_504_481 | fam09_offspring | 1,412,597 | 213 Mb | `_2` |
| [ERR12530331](https://www.ebi.ac.uk/ena/browser/view/ERR12530331) | Fam_10_dam_413 | fam10_dam | 1,584,959 | 239 Mb | `_2` |
| [ERR12530332](https://www.ebi.ac.uk/ena/browser/view/ERR12530332) | Fam_10_sire_12024 | fam10_sire | 1,549,617 | 234 Mb | `_1` |
| [ERR12530330](https://www.ebi.ac.uk/ena/browser/view/ERR12530330) | Fam_10_414_83 | fam10_offspring | 1,276,810 | 193 Mb | `_1` |

These are ddRAD libraries, cut with EcoRI and SphI, and sequenced on an Illumina NextSeq 550 with 2 x 75 bases. Each run is one fish, so nothing has
to be demultiplexed. The study names the dams and the sires. The third fish of each family is the offspring, as the paper describes them as parents with
one offspring.

**In four runs, the two files are the other way round.** The forward reads should start at the EcoRI site. In ERR12530331, ERR12530334, ERR12530342
and ERR12530343, it is the file `_2` that does. The sample sheet of the demo takes this into account: for these four, `_2` is in the column
`forward_filename`. This is no mistake, so leave it as it is.

The genome is `CoLaFin` ([GCA_965118095.1](https://www.ebi.ac.uk/ena/browser/view/GCA_965118095.1)), the genome of a whitefish from the same breeding
programme. It has 2.94 billion bases in 6,706 contigs, which aren't assembled to chromosomes. The demo takes the file of ENA, as its repeats aren't in
small letters. The file of the same genome at NCBI may have them, and then the recognition sites in them aren't found.

Why these data: they are what the pipeline was made for, fish with a mock reference and with a genome. The families are known, so you can see if the
genotypes make sense. And the paper has results to compare with.

### The settings that the demo changes

| Setting | Value | Why |
|---------|-------|-----|
| `genome` | the file above | The modules `reference` and `compare` run too |
| `min_fragment_length`, `max_fragment_length` | 150 and 400 | The sizes that the authors found in these libraries |
| `preprocess: cutadapt: extra` | `-g ^CAATTC` | The forward reads start with `CAATTC` and not with `GAATTC`, as the adapter changes the first base. Without this, 97 to 99% of them keep these bases, and the wrong C can look like a variant |
| `mock: gbs_snp_crop: read_length` | 75 | The length of the reads. With the default of 125, no pair would be joined |
| `mock: gbs_snp_crop: identity` | 0.85 | The value that the authors chose for these libraries |

All other settings are the defaults of the pipeline. The authors used some others, such as stricter limits for the refinement and for homozygotes.

The mock reference is built from the five dams, one fish of each family. The paper recommends three to five samples.

## Cite the data

If you show results of this demo, cite the data and not only the pipeline:

- The reads: Fischer D, Tapio M, Bitz O, Iso-Touru T, Kause A, Tapio I (2025). Fine-tuning GBS data with comparison of reference and mock genome
  approaches for advancing genomic selection in less studied farmed species. BMC Genomics 26: 111. https://doi.org/10.1186/s12864-025-11296-4
- Their accession: European Nucleotide Archive, study PRJEB66491 (ERP151544), runs ERR12530330 to ERR12530344.
  https://www.ebi.ac.uk/ena/browser/view/PRJEB66491
- The genome: Pokharel K, Fischer D, Iso-Touru T, Tapio I, Tapio M, Leinonen T, Kause A (2025). The genome assembly of the farmed European whitefish
  Coregonus lavaretus L. from the Finnish selective breeding programme. BMC Genomic Data 26: 22. https://doi.org/10.1186/s12863-025-01313-6
- Its accession: European Nucleotide Archive, study PRJEB69218, assembly GCA_965118095.1. https://www.ebi.ac.uk/ena/browser/view/PRJEB69218

Both papers name the accession in their section on data availability. Data in ENA can be used without restrictions,
see https://www.ebi.ac.uk/ena/browser/about/data-reuse .

## What you need

- Nothing has to be installed by hand besides the pipeline itself, see `docs/02-Installation.md`. The demo brings the reads and the genome, and
  Snakemake downloads the containers at the first start.
- 2.9 GB for the downloads: 2.1 GB of reads, and 0.8 GB for the genome.
- We guess that the results need some 50 GB more while the pipeline runs. Most of that is for the genome, its fragments and their indexes for BWA, and
  for the alignments of 15 samples to six references.

## Run it

The script prints the commands. The whole pipeline is `bash run_Snakebite-GBS.sh`, and one module after the other works too, for example
`bash run_Snakebite-GBS.sh preprocess`, then `mock`, `call` and `compare`, as `docs/04-Usage.md` describes it.

These steps aren't part of `all`, and work with the demo when you ask for them:

```bash
bash run_Snakebite-GBS.sh compare__transanno   # the variants of the mock reference with their places in the genome
bash run_Snakebite-GBS.sh reads__merge         # the raw reads of each sample, with their md5
bash run_Snakebite-GBS.sh preprocess__fastx    # the raw reads with poor bases as N
```

The module `genotype` needs the mock reference and the variants of an earlier project. When the demo is through, it can be its own earlier project.
Copy the two files:

```bash
cp results/mock/refine/mock_reference.fa resources/earlier_mock_reference.fa
cp results/call/vcf/mock.filtered.vcf resources/earlier_variants.vcf
```

Then set `mock_reference: "resources/earlier_mock_reference.fa"` and `existing_variants: "resources/earlier_variants.vcf"` in
`config/features.yaml`, and start `bash run_Snakebite-GBS.sh genotype`. It genotypes the same fish with BCFtools, so you can compare its genotypes
with those of GBS-SNP-CROP.

## What to expect

`Rreports/` gets one PDF for each module. The demo has not been run on a cluster yet, so there are no expected numbers to compare with. This is what
the data and the paper let us expect:

- **Families:** in the report of `call`, an offspring should be about as similar to its dam as to its sire, and more similar to both than to
  fish of other families. In the paper, parents and offspring had a relatedness of 0.49 on average with the mock reference and 0.53 with a genome,
  and the two parents of a family weren't related to each other. The families come from one breeding programme, so don't expect five clear groups.
- **Reads:** nearly all start with the site of their enzyme. The first 20,000 read pairs of each run had `CAATTC` in 97 to 99% of the forward reads and
  `CATGC` in 87 to 96% of the reverse reads. The poor quality at the ends shortens many reads.
- **Joined pairs:** by our estimate, about 60% of the pairs are long enough after the trimming to be joined for the mock reference, before those are
  taken out that overlap.
- **Predicted fragments:** the module `reference` finds 35,411 fragments with both enzymes and 150 to 400 bases. This number we did calculate, with the
  script of the pipeline and this genome.
- **Variants:** the paper found 18,678 in the mock reference and 23,275 in a genome. It had all whitefish, another genome (*Coregonus* sp.
  'balchen', AWG_v2) and other limits. So the demo should have a number in the thousands, and not the same one.
- **Mapped reads:** about 90% in the paper, for the mock reference and for the genome.

## Limits

- The ancestors of whitefish and salmon doubled their genome, and a good part of it is still nearly the same twice. Reads of two such places fall
  together, and then every fish looks heterozygous there. So variants where nearly all samples are heterozygous are suspicious. Species without this
  give cleaner results.
- The five families are groups for the figures, and no populations. There is no trait either, so the list of variants for cases and controls stays out.
- The genome has contigs and no chromosomes, so there is no view along a chromosome.
- The known problems of the method in `docs/10-Troubleshooting.md` concern this demo too.
