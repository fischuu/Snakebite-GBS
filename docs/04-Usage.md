<a name="toc"></a>
# Table of content
- The [`reads`](#reads) module
- The [`reference`](#reference) module
- The [`preprocess`](#preprocess) module
- The [`mock`](#mock) module
- The [`align`](#align) module
- The [`call`](#call) module
- The [`compare`](#compare) module
- The [`genotype`](#genotype) module

# Usage

The pipeline can run the entire workflow at once, but normally it is better to run one module after the other. Any
missing earlier step runs automatically. Add `-np` to a command for a dry run that only prints the commands.

```
# Everything
bash run_Snakebite-GBS.sh all

# One module, with its report in Rreports/<module>.pdf
bash run_Snakebite-GBS.sh <module>

# One tool of a module
bash run_Snakebite-GBS.sh <module>__<tool>

# Only the report of a module
bash run_Snakebite-GBS.sh report_<module>
```

## Demo run

A fixed public dataset goes through the whole pipeline: GBS libraries (EcoRI and SphI) of 15 farmed European whitefish: five families, each with dam,
sire and one offspring. Use it to see every step and result before you have data of your own, or to try a change on something known.

```bash
# What would be downloaded, and from where
python3 workflow/scripts/setup_demo.py --list

# Make the project, download and check the files, write the sample sheet and the settings. Run it on a login node, as it needs the network
python3 workflow/scripts/setup_demo.py --project /scratch/project_XXXXXXX/GBS_demo --account project_XXXXXXX
```

The script starts nothing. It ends with what is missing, and with the commands to go on with, which are the same as for any project.
[demo/README.md](../demo/README.md) describes the data, what to expect, and how to cite them.

## A good way through a project

1. `bash run_Snakebite-GBS.sh preprocess` trims the reads. Read `Rreports/preprocess.pdf`: it shows how many reads stay, and how long they
   are. Samples with few reads will have few genotypes.
2. `bash run_Snakebite-GBS.sh mock` builds the mock reference. `Rreports/mock.pdf` shows how many read pairs were used, how many clusters
   stay, and how many it would be with other limits. If you change `mock: refine` in `config/params.yaml`, only the steps from there run again.
3. `bash run_Snakebite-GBS.sh call` finds the variants. `Rreports/call.pdf` shows the genotypes of each sample, and which samples are similar.
   Samples that are not where they should be may be swapped.
4. `bash run_Snakebite-GBS.sh all` runs the rest.

New samples can be added later: add them to `config/samples.tsv` with `NO` in `use_for_mock`, and run the target again. The clusters stay as they
are, but the refinement counts the new samples too, so the mock reference can change, and all variants are called again. If the variants have to
stay the same, start a new project with the old mock reference and its variants, and use the module `genotype`.

## The results to start from

| File | What it has |
|------|-------------|
| `results/call/vcf/mock.filtered.vcf` | The variants in the mock reference, with the genotypes of all samples |
| `results/call/vcf/genome.filtered.vcf` | The same for the genome, if there is one |
| `results/mock/refine/mock_reference.fa` | The mock reference |
| `results/call/flanks/mock.fa` | Each variant with its surrounding, such as for designing primers |
| `results/compare/variants/mock.bam` | Where the variants of the mock reference are in the genome |
| `results/genotype/vcf/genotypes.vcf` | The genotypes of the samples at the variants of an earlier project |
| `results/preprocess/merge/` | The trimmed reads of each sample |
| `Rreports/` | A PDF for each module, and its tables and figures as files |


## Checking copied results

Each finished job also computes the md5 of its results. At the end of a run, they are in one list per tool folder, next to
the folder: `results/<module>/<tool>.md5`. After copying or moving results together with these lists, check them:

```
python3 $PIPELINEFOLDER/workflow/scripts/result_checksums.py check <copied folder>
```

To switch this off, set `result_checksums: "False"` in `config/config.yaml`.

<a name="reads"></a>
## 'reads'-module

Links the raw reads into `results/reads/` under the names `<sample_id>.<library_id>`, and checks them with FastQC.

`reads__merge` joins the raw reads of all libraries of a sample, with their md5, as the archives want them for a publication. It only runs if
you ask for it: `bash run_Snakebite-GBS.sh reads__merge`.

```
bash run_Snakebite-GBS.sh reads
```

Back to [Table of contents](#toc)

<a name="reference"></a>
## 'reference'-module

Runs if `genome` is set in `config/features.yaml`.

- `reference__genome`: links or unpacks the genome, and makes its index.
- `reference__digest`: cuts the genome with both enzymes. `results/reference/digest/digest.fa` has all fragments, `digest_selected.fa` the ones
  that have one enzyme at each end and the right length, and `fragments.tsv` a line for each.

```
bash run_Snakebite-GBS.sh reference
```

Back to [Table of contents](#toc)

<a name="preprocess"></a>
## 'preprocess'-module

- `preprocess__cutadapt`: removes the recognition sites from the reads.
- `preprocess__trimmomatic`: removes adapters and poor bases. A pair that lost one of its reads isn't used any more.
- `preprocess__merge`: joins the libraries of each sample. Everything after this starts from these reads.
- `preprocess__multiqc`: all quality reports in one page, `results/preprocess/multiqc/multiqc_report.html`.

`preprocess__fastx` replaces poor bases in the raw reads by N. No other step uses its result, so it only runs if you ask for it.

```
bash run_Snakebite-GBS.sh preprocess
```

Back to [Table of contents](#toc)

<a name="mock"></a>
## 'mock'-module

- `mock__gbs_snp_crop`: merges the read pairs of the samples with `YES` in `use_for_mock`, and clusters them. The draft is
  `results/mock/gbs_snp_crop/clusters.fa`, and `draft.fa` has the same clusters as one long sequence.
- `mock__refine`: keeps the clusters with enough reads in enough samples. `results/mock/refine/clusters.tsv` has the numbers of each cluster, and if
  it was kept.

```
bash run_Snakebite-GBS.sh mock
```

Back to [Table of contents](#toc)

<a name="align"></a>
## 'align'-module

`align__bwa` maps the reads of every sample to the draft, its clusters and the mock reference, and with a genome also to the genome, to all its
fragments, and to the ones of the size selection. Next to each `<sample_id>.bam`, there are `<sample_id>.flagstat.txt` with how much mapped, and
`<sample_id>.coverage.tsv` with the reads of each sequence.

```
bash run_Snakebite-GBS.sh align
```

Back to [Table of contents](#toc)

<a name="call"></a>
## 'call'-module

- `call__gbs_snp_crop`: counts the bases of all samples, takes the positions that differ, and calls the genotypes.
- `call__vcf`: writes the variants as `results/call/vcf/<reference>.<filtered|unfiltered>.vcf`, and in the formats of `other_formats`.
  `<reference>` is `draft`, `mock` or `genome`.
- `call__flanks`: the surrounding of each variant, as `results/call/flanks/<reference>.fa`.

The pileups are large and are removed once they were counted. `call__samtools` makes them again and keeps them, if you need them.

Please read the [known problems](10-Troubleshooting.md#known-problems) of this step.

```
bash run_Snakebite-GBS.sh call
```

Back to [Table of contents](#toc)

<a name="compare"></a>
## 'compare'-module

Runs if `genome` is set in `config/features.yaml`.

- `compare__minimap2`: maps the clusters to the genome and to its fragments.
- `compare__loci`: the places of the genome that the clusters cover, and the bases next to them, where the recognition sites should be.
- `compare__read_ends`: the same for the read pairs of each sample. With single-end reads, its files are empty.
- `compare__stringtie`, `compare__subread`: which places of the genome have reads, and how many, for each sample.
- `compare__variants`: where in the genome the variants of the mock reference are.
- `compare__similarity`: all numbers on how well the mock reference fits, in `results/compare/similarity/similarity.tsv`.

`compare__transanno` writes the variants of the mock reference with their coordinates in the genome, as a VCF. It only runs if you ask for it, and
its result has to be checked: each cluster is a sequence of its own, and only those that align well get a place. The others are in
`failed.vcf`: in a test with paired reads, 20 of 220, see "Known problems" in `docs/10-Troubleshooting.md`.

```
bash run_Snakebite-GBS.sh compare
```

Back to [Table of contents](#toc)

<a name="genotype"></a>
## 'genotype'-module

Runs if `mock_reference` and `existing_variants` are set in `config/features.yaml`.

- `genotype__reference`: links the existing mock reference, and makes its index.
- `genotype__bcftools`: genotypes the samples at the existing variants, and nowhere else. `results/genotype/vcf/genotypes.vcf` has all samples. A
  position without a variant in the new samples is in it too, with only the base of the reference.

These genotypes come from BCFtools and not from GBS-SNP-CROP, so the two can differ for samples that are in both projects.

```
bash run_Snakebite-GBS.sh genotype
```

Back to [Table of contents](#toc)

