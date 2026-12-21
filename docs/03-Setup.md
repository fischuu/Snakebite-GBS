# Setting up the pipeline

All settings are in the project folder, so the pipeline folder stays as it is.

## run_Snakebite-GBS.sh

Starts the pipeline. Set `projectFolder`, the folders for Apptainer, and check that the folders after `-B` include all folders
that the project reads from.

## config/config.yaml

`pipeline_folder` is the folder of the pipeline. Then describe your library:

| Setting | Meaning |
|---------|---------|
| `enzyme_1` | The recognition site of the first enzyme, where the forward reads start, such as `GAATTC` for EcoRI |
| `enzyme_2` | The site of the second enzyme, where the reverse reads start, such as `GCATGC` for SphI |
| `min_fragment_length`, `max_fragment_length` | The size selection of the wet lab. Only used with a genome |

The settings that end with `-file` say where the other files are, relative to the project folder. `result_checksums` is explained in
[Usage](04-Usage.md).

`resource_sets` has the sizes of the SLURM jobs. The defaults are for CSC's
Roihu, so check them on another system. The smallest, `tiny`, is for steps that take seconds.

`test_error: "True"` adds the rule `test_error`, which fails on purpose, to try out retries on a cluster. It is for developers, and off without the line.

## config/escalation.yaml

Which resource sets each rule tries. When a job fails, the next one is a new job with the next set. A rule without a line gets
`small, medium, large`, and the start warns about lines for rules that don't exist.

## config/features.yaml

The genome, and the results of an earlier project. All of them can stay empty, see [Installation](02-Installation.md).

## config/params.yaml

The parameters of the tools, with a comment for each. These depend on your data, so look at them first:

| Setting | When to change it |
|---------|-------------------|
| `preprocess: trimmomatic: adapters` | The default is the adapter of Nextera libraries |
| `mock: gbs_snp_crop: read_length` | **The length of your reads.** A read pair that doesn't overlap is lost if its reads are some bases shorter than this |
| `mock: gbs_snp_crop: identity` | Higher if different loci fall together, lower if the species varies a lot |
| `mock: refine: min_samples` | Lower with very few samples, higher with several hundred |
| `call: gbs_snp_crop: min_call_rate` | Higher for fewer, more complete variants |
| `call: gbs_snp_crop: type` | `indel` to call insertions and deletions too |
| `call: vcf: other_formats` | If another program needs a format other than VCF |

## config/samples.tsv

A table with tabs between the columns, one row per library, which mostly is a lane:

| Column | Content |
|--------|---------|
| `sample_id` | Name of the sample. It starts with a letter or digit, and has letters, digits, `_` and `-` only |
| `library_id` | Name of the lane or library, such as `L001`, of the same characters. It has to be unique within a sample |
| `forward_filename`, `reverse_filename` | The FASTQ files, gzipped. For single-end reads, `reverse_filename` stays, with nothing in it |
| `use_for_mock` | `YES` if the mock reference is built from this sample too, otherwise `NO` |
| `group` (optional) | A group such as a population or a family, for the figures of the reports |
| `casecontrol` (optional) | `case` or `control`. The report of the module `call` then lists variants that separate the two |

The lanes of a sample are joined after the trimming. All samples are genotyped, also those with `NO`. For the mock reference, take the samples
with the most reads, and some from each group. If you have paired and single-end reads, make two projects.

With the reads in the folder `reads/`, this script writes the table. Here, the 10 samples with the most data get `YES`:

```
bash $PIPELINEFOLDER/workflow/scripts/createSampleSheet.sh --mock 10
```

It knows the names of Illumina (`fish01_S1_L001_R1_001.fastq.gz` is the sample `fish01` with the library `S1_L001`) and of ENA
(`ERR123_1.fastq.gz`). `--help` shows its options for other names and for single-end reads.

## config/profiles/

The SLURM settings of each cluster. Set `slurm_account` to your project.

# Next steps

[Usage](04-Usage.md)
