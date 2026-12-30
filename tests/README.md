# Tests

Checks to run when you change the pipeline.

| Test | What it proves | What it needs |
|------|----------------|---------------|
| `functions/run.py --prove`, `functions/run.R --prove` | Every function of the pipeline does what it should, and a test notices if one does nothing. See `functions/README.md` | Python with pandas, R with the packages of the reports |
| `reports/check_module_targets.py <pipeline folder> [snakemake]` | The target of each module makes its own report and no other, without a loop, in a dry run | Snakemake |
| `resources/check_resource_sets.py [config] [escalation]` | Every resource set fits the published limits of CSC's Roihu, and every set in `escalation.yaml` exists | PyYAML |
| `settings/check_messages.py <pipeline folder> [snakemake]` | Wrong settings stop the pipeline before the first job, with a message that says what to change | Snakemake, PyYAML |
| `real_tools/run.sh <project> <targets>` | The pipeline works from the reads to the reports with its real containers | Docker, Snakemake |
| `real_tools/check_results.py <project>` | The results of such a run are right: the fragments, the mock reference, the variants and the genotypes that were put into the data | Python |

The resource escalation and the checksums of the results are shared by all Snakebite pipelines. Their
tests are in Snakebite-Holoruminant-MetaG (`tests/escalation/`, `tests/result_checksums/`).

## The run with the real tools

`data/make_data.py` simulates eight samples with a genome of 590,000 bases, the cuts of EcoRI and SphI, 257 variants, and the reads of a paired
library, one sample with two lanes. It also writes the mock reference and the variants of an "earlier project". So every answer is known.

```bash
bash tests/real_tools/make_project.sh <new folder>
bash tests/real_tools/run.sh <new folder> all
python3 tests/real_tools/check_results.py <new folder>
```

`make_project.sh <new folder> single` makes a project with single-end reads, and `noref` one without a genome and without an earlier project. It needs
PyYAML (`PYTHON=<path>` for another Python), and `run.sh` takes `SNAKEMAKE=<path>` and `CORES=<n>`. `shim/singularity` stands in for Apptainer and
starts the containers with Docker, without a network, as on a compute node.

On a Mac with an Apple chip, Docker imitates an Intel processor, where MultiQC can't work. So the stand-in writes a placeholder for it, and only
MultiQC is then not tested. Java can hang there too, with Trimmomatic at full CPU and no end. It needs seconds here, so stop a container that
runs longer with `docker kill`, and Snakemake tries again. With one thread it didn't hang: give `preprocess__trimmomatic__run` a set with
`cpus: 1` in the project's `config/escalation.yaml`. The number of threads doesn't change its results.

`check_results.py` counts the variants that the method can't find separately: the ones without a heterozygous sample, see "Known problems" in
`docs/10-Troubleshooting.md`. If that is corrected one day, it shows. With single-end reads, only the variants within the reads count.

**What ran so far** (version 0.24.1, on a Mac): this project, paired and single-end, with the containers of the pipeline, and `compare__transanno`,
which is only made if asked for. Stand-ins were only FastQC and samtools of the shared helpers, as their image didn't fit on the disk of
Docker there: another image had FastQC 0.13.0 and samtools 1.22. MultiQC wrote the placeholder. All comparisons passed:

| | Paired | Single-end |
|---|---|---|
| Genome: variants found | 250 of 250 | 135 of 135 |
| Genome: calls that were planted | 250 of 250 | 135 of 135 |
| Genome: genotypes that are right | 1,975 of 1,976 | 1,065 of 1,067 |
| Mock reference: variants found | 218 of 250 | 116 of 135 |
| Mock reference: calls that were planted | 218 of 220 | 116 of 116 |
| Existing variants: genotypes that are right | 904 of 904 | 504 of 504 |
| transanno: variants moved to the genome | 200 of 220 | 116 of 116 |
| transanno: at a planted place, with its alleles | 198 of 200 | 116 of 116 |

The variants that the mock reference missed, and its 2 wrong calls, come from three of the "Known problems": pairs on short clusters aren't
proper pairs, `-C 50` with single-end reads, and the mark of a read start. The 2 wrong calls are also the 2 that transanno moved to a place
without a variant, and the 20 that it couldn't move are in the list of problems too. With small stand-ins for cutadapt, Trimmomatic, PEAR, VSEARCH,
BEDTools, StringTie, featureCounts and fastq_masker, in an earlier test, the mock reference found 229 and 135. They didn't trim by quality,
so the clusters of single-end reads were as long as the reads, and fewer pairs were merged.

What this can't show in any case: how the tools do with real genomes, which have repeats and are a thousand times larger, the resources of the jobs,
and everything about SLURM.
