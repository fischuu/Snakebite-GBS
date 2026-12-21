# Troubleshooting

- The log of a rule is next to its results. If a job failed, `<log>.try<N>` has the log of each attempt.
- SLURM's own output is in `.snakemake/slurm_logs/`.
- A container can't see a file: check the folders after `-B` in `run_Snakebite-GBS.sh`.
- `PIPELINE_DEBUG=1 bash run_Snakebite-GBS.sh <target>` also shows the settings of each rule.

## It stops before the first job

The message says which file and which setting to change. The most common ones are a sample sheet without the column `use_for_mock`, no
sample with `YES` in it, a name with other characters than letters, digits, `_` and `-`, and `mock: refine: min_samples` in `config/params.yaml` being larger than the number of samples.

## `reference__digest__run` fails with "no fragment has the right size"

Check `enzyme_1`, `enzyme_2` and the fragment lengths in `config/config.yaml`. The sites are only found in capital letters, so a genome that
is soft-masked (repeats in small letters) loses sites, and one in small letters has none.

## `mock__refine__run` fails with "no cluster is left"

Too few samples have enough reads on the same clusters. Lower `min_reads` and `min_samples` of `mock: refine`. If the report of the module
`mock` shows that hardly any read pair was merged or joined, look at `read_length` first, which has to fit your reads.

## The mock reference has far too many or far too few clusters

Too many clusters mean that the reads of one locus went into several. Lower `identity`, or look in the report of `preprocess` whether the
reads still have adapters. Too few, and loci that are much deeper than the others, mean that similar loci fell together.

## A job has failed, and the next start doesn't run it again

Snakemake (9.11 and 9.27 were tried) records a job that failed as if it had finished: the checksums of its inputs under 1 MB, its settings
and its command. Then it removes the results of that job. If the steps after it have results from an earlier run, Snakemake finds no reason
at the next start to run the job again. It says "Nothing to be done", or it runs other jobs and leaves this one out, and the results after
it stay the old ones. This concerns a project that runs again after a change, such as a new value in the configuration or an update of the
pipeline, and not its first run.

So after a run that ended with a failed job, look at the list of jobs of the next start, which `-n` prints without starting anything: the
rule that failed has to be in it. If it is missing, start it with `--forcerun`, and the steps after it run again too:

```
bash run_Snakebite-GBS.sh <target> --forcerun <rule>
```

The profiles in `config/profiles/` set `max-checksum-file-size: 0`, which solves one of these cases. Snakemake then looks at the times of
the files alone, so it sees an input that changed, such as a small table that an earlier step made new. A project whose profile doesn't have
this line yet needs it, and the line needs Snakemake 9.0 or newer. A changed setting, a changed command and an input that became empty are
still overlooked, so look at the list of jobs also with that line.

# Known problems

Version 0.24 gave the pipeline a new form and kept its analysis. These points were found on the way, with simulated data or by reading the
code. They were there before, and are still there, as a correction changes results. If one of them matters to you, please say so in the
issue tracker.

## In the variants

- **A variant isn't found if no sample is heterozygous.** `GBS-SNP-CROP-6_1.pl` looks at one sample after the other, and takes a position
  only if this sample has reads with two different bases. If some samples have only A and the others only G, the position is never looked at,
  unless a sequencing error adds a second base somewhere. This concerns inbred lines, small projects, and above all the loci that separate
  two groups completely: in the test data, these were the 7 variants of 257 that are missing, and all 6 that separate cases from controls.
- **In the mock reference, variants of short loci are lost.** BWA estimates the length of the fragments from the alignments, and in the mock
  reference most clusters have the same length: two reads with 20 T between them. So the pairs on a shorter cluster, whose reads overlap,
  aren't proper pairs, and `samtools mpileup` leaves them out, as `-A` isn't set. In the test with the real tools, 27 of the 32 variants that
  the mock reference missed had reads only from such pairs. Calls in the genome aren't affected, as its fragments have all lengths. With
  `extra: "-B -C 50 -A"` under `call: samtools` in `config/params.yaml`, the mock reference found 247 of 250 instead of 218, and the genome
  the same as before.
- **With single-end reads, the mock reference loses variants too.** Its clusters are often shorter than the reads, after Trimmomatic
  shortened some of them, so many reads stick out at the end of a cluster. `-C 50` of `samtools mpileup` counts these bases like mismatches,
  and leaves out most of these reads, above all the ones with the other allele. So heterozygotes look homozygous. In the test with the real
  tools, the mock reference found 116 of 135 variants, and 11 of the missed ones had lost a fifth to four fifths of their reads in this way.
  With `extra: "-B"` there, without `-C 50`, it found 130 of 135, all of them right, and the genome the same as before.
- **A read that starts on the reverse strand can add a base that isn't there.** `samtools mpileup` marks the first base of a read with `^`
  and the mapping quality as a character. `GBS-SNP-CROP-6_1.pl` removes the mark only in front of a `.`, a matching base of a read on the
  forward strand, so in front of a `,` the mapping quality is counted as a base: 32, 34, 38 and 51 are read as A, C, G and T. In the mock
  reference, the second reads of the pairs start together, right after the 20 T. In the test with the real tools, this made the only 2 wrong
  variants of the mock reference, where every sample seemed heterozygous. It can also change the read counts of real variants at such places.
- **The field AD of the VCF files has the deeper allele first**, and not REF and then ALT, as the format wants it. The genotypes (GT) are right.
  Don't give these files to a tool that calculates with AD.
- **Some candidates are lost if the reference has many sequences.** The command that joins the candidates of all samples compares the
  positions and not the names of the sequences. In a test, 7 of 3,761 were lost.
- With more than 1,000,000 candidates (`lines_per_part`), the VCF isn't sorted by sequence.
- With **exactly 20 samples**, the filter for the smallest number of samples with the rarer allele does nothing. Below 20, two samples are
  needed, and above 20 three.
- The names of the samples have `.` for each `_` in the VCF files.
- With `type: "indel"`, only insertions and deletions of up to 9 bases are read correctly.

## In the reads and the mock reference

- **cutadapt removes a recognition site wherever it is in a read**, with everything in front of it, and not only at its start. A read of a
  fragment that wasn't cut completely becomes shorter than it should.
- A step stops with a division by zero if PEAR merges every single read pair of a sample.
- Read pairs that don't overlap are joined with 20 T between them. This stretch is in the clusters, and similar in all of them.

## In the comparison with the genome

These only concern the module `compare`:

- **transanno can't move every variant of the mock reference to the genome.** minimap2 aligns the two reads of a joined cluster as two pieces,
  and for some places the chain of transanno doesn't cover the piece. In the test with paired reads, 20 of 220 variants were in `failed.vcf`
  with `NO_CHAIN`, half of them in the first read and half in the second. The 200 others got the right coordinates.
- The recognition sites of the genome are only found in capital letters.
- In the table on the similarity, the numbers of secondary alignments (`mtrs.secondary_alignments`, `fmtrs.secondary_alignments`) are the
  third and the fourth line of the list of flags. They are something else if there are supplementary alignments, and missing (NA) if the list is
  shorter.
- The bases to the left of a read pair are wrong if the names of the chromosomes are only numbers.
- If a cluster ends right at the end of a sequence of the genome, the bases after it don't exist. From there on, the pairs of left and right
  ends don't belong together. This is from reading the code, and wasn't tried.
