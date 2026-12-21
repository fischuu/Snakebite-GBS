# The functions that only the reports of Snakebite-GBS have

sheet <- function(...) {
  data.frame(sample_id = c("trout_1", "trout_1", "char"), library_id = c("L1", "L2", "L1"), reverse_filename = c("b", "d", "f"), use_for_mock = c("YES", "YES", "NO"), ...)
}

test("samples of the run", {
  ctx$samples <- sheet(group = c("north", "north", NA))
  equal(sample_names(), c("trout_1", "char"))
  equal(levels(sample_factor("char")), c("char", "trout_1"))
  equal(as.character(sample_factor(c("char", "trout_1"))), c("char", "trout_1"))
  equal(mock_samples(), "trout_1")
  equal(sheet_column("group"), c(trout_1 = "north", char = "not given"))
  equal(sheet_column("casecontrol"), NULL)
  equal(paired(), TRUE)
  ctx$samples$reverse_filename <- NA
  equal(paired(), FALSE)
})

test("logs of Trimmomatic", {
  found <- read_trimmomatic(write("t", c("TrimmomaticPE: Started with arguments:", "Input Read Pairs: 1000 Both Surviving: 800 (80.00%) Forward Only Surviving: 100 (10.00%) Reverse Only Surviving: 60 (6.00%) Dropped: 40 (4.00%)")))
  equal(unlist(found), c(input = 1000, kept = 800, forward_only = 100, reverse_only = 60, dropped = 40))
  found <- read_trimmomatic(write("t", c("TrimmomaticSE: Started with arguments:", "Input Reads: 1000 Surviving: 900 (90.00%) Dropped: 100 (10.00%)")))
  equal(unlist(found), c(input = 1000, kept = 900, forward_only = 0, reverse_only = 0, dropped = 100))
})

test("logs of cutadapt", {
  pairs <- c("=== Summary ===", "", "Total read pairs processed:              1,234", "  Read 1 with adapter:                   1,200 (97.2%)", "  Read 2 with adapter:                   1,100 (89.1%)",
             "Pairs written (passing filters):         1,234 (100.0%)", "", "Total basepairs processed:       308,500 bp", "  Read 1:       154,250 bp", "  Read 2:       154,250 bp",
             "Total written (filtered):        290,000 bp (94.0%)")
  equal(unlist(read_cutadapt(write("c", pairs))), c(reads = 1234, site_1 = 1200, site_2 = 1100, bases = 308500, bases_kept = 290000))
  single <- c("Total reads processed:                   1,234", "Reads with adapters:                     1,200 (97.2%)", "Reads written (passing filters):         1,234 (100.0%)", "",
              "Total basepairs processed:       154,250 bp", "Total written (filtered):        145,000 bp (94.0%)")
  equal(unlist(read_cutadapt(write("c", single))), c(reads = 1234, site_1 = 1200, site_2 = NA, bases = 154250, bases_kept = 145000))
})

test("the log of PEAR, with the lines that GBS-SNP-CROP adds", {
  part <- function(sample, numbers) {
    c(paste0("###Analyzing paired ", sample, ".R1.fq.gz and ", sample, ".R2.fq.gz files"), " PEAR v0.9.11 [Nov 5, 2017]", "Assembled reads: [ 12%] ", paste0("Assembled reads ...................: ", numbers[[1]], " / 7,785 (9.762%)"),
      paste0("Discarded reads ...................: ", numbers[[2]], " / 7,785 (0.000%)"), "Not assembled reads ...............: 7,025 / 7,785 (90.238%)", "Assembled reads file...............: x.assembled.fastq",
      "", "### Manually stitching together unassembled reads results:", paste("Total number of stitched read pairs =", numbers[[3]]), paste("Total number of unstitchable read pairs =", numbers[[4]]),
      "Percent of unassembled read pairs that were unstitchable = 51.2313167259787", "")
  }
  found <- read_pear(write("p", c("", part("trout_1", c("1,760", "5", "3426", "3599")), part("char.2", c("0", "0", "10", "20")))))
  equal(found$sample, c("trout_1", "char.2"))
  equal(list(found$merged, found$discarded, found$stitched, found$lost), list(c(1760, 0), c(5, 0), c(3426, 10), c(3599, 20)))
})

test("what samtools has counted", {
  old <- c("20 + 0 in total (QC-passed reads + QC-failed reads)", "4 + 0 secondary", "2 + 0 supplementary", "0 + 0 duplicates", "15 + 0 mapped (75.00% : N/A)", "14 + 0 paired in sequencing", "8 + 0 properly paired (57.14% : N/A)")
  equal(unlist(count_reads(write("f", old))), c(reads = 14, mapped = 9, proper = 8))
  # A newer version has lines for the primary alignments too
  new <- append(append(old, "14 + 0 primary", after = 1), "9 + 0 primary mapped (64.29% : N/A)", after = 6)
  equal(unlist(count_reads(write("f", new))), c(reads = 14, mapped = 9, proper = 8))
})

test("reads of all samples on all loci", {
  ctx$samples <- sheet()
  # read_coverage() looks for its files below the project's folder
  for (sample in c("trout_1", "char")) {
    file <- p("results", "align", "bwa", "mock", paste0(sample, ".coverage.tsv"))
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    writeLines(if (sample == "char") c("c1\t100\t5\t0", "c2\t90\t0\t0", "*\t0\t0\t7") else c("c1\t100\t1\t0", "c2\t90\t3\t2", "*\t0\t0\t9"), file)
  }
  found <- read_coverage("mock")
  equal(found$reads, matrix(c(1, 3, 5, 0), 2, dimnames = list(c("c1", "c2"), c("trout_1", "char"))))
  equal(found$length, c(100, 90))
})

test("output of uniq -c, and loci of StringTie", {
  equal(read_counted(c("     12 GAATTC", "      3 GCATGC+GAATTC", "    190 2064")), data.frame(n = c(12, 3, 190), value = c("GAATTC", "GCATGC+GAATTC", "2064")))
  gtf <- c("chr1\tStringTie\ttranscript\t101\t300\t1000\t.\t.\tgene_id \"a\"; transcript_id \"a.1\";", "chr1\tStringTie\texon\t101\t300\t1000\t.\t.\tgene_id \"a\";")
  equal(as.list(read_gtf_loci(write("g.gtf", gtf))), list(sequence = "chr1", start = 101, end = 300))
  equal(nrow(read_gtf_loci("nowhere.gtf")), 0L)
})

test("how equally the reads are spread", {
  equal(gini(c(5, 5, 5, 5)), 0)
  # One of four loci has everything: (n - 1) / n
  equal(gini(c(0, 0, 0, 12)), 0.75)
  equal(gini(c(0, 0)), NA_real_)
  equal(as.list(lorenz(c(6, 1, 3))), list(loci_pct = c(0, 100 / 3, 200 / 3, 100), reads_pct = c(0, 10, 40, 100)))
})

VCF <- c("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttrout.1\tchar", "c1\t10\t.\tA\tG\t.\tPASS\tAC=1\tGT:AD\t1/0:5,6\t./.:1,0", "c2\t7\t.\tC\tT\t.\tPASS\tAC=2\tGT:AD\t0/0:9,0\t1|1:8,0")

test("a VCF file", {
  ctx$samples <- sheet()
  found <- read_vcf(write("a.vcf", VCF))
  equal(as.list(found$sites), list(sequence = c("c1", "c2"), position = c(10, 7), ref = c("A", "C"), alt = c("G", "T")))
  equal(found$genotypes, matrix(c(1, 0, NA, 2), 2, dimnames = list(NULL, c("trout_1", "char"))))
  equal(dim(read_vcf(write("b.vcf", VCF[1:2]))$genotypes), c(0L, 2L))
})

# Five samples at four sites: the first two samples are the same, and the third is the opposite of them
GENOTYPES <- matrix(c(0, 2, 0, 1, 0, 2, 0, 1, 2, 0, 2, 1, 0, NA, 1, 1, 2, 0, NA, 1), 4, dimnames = list(NULL, c("a", "b", "c", "d", "e")))

test("numbers of the sites", {
  found <- site_stats(GENOTYPES)
  equal(found$called, c(5, 4, 4, 5))
  equal(found$missing_pct, c(0, 20, 20, 0))
  equal(found$frequency, c(0.4, 0.5, 0.375, 0.5))
  equal(found$heterozygous_pct, c(0, 0, 25, 100))
  equal(site_stats(GENOTYPES[2, "d", drop = FALSE])$frequency, NA_real_)
})

test("shared alleles", {
  found <- identity_by_state(GENOTYPES)
  equal(found["a", "b"], 1)
  equal(found["a", "c"], 0.25)
  # Without the site where d has no genotype: 1, 0.5 and 1
  equal(found["a", "d"], 2.5 / 3)
  equal(found, t(found))
})

test("principal components", {
  found <- genotype_pca(GENOTYPES)
  # The last site has no difference
  equal(found$sites, 3L)
  equal(found$samples$sample, c("a", "b", "c", "d", "e"))
  equal(found$samples$PC1[[1]], found$samples$PC1[[2]])
  equal(sign(found$samples$PC1[[1]]) != sign(found$samples$PC1[[3]]), TRUE)
  equal(found$explained_pct[[1]] > 80, TRUE)
  equal(genotype_pca(GENOTYPES[4, , drop = FALSE]), NULL)
})

test("sites that separate cases from controls", {
  # Cases a and b, controls c and e. The third site fits only as a missing genotype counts as fitting, and the last one not at all
  found <- separating_sites(GENOTYPES, c("a", "b"), c("c", "e"), 0, 0)
  equal(as.list(found), list(row = 1:3, in_cases = c("reference", "alternative", "reference"), wrong_cases = c(0, 0, 0), wrong_controls = c(0, 0, 0), missing = c(0, 0, 1)))
  # d is neither like the cases at site 3, nor does it have a genotype at site 2
  equal(separating_sites(GENOTYPES, c("a", "d"), c("c", "e"), 0, 0)$row, 1:2)
  equal(separating_sites(GENOTYPES, c("a", "d"), c("c", "e"), 1, 0)$wrong_cases, c(0, 0, 1))
})
