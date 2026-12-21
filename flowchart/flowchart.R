# The flow diagram of Snakebite-GBS. Run from this folder: Rscript flowchart.R
library("DiagrammeR")
library("DiagrammeRsvg")
library("rsvg")

graph <- grViz("
  digraph snakebite_gbs {
    graph [layout = dot, rankdir = TB, fontname = Helvetica, nodesep = 0.3, ranksep = 0.4, labeljust = l]
    node [shape = box, style = 'rounded,filled', fillcolor = '#DCEAF7', fontname = Helvetica, fontsize = 11]
    edge [arrowhead = vee, color = '#555555']

    fastq [label = 'Reads\nFASTQ, paired or single-end', shape = folder, fillcolor = '#F2F2F2']
    genome [label = 'Reference genome\n(optional)', shape = folder, fillcolor = '#F2F2F2']
    earlier [label = 'Mock reference and variants\nof an earlier project (optional)', shape = folder, fillcolor = '#F2F2F2']

    subgraph cluster_reads {
      label = 'reads'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      fastqc [label = 'FastQC']
    }
    subgraph cluster_preprocess {
      label = 'preprocess'; labeljust = r; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      cutadapt [label = 'cutadapt\nrecognition sites']
      trimmomatic [label = 'Trimmomatic\nadapters, poor bases']
      join [label = 'One pair of files\nper sample']
      multiqc [label = 'MultiQC']
    }
    subgraph cluster_mock {
      label = 'mock'; labeljust = r; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      cluster_reads_ [label = 'PEAR, VSEARCH\nmerge and cluster the reads\nof some samples']
      refine [label = 'Keep clusters with enough\nreads in enough samples']
    }
    subgraph cluster_reference {
      label = 'reference'; style = 'rounded,dashed'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      digest [label = 'Cut the genome\nwith both enzymes', fillcolor = '#FFF2CC']
    }
    subgraph cluster_align {
      label = 'align'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      bwa_draft [label = 'BWA\nto the draft']
      bwa_mock [label = 'BWA\nto the mock reference']
      bwa_genome [label = 'BWA\nto the genome\nand its fragments', fillcolor = '#FFF2CC']
    }
    subgraph cluster_call {
      label = 'call'; style = 'rounded'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      call_mock [label = 'SAMtools, GBS-SNP-CROP\nvariants in the mock reference\nand its draft']
      call_genome [label = 'SAMtools, GBS-SNP-CROP\nvariants in the genome', fillcolor = '#FFF2CC']
    }
    subgraph cluster_compare {
      label = 'compare'; style = 'rounded,dashed'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      places [label = 'minimap2, BEDTools\nplaces of the clusters', fillcolor = '#FFF2CC']
      loci [label = 'StringTie, featureCounts\nloci with reads', fillcolor = '#FFF2CC']
      lifted [label = 'BWA\nplaces of the variants', fillcolor = '#FFF2CC']
    }
    subgraph cluster_genotype {
      label = 'genotype'; labeljust = r; style = 'rounded,dashed'; color = '#4A90C2'; fontname = 'Helvetica-Bold'; fontsize = 12
      bcftools [label = 'BWA, BCFtools\ngenotypes at the\nexisting variants', fillcolor = '#FFF2CC']
    }
    report [label = 'VCF files, and a report for each module (PDF)', fillcolor = '#D9EAD3']

    fastq -> fastqc
    fastq -> cutadapt
    cutadapt -> trimmomatic
    trimmomatic -> join
    fastqc -> multiqc
    join -> multiqc
    join -> cluster_reads_
    cluster_reads_ -> bwa_draft
    bwa_draft -> refine [constraint = false]
    cluster_reads_ -> refine
    refine -> bwa_mock
    genome -> digest
    digest -> bwa_genome
    join -> bwa_genome
    bwa_draft -> call_mock
    bwa_mock -> call_mock
    bwa_genome -> call_genome
    refine -> places
    digest -> places
    bwa_genome -> loci
    call_mock -> lifted
    earlier -> bcftools
    join -> bcftools
    call_mock -> report
    call_genome -> report
    places -> report
    loci -> report
    lifted -> report
    bcftools -> report
  }
")

svg <- export_svg(graph)
writeLines(svg, "flowchart.svg")
rsvg_png(charToRaw(svg), "flowchart.png", width = 2400)
