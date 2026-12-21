#!/usr/bin/env python3
"""Make a project with simulated ddRAD reads, where every locus and every variant is known.

Usage: make_data.py <new folder>. Only the Python standard library is used.

The genome has two chromosomes and three scaffolds, about 700 kb in all. 240 fragments lie between a site of EcoRI and one of SphI and
have a length of the size selection. Others are too long, too short, or have the same site at both ends, and the sequence between
them has no site at all. So the digestion has to find exactly the planted fragments.

Eight samples come with planted features:

  case01-case04, ctrl01-ctrl04   two groups with different frequencies, and 6 SNPs that differ in all animals of the two
  case01                         two libraries
  ctrl04                         only a third of the reads, and not used for the mock reference

Some short fragments got into the library, so that PEAR has pairs to merge, and 2% of the fragments are so short that the reads run
into the adapter. truth/ has what the pipeline should find, and resources/old_* are a mock reference and variants as from an earlier
project, for the module genotype.
"""
import gzip
import pathlib
import random
import sys

SITES = ("GAATTC", "GCATGC")
ADAPTER = "CTGTCTCTTATACACATCT"
READ = 125
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SAMPLES = [f"{group}{number:02d}" for group in ("case", "ctrl") for number in range(1, 5)]
DEPTH = {sample: 30 for sample in SAMPLES} | {"ctrl04": 10}
random.seed(20261220)


def reverse(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def dna(length, left="", right=""):
    """Random sequence without a site, also not across its borders with the sequence on both sides"""
    while True:
        sequence = "".join(random.choices("ACGT", weights=(29, 21, 21, 29), k=length))
        joined = left[-5:] + sequence + right[:5]
        if not any(site in joined for site in SITES):
            return sequence


def make_genome():
    """The chromosomes, and the place of each fragment as (chromosome, start, end, kind, strand). The ends include the sites"""
    kinds = ["good"] * 240 + ["short"] * 25 + ["long"] * 40 + ["same"] * 40
    random.shuffle(kinds)
    parts = {"chr1": kinds[:170], "chr2": kinds[170:320], "scaffold1": kinds[320:330], "scaffold2": kinds[330:338], "scaffold3": kinds[338:]}
    genome, loci = {}, []
    for name, chosen in parts.items():
        pieces, position = [], 0

        def add(text):
            nonlocal position
            pieces.append(text)
            position += len(text)

        for kind in chosen:
            first, second = SITES if random.random() < 0.5 else SITES[::-1]
            if kind == "same":
                second = first
            length = random.randint(*{"good": (300, 550), "short": (150, 220), "long": (800, 1500), "same": (300, 550)}[kind])
            # Between two fragments there is always a long piece with the same site at both ends or a length that isn't selected
            add(dna(1200, pieces[-1] if pieces else "", first))
            start = position
            add(first + dna(length - 12, first, second) + second)
            loci.append((name, start, position, kind, "+" if first == SITES[0] else "-"))
        add(dna(1500, pieces[-1]))
        genome[name] = "".join(pieces)
    return genome, loci


def make_variants(genome, loci):
    """SNPs in the parts of the fragments that the reads cover, with a genotype (0, 1 or 2 alternative alleles) for each sample"""
    variants, fixed = [], 6
    for name, start, end, kind, _ in loci:
        if kind not in ("good", "short"):
            continue
        for place in random.sample(range(2), random.choice((0, 1, 1, 2))):
            # Away from the ends of the reads, where too few of them are left after trimming
            position = start + random.randint(15, 70) if place == 0 else end - random.randint(16, 71)
            reference = genome[name][position]
            alternative = random.choice([base for base in "ACGT" if base != reference])
            if any(site in genome[name][position - 5:position] + alternative + genome[name][position + 1:position + 6] for site in SITES):
                continue
            if fixed and kind == "good" and name == "chr1":
                fixed -= 1
                genotypes = {sample: 2 if sample.startswith("case") else 0 for sample in SAMPLES}
            else:
                frequency = {"case": random.uniform(0.15, 0.85), "ctrl": random.uniform(0.15, 0.85)}
                genotypes = {sample: sum(random.random() < frequency[sample[:4]] for _ in range(2)) for sample in SAMPLES}
            if any(genotypes.values()):
                variants.append((name, position, reference, alternative, genotypes))
    return sorted(variants)


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        # Without the time, so that the same data always give the same file
        path.write_bytes(gzip.compress(text.encode(), 6, mtime=0))
    else:
        path.write_text(text)


def with_errors(sequence):
    """A read with its qualities. The last bases are worse than the others, and have more errors"""
    bases, qualities = [], []
    for place, base in enumerate(sequence):
        poor = random.random() < (0.002 if place < 100 else 0.02)
        bases.append(random.choice("ACGT") if poor else base)
        qualities.append("+" if poor and random.random() < 0.8 else "I" if place < 100 else "?")
    return "".join(bases), "".join(qualities)


def read_pair(fragment):
    """Both reads of a fragment. The enzymes leave AATTC and CATGC at the ends, and a short fragment runs into the adapter"""
    inner = fragment[1:-1] if fragment.startswith(SITES[0]) else fragment
    return [(piece + ADAPTER + dna(READ))[:READ] for piece in (inner[:READ], reverse(inner)[:READ])]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = pathlib.Path(sys.argv[1])
    genome, loci = make_genome()
    variants = make_variants(genome, loci)

    folded = {name: "\n".join(sequence[i:i + 70] for i in range(0, len(sequence), 70)) for name, sequence in genome.items()}
    write(root / "resources/genome.fa.gz", "".join(f">{name} simulated\n{text}\n" for name, text in folded.items()))
    write(root / "truth/loci.tsv", "chromosome\tstart\tend\tkind\tstrand\n" + "".join("\t".join(map(str, locus)) + "\n" for locus in loci))
    write(root / "truth/variants.tsv", "\t".join(["chromosome", "position", "ref", "alt"] + SAMPLES) + "\n" + "".join(
        f"{name}\t{position + 1}\t{ref}\t{alt}\t" + "\t".join(str(genotypes[s]) for s in SAMPLES) + "\n"
        for name, position, ref, alt, genotypes in variants))

    # An earlier project: each good fragment as a cluster, and every second variant in these
    clusters, old, number = [], [], 0
    for name, start, end, kind, _ in loci:
        if kind != "good":
            continue
        number += 1
        clusters.append(f">Cluster{number}\n{genome[name][start:end]}\n")
        for i, (where, position, ref, alt, _) in enumerate(variants):
            if where == name and start <= position < end and i % 2 == 0:
                old.append(f"Cluster{number}\t{position - start + 1}\t{name}:{position + 1}\t{ref}\t{alt}\t.\tPASS\t.\n")
    write(root / "resources/old_mock_reference.fa", "".join(clusters))
    write(root / "resources/old_variants.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(old))

    rows, at = [], {}
    for variant in variants:
        at.setdefault(variant[0], []).append(variant)
    for sample in SAMPLES:
        libraries = ("L001", "L002") if sample == "case01" else ("L001",)
        files = {(library, end): [] for library in libraries for end in (1, 2)}
        serial = 0
        for name, start, end, kind, strand in loci:
            if kind not in ("good", "short"):
                continue
            # The two copies of the chromosome. Which copy has which allele doesn't matter here
            copies = []
            for copy in (0, 1):
                sequence = list(genome[name][start:end])
                for _, position, _, alt, genotypes in at.get(name, []):
                    if start <= position < end and genotypes[sample] > copy:
                        sequence[position - start] = alt
                copies.append("".join(sequence))
            for _ in range(max(0, round(random.gauss(DEPTH[sample], DEPTH[sample] ** 0.5)))):
                fragment = random.choice(copies)
                if random.random() < 0.02:
                    fragment = fragment[:random.randint(50, 110)]  # Broken DNA
                if strand == "-":
                    fragment = reverse(fragment)
                serial += 1
                for number, read in enumerate(read_pair(fragment), 1):
                    bases, qualities = with_errors(read)
                    files[libraries[serial % len(libraries)], number].append(f"@{sample}:{serial} {number}:N:0\n{bases}\n+\n{qualities}\n")
        for library in libraries:
            names = [f"reads/{sample}_{library}_R{number}.fastq.gz" for number in (1, 2)]
            for number, path in enumerate(names, 1):
                write(root / path, "".join(files[library, number]))
            rows.append([sample, library, *names, "NO" if sample == "ctrl04" else "YES",
                         "north" if int(sample[4:]) < 3 else "south", "case" if sample.startswith("case") else "control"])
    write(root / "config/samples.tsv", "sample_id\tlibrary_id\tforward_filename\treverse_filename\tuse_for_mock\tgroup\tcasecontrol\n" + "".join(
        "\t".join(row) + "\n" for row in rows))
    kinds = [kind for *_, kind, _ in loci]
    print(f"{sum(map(len, genome.values()))} bp, {kinds.count('good')} fragments of the right size, {len(variants)} variants, {len(rows)} libraries")


if __name__ == "__main__":
    main()
