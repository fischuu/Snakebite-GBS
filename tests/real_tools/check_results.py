#!/usr/bin/env python3
"""Compare the results of a project from make_data.py with what was planted there.

Usage: check_results.py <project>. Each comparison is skipped if its module hasn't run. Only the Python standard library is used.
"""
import csv
import pathlib
import sys

READ = 125  # As in make_data.py
failures, done = [], 0


def check(name, good, found):
    global done
    done += 1
    print(("ok   " if good else "FAIL ") + f"{name}: {found}")
    if not good:
        failures.append(name)


def rows(path):
    with open(path) as lines:
        return list(csv.DictReader(lines, delimiter="\t"))


def fasta(path):
    sequences, name = {}, None
    with open(path) as lines:
        for line in lines:
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = []
            else:
                sequences[name].append(line.strip())
    return {name: "".join(parts) for name, parts in sequences.items()}


def vcf(path):
    """(sequence, position) -> the two alleles, and the genotype of each sample as a pair of bases, or None"""
    found = {}
    with open(path) as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            alleles = [fields[3]] + fields[4].split(",")
            genotypes = []
            for field in fields[9:]:
                parts = field.split(":")[0].replace("|", "/").split("/")
                genotypes.append(None if "." in parts else tuple(sorted(alleles[int(part)] for part in parts)))
            found[fields[0], int(fields[1])] = (set(alleles), genotypes)
    return found


def compare(name, found, truth, recall, precision, concordance):
    """Compare calls with the planted variants

    GBS-SNP-CROP looks for positions where one sample has two bases, so it can't find variants without a heterozygous sample. This is
    in "Known problems" of docs/10-Troubleshooting.md. They are counted separately, and don't make this test fail.
    """
    visible = {place for place, (_, genotypes) in truth.items() if any(one != two for one, two in genotypes)}
    hits = visible & set(found)
    hidden = set(truth) - visible
    print(f"     {name}, variants without a heterozygous sample: {len(hidden & set(found))} of {len(hidden)} found (a known problem)")
    check(f"{name}, planted variants that were found", len(hits) >= recall * len(visible), f"{len(hits)} of {len(visible)}")
    check(f"{name}, calls that were planted", len(set(found) & set(truth)) >= precision * len(found), f"{len(set(found) & set(truth))} of {len(found)}")
    pairs = [(mine, real) for place in hits for mine, real in zip(found[place][1], truth[place][1]) if mine is not None]
    same = sum(mine == real for mine, real in pairs)
    check(f"{name}, genotypes that are right", pairs and same >= concordance * len(pairs), f"{same} of {len(pairs)}")


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = pathlib.Path(sys.argv[1])
    results = root / "results"
    loci = rows(root / "truth/loci.tsv")
    good = [locus for locus in loci if locus["kind"] == "good"]
    truth, every = {}, {}
    planted = rows(root / "truth/variants.tsv")
    samples = list(planted[0])[4:]
    for row in planted:
        genotypes = [tuple(sorted(row["alt"] if copy < int(row[sample]) else row["ref"] for copy in (0, 1))) for sample in samples]
        every[row["chromosome"], int(row["position"])] = ({row["ref"], row["alt"]}, genotypes)
    if not any(row["reverse_filename"] for row in rows(root / "config/samples.tsv")):
        # Single-end reads only see the first bases of a fragment, from the end with the site of the first enzyme
        seen = [(locus["chromosome"], int(locus["start"]), int(locus["end"]), locus["strand"]) for locus in loci]
        everything = len(planted)
        planted = [row for row in planted if any(
            chromosome == row["chromosome"] and start <= int(row["position"]) <= end
            and (int(row["position"]) - start if strand == "+" else end - int(row["position"])) <= READ
            for chromosome, start, end, strand in seen)]
        print(f"     single-end reads: {len(planted)} of {everything} planted variants are within the reads, and only these count")
    for row in planted:
        truth[row["chromosome"], int(row["position"])] = every[row["chromosome"], int(row["position"])]

    table = results / "reference/digest/fragments.tsv"
    if table.exists():
        chosen = sum(row["selected"] == "yes" for row in rows(table))
        check("fragments of the right size", chosen == len(good), f"{chosen} of {len(good)}")
        found = {row["kind"] for row in rows(table)}
        check("kinds of fragments", found == {"AB", "BA", "AA", "BB", "end"}, ", ".join(sorted(found)))

    mock = results / "mock/refine/mock_reference.fa"
    if mock.exists():
        sequences = fasta(mock)
        expected = [locus for locus in loci if locus["kind"] in ("good", "short")]
        check("loci of the mock reference", 0.95 * len(expected) <= len(sequences) <= 1.1 * len(expected), f"{len(sequences)}, with {len(expected)} planted ones")

    genome = results / "reference/genome/genome.fa"
    calls = results / "call/vcf/genome.filtered.vcf"
    if calls.exists():
        compare("genome", vcf(calls), truth, 0.9, 0.98, 0.97)

    calls, flanks = results / "call/vcf/mock.filtered.vcf", results / "call/flanks/mock.fa"
    if calls.exists() and genome.exists():
        # Look for the surrounding of each variant in the genome, without the base itself, which may be the other allele
        chromosomes, reference = fasta(genome), fasta(mock)
        complement = str.maketrans("ACGT", "TGCA")
        lifted, lost = {}, 0
        for (sequence, position), (alleles, genotypes) in vcf(calls).items():
            text, at = reference[sequence], position - 1
            place = None
            for left, right in ((20, 0), (0, 20)):
                piece = text[max(0, at - left):at] if left else text[at + 1:at + 1 + right]
                if len(piece) < 20 or place:
                    continue
                for name, chromosome in chromosomes.items():
                    hit = chromosome.find(piece)
                    if hit >= 0:
                        place = (name, hit + len(piece) + 1 if left else hit, False)
                        break
                    hit = chromosome.find(piece.translate(complement)[::-1])
                    if hit >= 0:
                        place = (name, hit if left else hit + len(piece) + 1, True)
                        break
            if place is None:
                lost += 1
                continue
            name, where, turned = place
            change = (lambda base: base.translate(complement)) if turned else (lambda base: base)
            lifted[name, where] = ({change(base) for base in alleles}, [None if pair is None else tuple(sorted(map(change, pair))) for pair in genotypes])
        check("mock reference, variants with a place in the genome", lost <= 0.05 * (lost + len(lifted)), f"{len(lifted)} of {lost + len(lifted)}")
        compare("mock reference", lifted, truth, 0.85, 0.95, 0.97)

    calls = results / "genotype/vcf/genotypes.vcf"
    if calls.exists():
        places, pairs = {}, []
        with open(root / "resources/old_variants.vcf") as lines:
            for line in lines:
                if not line.startswith("#"):
                    sequence, position, name = line.split("\t")[:3]
                    chromosome, where = name.split(":")
                    places[sequence, int(position)] = (chromosome, int(where))
        found = vcf(calls)
        # Single-end reads don't reach all of them, see above, and only the ones they reach count. A few more get a genotype from one to three
        # reads that ran into the adapter, as the module calls a genotype from a single read. They are shown, and don't count
        reachable = {place for place, where in places.items() if where in truth}
        check("genotype, existing variants with reads", len(set(found) & reachable) >= 0.95 * len(reachable), f"{len(set(found) & reachable)} of {len(reachable)}")
        for place in set(found) & reachable:
            pairs += [(mine, real) for mine, real in zip(found[place][1], every[places[place]][1]) if mine is not None]
        same = sum(mine == real for mine, real in pairs)
        check("genotype, genotypes that are right", pairs and same >= 0.95 * len(pairs), f"{same} of {len(pairs)}")
        beyond = [(mine, real) for place in (set(found) & set(places)) - reachable
                  for mine, real in zip(found[place][1], every[places[place]][1]) if mine is not None]
        if beyond:
            print(f"     genotype, beyond the reads: {len((set(found) & set(places)) - reachable)} variants, "
                  f"{sum(mine == real for mine, real in beyond)} of {len(beyond)} genotypes right (not counted)")

    table = results / "compare/similarity/similarity.tsv"
    if table.exists():
        values = {row["variable"]: row["value"] for row in rows(table)}
        check("compare, mock reference on the genome", float(values["fmtrs.mapping_rate"]) >= 98, values["fmtrs.mapping_rate"] + "%")
        # These two take the third and the fourth line of the list of flags, which isn't there if nothing has a second place in the genome.
        # This is in "Known problems" of docs/10-Troubleshooting.md
        missing = [key for key, value in values.items() if value == "NA" and not key.endswith(".secondary_alignments")]
        check("compare, a value for every number", not missing, ", ".join(missing) or "none is missing")

    if not done:
        sys.exit("Nothing has been made yet")
    sys.exit(f"{len(failures)} of {done} comparisons failed" if failures else None)


if __name__ == "__main__":
    main()
