#!/usr/bin/env python3
"""
Scores the overlaps of a PAF file against the true positions of reads simulated with Badread.

    eval_overlaps.py <reads.fa> <overlaps.paf> <genome.fa> > scores.tsv

Badread writes where each read comes from in its header, for example
    >name NC_010473.1,-strand,2368308-2379465 length=11172 ...
The positions of - strand reads are counted on the reverse complement of the genome, so on the
forward strand that read covers (genome length - 2379465, genome length - 2368308).

Two reads truly overlap if their intervals on the genome intersect. Chimeric, junk and random reads
have no single position: they are left out of the truth, and their overlaps are not counted.
Reads that come from the end of the genome and from its start are not considered overlapping
(the genome is treated as linear).

Output: one header line and one line of values
    true_1kb   true overlaps of at least 1 kb
    recall_*   % of the true overlaps found: 1 kb or more, 1-3 kb, 3-8 kb, 8 kb or more
    reported   distinct pairs of reads in the PAF
    false      reported pairs that don't truly overlap
    precision  % of the reported pairs that truly overlap
"""

import re
import sys

POSITION = re.compile(r"(\S+),([+-])strand,(\d+)-(\d+)")
BINS = (("recall_1kb", 1000, None), ("recall_1_3kb", 1000, 3000),
        ("recall_3_8kb", 3000, 8000), ("recall_8kb", 8000, None))


def genome_lengths(path):
    lengths, name = {}, None
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            else:
                lengths[name] += len(line.strip())
    return lengths


def read_positions(path, lengths):
    positions, excluded = {}, set()
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            name = line[1:].split()[0]
            found = POSITION.findall(line)
            if len(found) != 1 or "chimera" in line:
                excluded.add(name)
                continue
            contig, strand, start, end = found[0][0], found[0][1], int(found[0][2]), int(found[0][3])
            if strand == "-":
                start, end = lengths[contig] - end, lengths[contig] - start
            positions[name] = (contig, start, end)
    return positions, excluded


def true_overlaps(positions):
    overlaps = {}
    reads = sorted((contig, start, end, name) for name, (contig, start, end) in positions.items())
    for i, (contig, start, end, name) in enumerate(reads):
        for contig2, start2, end2, name2 in reads[i + 1:]:
            if contig2 != contig or start2 >= end:
                break
            pair = (name, name2) if name < name2 else (name2, name)
            overlaps[pair] = min(end, end2) - start2
    return overlaps


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    reads, paf, genome = sys.argv[1:]

    positions, excluded = read_positions(reads, genome_lengths(genome))
    truth = true_overlaps(positions)

    reported = set()
    with open(paf) as f:
        for line in f:
            fields = line.split("\t", 6)
            q, t = fields[0], fields[5]
            if q == t or q in excluded or t in excluded:
                continue
            reported.add((q, t) if q < t else (t, q))

    found = reported & truth.keys()
    values = {"true_1kb": sum(1 for v in truth.values() if v >= 1000)}
    for column, low, high in BINS:
        pairs = [p for p, v in truth.items() if v >= low and (high is None or v < high)]
        values[column] = 100 * sum(p in found for p in pairs) / len(pairs) if pairs else float("nan")
    values["reported"] = len(reported)
    values["false"] = len(reported) - len(found)
    values["precision"] = 100 * len(found) / len(reported) if reported else float("nan")

    print("\t".join(values))
    print("\t".join(f"{v:.3f}" if isinstance(v, float) else str(v) for v in values.values()))


if __name__ == "__main__":
    main()
