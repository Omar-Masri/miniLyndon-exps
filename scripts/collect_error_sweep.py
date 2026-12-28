#!/usr/bin/env python3
"""
Collects the results of the error sweep in one table.

    collect_error_sweep.py <Results folder> <run> ... > results.tsv

Each run is "<reads>/<tool>/<conf>", with reads named "<error type>-<rate>-<seed>" (rate in
hundredths of a percent). For each run it reads the overlap scores (<conf>.scores.tsv), the time
and memory (<conf>.tsv, from Snakemake's benchmark) and QUAST's report (<conf>/quast/report.tsv).
"""

import os
import sys

QUAST = {
    "contigs": "# contigs (>= 0 bp)",
    "NG50": "NG50",
    "NGA50": "NGA50",
    "genome_fraction": "Genome fraction (%)",
    "misassemblies": "# misassemblies",
}


def table(path):
    """The two lines of a one-row tsv as a dict"""
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        values = f.readline().rstrip("\n").split("\t")
    return dict(zip(header, values))


def quast(path):
    values = {}
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                key, _, value = line.rstrip("\n").partition("\t")
                values[key] = value
    # NGA50 and NG50 are "-" when the assembly covers less than half of the genome
    return {column: values.get(key, "-").replace("-", "0") if column.startswith("NG") else values.get(key, "")
            for column, key in QUAST.items()}


def main():
    root, runs = sys.argv[1], sys.argv[2:]
    rows = []
    for run in runs:
        reads, tool, conf = run.split("/")
        error_type, rate, seed = reads.split("-")
        base = os.path.join(root, run)
        row = {"error_type": error_type, "error_rate": int(rate) / 100, "seed": seed,
               "tool": tool if tool == "minimap2" else f"miniLyndon {conf}", "conf": conf}
        row.update(table(base + ".scores.tsv"))
        bench = table(base + ".tsv")
        row["time_s"], row["memory_mb"] = bench["s"], bench["max_rss"]
        row.update(quast(os.path.join(base, "quast", "report.tsv")))
        rows.append(row)

    columns = list(rows[0])
    print("\t".join(columns))
    for row in rows:
        print("\t".join(str(row[c]) for c in columns))


if __name__ == "__main__":
    main()
