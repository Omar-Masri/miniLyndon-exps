# How to run

**Once**, to set everything up:

```sh
git submodule update --init                        # downloads miniLyndon
conda env create -p ./local-env -f environment.yml # installs snakemake
```

**Every time** you open a new terminal:

```sh
conda activate ./local-env
```

**Run** (snakemake installs the other tools by itself the first time):

```sh
snakemake -n                                       # only show what would run

# one small experiment

snakemake --sdm=conda --cores=4                    # everything
snakemake --sdm=conda --cores=4 multiqc_all        # reports, in multiqc/
```

**Simulated E. coli reads** (perfect, HiFi and ONT at 10, 25 and 50x), without C. elegans:

```sh
# 1. the reads: many cores, nothing is timed here
snakemake --sdm=conda --cores=16 Reads/Ecoli_sim.{perfect,ccs,ont}.{10,25,50}.fa

# 2. overlaps and assemblies: --cores equal to the threads of one run, for fair times
snakemake --sdm=conda --cores=4 --keep-going \
  Results/Ecoli_sim/Ecoli_sim.perfect.{10,25,50}/{minimap2/PB,miniLyndon/perfect"|"minimizers,miniLyndon/perfect"|"syncmers}/quast \
  Results/Ecoli_sim/Ecoli_sim.ccs.{10,25,50}/{minimap2/PB,miniLyndon/hifi"|"minimizers,miniLyndon/hifi"|"syncmers}/quast \
  Results/Ecoli_sim/Ecoli_sim.ont.{10,25,50}/{minimap2/ONT,miniLyndon/ont"|"minimizers,miniLyndon/ont"|"syncmers}/quast
```

**Error sweep** (how quality falls as the error rate rises, for substitutions, insertions and deletions,
on E. coli; small enough to run locally):

```sh
cd error_sweep
snakemake --sdm=conda --cores=16 --conda-prefix ../.snakemake/conda
```

Results in `error_sweep/results.tsv`, plots in `error_sweep/plots/`. `--conda-prefix` reuses the tools
already installed by the main workflow. Error types, rates, seeds and tools are set at the top of
`error_sweep/Snakefile`.

**Threads**: each minimap2 and miniLyndon run uses `OVERLAP_THREADS` (4) threads, set at the top of the
Snakefile. To change it for one run only, add `--config threads=8` at the **end** of the command (anything after it
is read as a setting), and use the same number for `--cores`
if you want fair times.

**Times and memory** are in the `.tsv` files: `Results/<genome>/<reads>/<tool>/<preset>.tsv`

**Update miniLyndon** after pushing changes to it:

```sh
git submodule update --remote miniLyndon
```
