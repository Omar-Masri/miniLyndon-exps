from pathlib import Path

# Threads used by each minimap2 and miniLyndon run. Change it here, or for one run only with
# snakemake ... --config threads=8   (at the end: what follows --config is read as settings)
OVERLAP_THREADS = int(config.get("threads", 4))

# Threads of each ccs job (HiFi reads): only speed, nothing measured. Snakemake lowers it to --cores
CCS_THREADS = int(config.get("ccs_threads", 12))


# Settings used on the original E. coli reads (Ecoli_K12_DH10B), run with each recursive size
ML_PRESETS = {
    "min7": "-k 7 -w 13 -a 0.9",
    "syn7": "-k 7 --sketch open_syncmers --smer 2 -a 0.9",
}

# For the simulated reads: miniLyndon's own presets (--preset), each with both sketches
ML_SKETCHES = {
    "minimizers": "",
    "syncmers": "--sketch open_syncmers --smer 2",
}


def ml_options(conf):
    """miniLyndon options for a configuration: "<ML_PRESETS key>|<recursive size>" or
    "<miniLyndon preset>|<ML_SKETCHES key>"
    """
    name, variant = conf.split("|", 1)
    if name in ML_PRESETS:
        return f"{ML_PRESETS[name]} --recursive_size {variant}"
    return f"--preset {name} {ML_SKETCHES[variant]}".strip()


MINIMAP_PRESETS = {
    "ONT": "-x ava-ont",
    "PB": "-x ava-pb",
}

# Reads simulated from a genome, a separate simulation for each coverage: perfect and HiFi with
# pbsim3 (+ ccs), ONT with Badread. For each type of reads: the miniLyndon preset and the minimap2
# preset made for it.
# Both by default; for only one: snakemake ... --config genomes=Ecoli_sim (at the end)
SIM_GENOMES = config.get("genomes", "Ecoli_sim,Celegans_UNSB01").split(",")
SIM_READ_TYPES = {
    "perfect": {"miniLyndon": "perfect", "minimap2": "PB"},  # pbsim3, without errors
    "ccs": {"miniLyndon": "hifi", "minimap2": "PB"},  # pbsim3 + ccs: PacBio HiFi
    "ont": {"miniLyndon": "ont", "minimap2": "ONT"},  # Badread: ONT R10.4.1
}
SIM_COVERAGES = [10, 25, 50]

SIM_DATASETS = [
    f"{genome}.{tp}.{cov}" for genome in SIM_GENOMES for tp in SIM_READ_TYPES for cov in SIM_COVERAGES
]

# The E. coli reads of the original experiments, run with each setting and recursive size
READ_DATASETS = expand(
    "Ecoli_K12_DH10B/{reads}", reads=["Ecoli10", "Ecoli25", "Ecoli50", "Ecoli100"]
)

PLAIN_READ_DATASETS = ["Ecoli10", "Ecoli25", "Ecoli50", "Ecoli100"] + SIM_DATASETS


def sim_targets(ds):
    """minimap2 and miniLyndon runs of a simulated dataset "<genome>.<type>.<coverage>"
    """
    genome, tp, _ = ds.split(".")
    tools = SIM_READ_TYPES[tp]
    return [f"Results/{genome}/{ds}/minimap2/{tools['minimap2']}/quast"] + [
        f"Results/{genome}/{ds}/miniLyndon/{tools['miniLyndon']}|{sk}/quast" for sk in ML_SKETCHES
    ]


TARGETS = (
    expand(
        "Results/{dataset}/minimap2/{tp}/quast",
        dataset=READ_DATASETS,
        tp=MINIMAP_PRESETS.keys(),
    )
    + expand(
        "Results/{dataset}/miniLyndon/{preset}|{recursive_size}/quast",
        dataset=READ_DATASETS,
        preset=ML_PRESETS.keys(),
        recursive_size=[25, 50, 100],
    )
    + [target for ds in SIM_DATASETS for target in sim_targets(ds)]
)

ALL_REPORTS = ["multiqc/all.html"] + expand(
    "multiqc/{dataset}/report.html",
    dataset=(
        ["Ecoli_K12_DH10B"]
        + READ_DATASETS
        + SIM_GENOMES
        + expand("{genome}/{genome}.{type}", genome=SIM_GENOMES, type=SIM_READ_TYPES)
        + [f"{ds.split('.')[0]}/{ds}" for ds in SIM_DATASETS]
    ),
)

rule run:
    input:
        TARGETS,


# The simulated datasets only: first their reads, then their overlaps and assemblies
rule sim_reads:
    input:
        [f"Reads/{ds}.fa" for ds in SIM_DATASETS],


rule sim:
    input:
        [target for ds in SIM_DATASETS for target in sim_targets(ds)],


rule multiqc_all:
    input:
        ALL_REPORTS,


rule read_stats_all:
    input:
        read_stats=expand("Reads/{dataset}-stats.csv", dataset=PLAIN_READ_DATASETS),
    output:
        all_stats="Reads/all-stats.csv",
    conda:
        "envs/csvkit.yml"
    shell:
        """csvstack --filenames {input.read_stats} > {output.all_stats}"""


rule read_stats:
    input:
        reads="Reads/{reads}.fa",
    output:
        stats="Reads/{reads}-stats.csv",
    shell:
        """
        python3 scripts/fastaq_stats.py < {input.reads} > {output.stats}
        """


rule multiqc:
    input:
        targets=TARGETS,
    output:
        html="multiqc/all.html",
    params:
        prefix=lambda wildcards, input, output: subpath(output.html, parent=True),
    conda:
        "envs/multiqc.yml"
    shell:
        """multiqc -o "{params.prefix}" -d  -s -i 'All datasets' -n all --force {input.targets:q}"""


rule multiqc_dataset:
    input:
        # only the runs of this workflow, not every old result left in Results/
        # (a name followed by / or ., so that Ecoli10 doesn't also take Ecoli100)
        targets=lambda wildcards: [
            t for t in TARGETS if t.startswith(tuple(f"Results/{wildcards.dataset}{c}" for c in "/."))
        ],
    output:
        html="multiqc/{dataset}/report.html",
    params:
        prefix=lambda wildcards, input, output: subpath(output.html, parent=True),
    conda:
        "envs/multiqc.yml"
    shell:
        """multiqc -o "{params.prefix}" -d  -s -i '{wildcards.dataset}' -n report --force {input.targets:q}"""


rule gunzip_ref_genome:
    input:
        "Genomes/{genome}.fa.gz",
    output:
        temp("Genomes/{genome}.fa"),
    shell:
        "gunzip -k {input}"


# A copy with another name: gunzip_ref_genome treats the unpacked genome as temporary, so it
# must never be used on Ecoli_K12_DH10B.fa, which is the original
rule copy_ecoli_genome:
    input:
        "Genomes/Ecoli_K12_DH10B.fa",
    output:
        "Genomes/Ecoli_sim.fa.gz",
    shell:
        "gzip -c {input} > {output}"


rule download_celegans_genome:
    output:
        genome="Genomes/Celegans_UNSB01.fa.gz",
    params:
        url="https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/uns/UNSB01.fasta.gz",
    log:
        "Genomes/Celegans_UNSB01.wget.log",
    shell:
        # retries if the connection drops; gzip -t fails on a truncated download
        """
        curl -fSL --retry 10 --retry-delay 30 --retry-all-errors -C - \
            -o {output.genome} {params.url} 2> {log} &&
        gzip -t {output.genome} 2>> {log}
        """


rule simulate_reads:
    input:
        genome="Genomes/{genome}.fa.gz",
    output:
        prefix=directory("Reads/{genome}/depth_{depth}"),
        # only needed to make the HiFi (bam) and perfect (maf) reads: deleted once both are made
        bam=temp("Reads/{genome}/depth_{depth}/reads.bam"),
        maf=temp("Reads/{genome}/depth_{depth}/reads.maf.gz"),
    log:
        pbsim="Reads/{genome}/depth_{depth}/pbsim.log",
        samtools="Reads/{genome}/depth_{depth}/samtools.log",
    params:
        seed=250323,
        lmean=20700,
        lsd=2500,
        passnum=20,
        prefix=lambda wildcards, output: output[0] + "/S",
    conda:
        "envs/simulation.yml"
    shell:
        """
        pbsim --strategy wgs --method qshmm --qshmm ${{CONDA_PREFIX}}/data/QSHMM-RSII.model --genome <( zcat -f {input.genome} ) --depth {wildcards.depth} --pass-num {params.passnum} --seed {params.seed} --length-mean {params.lmean} --length-sd {params.lsd} --prefix {params.prefix} 2> {log.pbsim};
        cat {params.prefix}_*.maf.gz > {output.maf};
        samtools cat -o {output.bam} {params.prefix}_*.bam 2> {log.samtools};
        rm -f {params.prefix}_*.maf.gz {params.prefix}_*.bam {params.prefix}_*.ref
        """


rule extract_perfect_reads:
    input:
        maf="Reads/{genome}/depth_{depth}/reads.maf.gz",
    output:
        reads="Reads/{genome}.perfect.{depth}.fa",
    shell:
        """
        zcat {input.maf} | awk -f scripts/maf2fa.awk > {output.reads}
        """


rule simulate_ccs_reads:
    input:
        bam="Reads/{genome}/depth_{depth}/reads.bam",
    output:
        reads="Reads/{genome}.ccs.{depth}.fq.gz",
    log:
        ccs="Reads/{genome}.ccs.{depth}.log",
    conda:
        "envs/simulation.yml"
    threads: CCS_THREADS
    shell:
        """
        ccs --all --log-level INFO -j {threads} {input.bam} {output.reads} 2> {log.ccs}
        """


rule simulate_ont_reads:
    input:
        genome="Genomes/{genome}.fa.gz",
    output:
        reads="Reads/{genome}.ont.{depth}.fq.gz",
    log:
        "Reads/{genome}.ont.{depth}.log",
    params:
        seed=250323,
        identity="98.5,99.5,1",  # mean, max, stdev of the read accuracy (%): R10.4.1 simplex
    conda:
        "envs/simulation.yml"
    shell:
        """
        badread simulate --reference {input.genome} --quantity {wildcards.depth}x --seed {params.seed} \
            --error_model nanopore2023 --qscore_model nanopore2023 --identity {params.identity} \
            2> {log} | gzip > {output.reads}
        """


rule unzstd:
    input:
        zst="Reads/{read}.fa.zst",
    output:
        fa="Reads/{read}.fa",
    shell:
        """
        unzstd --long=31 {input.zst}
        """


rule fq2fa:
    input:
        fq="Reads/{read}.fq.gz",
    output:
        fa="Reads/{read}.fa",
    shell:
        """
        zcat {input.fq} | awk '(NR % 4 == 1) {{ print }} (NR % 4 == 2) {{ print }}' | sed 's/^@/>/' > {output.fa}
        """


rule compile_miniLyndon:
    input:
        "miniLyndon/makefile",
        sorted(str(p) for p in Path("miniLyndon").glob("*/*.[ch]")),
    output:
        bin="miniLyndon/bin/minimizer_demo",
    conda:
        "envs/compilation-miniLyndon.yml"
    shell:
        """
        make -B -C ./miniLyndon/ -j {threads}
        """


rule miniLyndon:
    input:
        bin="miniLyndon/bin/minimizer_demo",
        fa="Reads/{read}.fa",
    output:
        paf="Results/{reference}/{read}/miniLyndon/{conf}.paf",
    log:
        "Results/{reference}/{read}/miniLyndon/{conf}.log",
    benchmark:
        "Results/{reference}/{read}/miniLyndon/{conf}.tsv"
    params:
        options=lambda wildcards: ml_options(wildcards.conf),
    threads: OVERLAP_THREADS
    shell:
        """
        {input.bin} -p -t {threads} {params.options} "{input.fa}" > "{output.paf}" 2> "{log}"
        """


rule minimap:
    input:
        "Reads/{read}.fa",
    output:
        paf="Results/{reference}/{read}/minimap2/{tp}.paf",
    log:
        "Results/{reference}/{read}/minimap2/{tp}.log",
    benchmark:
        "Results/{reference}/{read}/minimap2/{tp}.tsv"
    params:
        read_type=lambda wildcards: MINIMAP_PRESETS[wildcards.tp],
    threads: OVERLAP_THREADS
    conda:
        "envs/minimap2.yml"
    shell:
        """
        minimap2 {params.read_type} -t {threads} "{input}" "{input}" > "{output.paf}" 2> "{log}"
        """


rule miniasm:
    input:
        read="Reads/{read}.fa",
        paf="Results/{reference}/{read}/{tool}/{conf}.paf",
    output:
        gfa="Results/{reference}/{read}/{tool}/{conf}/miniasm_graph.gfa",
        fa="Results/{reference}/{read}/{tool}/{conf}/miniasm_asm.fa",
    log:
        "Results/{reference}/{read}/{tool}/{conf}/miniasm.log",
    threads: 1
    conda:
        "envs/miniasm.yml"
    shell:
        """
        miniasm -f "{input.read}" "{input.paf}" > "{output.gfa}" 2> "{log}" &&
        awk '/^S/{{print \">\" $2 \"\\n\" $3}}' "{output.gfa}" | fold > "{output.fa}"
        """


rule quast:
    input:
        genome="Genomes/{reference}.fa",
        fa="Results/{reference}/{read}/{tool}/{conf}/miniasm_asm.fa",
    output:
        folder=directory("Results/{reference}/{read}/{tool}/{conf}/quast"),
    log:
        "Results/{reference}/{read}/{tool}/{conf}/quast.log",
    threads: 1
    conda:
        "envs/quast.yml"
    shell:
        """
        quast --threads {threads} "{input.fa}" -r "{input.genome}" -o "{output.folder}" &> "{log}"
        """


# rule clean:
#     shell:
#         """
#         rm -f -r Results
#         rm -f -r ./miniasm/*
#         """
#
#
# snakemake --sdm conda --cores 8
# snakemake --sdm conda --cores 8 -f multiqc
