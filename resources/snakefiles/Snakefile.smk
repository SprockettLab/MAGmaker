import pandas as pd
from os.path import join

configfile: "config.yaml"

# Loads the metadata table and defines metadata_table, samples, seqruns,
# reads, get_read() and seqruns_for(). Shared with Snakefile-bin so the
# two stages cannot disagree about the sample sheet.
include: "resources/snakefiles/common.smk"

# Sample and sequencing-run identifiers never contain a path separator, but
# Snakemake wildcards match across "/" unless they are constrained. Without
# this, output/qc/fastp/se/<sample>.<run>.fastp.json is matchable by fastp_pe
# by binding sample="se/<sample>", so the paired rule is selected for a
# single-end report and dies in its input function with a KeyError naming a
# sample that was never in the metadata. Constraining the two wildcards the
# se/ subdirectory can be absorbed into sends each report to its own rule.
wildcard_constraints:
    sample=r"[^/]+",
    seqrun=r"[^/]+"

include: "resources/snakefiles/qc.smk"
include: "resources/snakefiles/host_genome_counts.smk"
include: "resources/snakefiles/long_reads.smk"
include: "resources/snakefiles/assemble.smk"
include: "resources/snakefiles/prototype_selection.smk"
include: "resources/snakefiles/profile.smk"

def _flag(name):
    """A --config boolean, tolerant of True/true/1/yes as Snakemake may
    hand it over either parsed or as a bare string."""
    return str(config.get(name, "")).strip().lower() in ("true", "1", "yes")


# Read-level profiling is the most I/O-expensive part of the run for what
# it contributes: kraken2 loads a ~200 GB index for every sample, and an
# analysis that takes its taxonomy from GTDB-Tk on the MAGs never reads
# these profiles. profilers and biobakery already declare which tools run;
# the flags let a single run opt out without editing the config.
_profilers = [] if _flag('skip_kraken') else config.get('profilers', [])
_biobakery = [] if _flag('skip_metaphlan') else config.get('biobakery', [])

kraken_targets = (
    expand("output/profile/kraken2/{sample}.report.txt", sample=samples)
    if 'kraken2' in _profilers else []
)

# metaphlan was required unconditionally even though `biobakery` was
# already there to declare it, so removing it from the list had no effect.
metaphlan_targets = (
    ["output/profile/metaphlan/merged_abundance_table.txt"]
    if 'metaphlan' in _biobakery else []
)

# Long-read targets, for samples with Platform ont rows only; none otherwise.
# Hybrid assemblies are expanded over long_read_samples too, NOT over every
# sample: a sample with no ont rows has no long reads to give metaSPAdes, and
# falling back to short-reads-only would produce an assembly identical to the
# `metaspades` arm under a different name, which would silently corrupt any
# comparison between the two arms.
# flye and myloasm skip samples in long_read_assembler_exclude
# (long_read_assembly_samples); host removal and hybrid assembly do not.
long_read_targets = (
    expand("output/qc/host_filter_ont/{sample}.counts.tsv", sample=long_read_samples)
    + expand("output/assemble/{assembler}/{sample}.contigs.fasta",
             assembler=config.get("long_read_assemblers", []) or [],
             sample=long_read_assembly_samples)
    + expand("output/assemble/{assembler}/{sample}.contigs.fasta",
             assembler=config.get("hybrid_assemblers", []) or [], sample=long_read_samples)
)

rule all:
    input:
        *long_read_targets,
        "output/qc/multiqc/multiqc.html",
        "output/qc/host_filter/host_genome_counts.tsv",
        "output/assemble/multiqc_assemble/multiqc.html",
        "output/assemble/assembly_stats.tsv",
        # Asking for this is what makes the SPAdes assembly graphs be parsed
        # before they are deleted; see merge_assembly_circularity.
        "output/assemble/assembly_circularity.tsv",
        "output/prototype_selection/sourmash_plot",
        "output/prototype_selection/prototype_selection/selected_prototypes.yaml",
        *metaphlan_targets,
        *kraken_targets


disable_inner_retries()
