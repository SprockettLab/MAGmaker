def assembler_mem(key):
    """Memory callable for a short-read assembler (megahit, spades).

    First attempt: the larger of mem_mb.<key>_min (default 16000) and
    mem_mb.<key>_per_mb (default 10) MB per MiB of input reads, capped at
    mem_mb.<key>. Each retry multiplies that by the attempt number, capped at
    mem_mb.<key>_max (default 700000, below a defq node's ~740 GB job limit).
    Before this the request had no attempt term, so the rule's retries reran a
    failed assembly at exactly the size that had just failed."""
    def _resolve(wildcards, input, attempt):
        mem = config["mem_mb"]
        floor = mem.get(key + "_min", 16000)
        first = min(mem[key], max(floor, int(input.size_mb * mem.get(key + "_per_mb", 10))))
        return min(mem.get(key + "_max", 700000), first * attempt)
    return _resolve


# SPAdes' assembly graph and contig paths. Both are moved out of the SPAdes
# output directory and marked temp(): rule assembly_graph_circularity consumes
# them and Snakemake removes them afterwards, so a run keeps a few kilobytes
# of circularity calls per assembly rather than a graph 1.5 to 3 times the
# size of the contigs FASTA.
#
# There is no longer a keep-or-not switch. The earlier version kept the graph
# behind params.metaspades.keep_assembly_graph, which meant choosing between
# an expensive artefact and no evidence at all; extracting the calls and
# dropping the graph makes the choice unnecessary.
SPADES_GRAPH = 'assembly_graph_with_scaffolds.gfa'
SPADES_PATHS = 'contigs.paths'


def spades_assemblies(template):
    """in : a path template with {assembler} and {sample}
       out: one path per SPAdes assembly the run builds

    Only SPAdes writes the GFA and contigs.paths this reads, so flye and
    myloasm assemblies are not included; flye writes its own graph in its own
    form and already reports circularity per contig.
    """
    out = []
    for assembler in (config.get('assemblers') or []):
        if 'metaspades' not in assembler:
            continue
        # samples_for_assembler, not every sample: metaSPAdes cannot run on a
        # single-end sample and asking for its graph would request an
        # assembly that is never built.
        out += [template.format(assembler=assembler, sample=s)
                for s in samples_for_assembler(assembler)]
    for assembler in (config.get('hybrid_assemblers') or []):
        if 'metaspades' not in assembler:
            continue
        out += [template.format(assembler=assembler, sample=s)
                for s in long_read_samples]
    return out


rule metaspades:
    """

    Performs a metagenomic assembly on a sample using MetaSPAdes.

    Keeps SPAdes' assembly graph when params.metaspades.keep_assembly_graph is
    set: it is the only direct evidence of circularity a short-read assembly
    can give, and deleting the SPAdes output directory used to take it away.

    """
    input:
        fastq1=rules.host_filter.output.nonhost_R1,
        fastq2=rules.host_filter.output.nonhost_R2
    output:
        contigs="output/assemble/metaspades/{sample}.contigs.fasta",
        # temp(): consumed by assembly_graph_circularity, then removed.
        graph=temp("output/assemble/metaspades/{sample}.assembly_graph.gfa"),
        paths=temp("output/assemble/metaspades/{sample}.contigs.paths")
    params:
        temp_dir=directory("output/{sample}_temp/"),
        extra=config['params']['metaspades']['extra'],
        spades_graph=SPADES_GRAPH,
        spades_paths=SPADES_PATHS
    conda:
        "../env/assemble.yaml"
    threads:
        config['threads']['spades']
    benchmark:
        "output/benchmarks/assemble/metaspades/{sample}_benchmark.txt"
    log:
        "output/logs/assemble/metaspades/{sample}.log"
    retries:
        config['retries'].get('metaspades', 2)
    resources:
        mem_mb=assembler_mem('spades'),
        runtime=runtime_escalate('metaspades', base_default=1440)
    shell:
        """
        rm -rf {params.temp_dir}
        mkdir -p {params.temp_dir}
        metaspades.py --threads {threads} \
          -o {params.temp_dir}/ \
          --memory $(({resources.mem_mb}/1024)) \
          --pe1-1 {input.fastq1} \
          --pe1-2 {input.fastq2} \
          {params.extra} \
          2> {log} 1>&2

        # move and rename the contigs file into a permanent directory
        mv {params.temp_dir}/contigs.fasta {output.contigs}

        # The graph and the contig paths move out before the temp directory
        # goes. Both are temp() outputs: assembly_graph_circularity reads them
        # and Snakemake then removes them, so the run keeps the calls and not
        # the graph. A missing one fails here rather than surfacing later as a
        # confusing DAG error.
        for f in {params.spades_graph} {params.spades_paths}; do
            if [ ! -s {params.temp_dir}/$f ]; then
                echo "SPAdes wrote no $f in {params.temp_dir}" >&2
                exit 1
            fi
        done
        mv {params.temp_dir}/{params.spades_graph} {output.graph}
        mv {params.temp_dir}/{params.spades_paths} {output.paths}
        rm -rf {params.temp_dir}
        """

rule metaspades_hybrid:
    """

    Hybrid assembly: metaSPAdes with the sample's own long reads.

    The short reads are the assembly backbone and the long reads resolve
    repeats and close gaps inside that graph. This is the OPPOSITE
    arrangement to the flye and myloasm rules in long_reads.smk, where the
    contigs are built from the long reads and short reads only correct base
    errors afterwards.

    The difference matters because the two fail in opposite directions.
    Long-read assembly needs roughly 20-30x long-read depth; below that it
    returns fragments. Hybrid needs none, because the assembly stands on the
    short reads either way, so a sample with very little long-read data has
    this as its only route to using it. WF18's v2265 has 4,269 long reads,
    14.9 Mb, which cannot support flye at all.

    Reachable only for samples with Platform ont rows: the input below is the
    host-filtered long-read FASTQ, which exists for no other sample. Snakemake
    would refuse to build it for a short-read-only sample, and the target
    expansion in Snakefile.smk never asks it to.

    Output goes to its own assembler directory, so the hybrid and
    short-read-only assemblies of one sample both survive and the catalog can
    choose between them. A flag on rule metaspades would overwrite one with
    the other.

    The output is a draft. Sequence that metaSPAdes builds across gaps and
    repeats with the long reads carries their errors: in WF18_Sprockett_2026,
    hybrid MAG sequence absent from the matching metaSPAdes MAG differed from
    both polished Flye and polished myloasm at about 230 substitutions and 8
    indels per 100 kb, against about 13 and 0.7 in sequence the two share.
    The draft therefore goes through the same short-read polishing and DNA
    Control Strand removal as the flye and myloasm drafts (long_reads.smk),
    which write {sample}.contigs.fasta in this directory.

    """
    input:
        fastq1=rules.host_filter.output.nonhost_R1,
        fastq2=rules.host_filter.output.nonhost_R2,
        long_reads="output/qc/host_filter_ont/nonhost/{sample}.ont.fastq.gz"
    output:
        draft="output/assemble/metaspades_hybrid/{sample}.draft.fasta",
        graph=temp("output/assemble/metaspades_hybrid/"
                   "{sample}.assembly_graph.gfa"),
        paths=temp("output/assemble/metaspades_hybrid/"
                   "{sample}.contigs.paths")
    params:
        temp_dir=directory("output/{sample}_hybrid_temp/"),
        extra=config['params']['metaspades']['extra'],
        spades_graph=SPADES_GRAPH,
        spades_paths=SPADES_PATHS
    conda:
        "../env/assemble.yaml"
    threads:
        config['threads']['spades']
    benchmark:
        "output/benchmarks/assemble/metaspades_hybrid/{sample}_benchmark.txt"
    log:
        "output/logs/assemble/metaspades_hybrid/{sample}.log"
    retries:
        config['retries'].get('metaspades_hybrid',
                              config['retries'].get('metaspades', 2))
    resources:
        mem_mb=assembler_mem('metaspades_hybrid'),
        runtime=runtime_escalate('metaspades_hybrid', base_default=2160)
    shell:
        """
        rm -rf {params.temp_dir}
        mkdir -p {params.temp_dir}
        metaspades.py --threads {threads} \
          -o {params.temp_dir}/ \
          --memory $(({resources.mem_mb}/1024)) \
          --pe1-1 {input.fastq1} \
          --pe1-2 {input.fastq2} \
          --nanopore {input.long_reads} \
          {params.extra} \
          2> {log} 1>&2

        # move the contigs into a permanent directory as the draft; polishing
        # and lambda removal (long_reads.smk) make <sample>.contigs.fasta
        mv {params.temp_dir}/contigs.fasta {output.draft}

        # The graph and paths describe the DRAFT, before polishing. See the
        # metaspades rule for why they are extracted and then removed.
        for f in {params.spades_graph} {params.spades_paths}; do
            if [ ! -s {params.temp_dir}/$f ]; then
                echo "SPAdes wrote no $f in {params.temp_dir}" >&2
                exit 1
            fi
        done
        mv {params.temp_dir}/{params.spades_graph} {output.graph}
        mv {params.temp_dir}/{params.spades_paths} {output.paths}
        rm -rf {params.temp_dir}
        """

rule megahit:
    """

    Performs a metagenomic assembly on a sample using MEGAHIT.

    """
    input:
        reads=lambda wildcards: nonhost_reads(wildcards.sample)
    output:
        contigs="output/assemble/megahit/{sample}.contigs.fasta"
    params:
        temp_dir=directory("output/{sample}_temp/"),
        # MEGAHIT takes -1/-2 for paired input and -r for single-end.
        read_args=lambda wildcards, input: (
            "-1 {0} -2 {1}".format(*input.reads) if len(input.reads) == 2
            else "-r {0}".format(input.reads[0])
        )
    conda:
        "../env/assemble.yaml"
    threads:
        config['threads']['megahit']
    benchmark:
        "output/benchmarks/assemble/megahit/{sample}_benchmark.txt"
    log:
        "output/logs/assemble/megahit/{sample}.log"
    retries:
        config['retries'].get('megahit', 2)
    resources:
        mem_mb=assembler_mem('megahit'),
        runtime=megahit_runtime
    shell:
        """
        rm -rf {params.temp_dir}
        megahit -t {threads} \
          -o {params.temp_dir}/ \
          --memory $(({resources.mem_mb}*1024*1024)) \
          --keep-tmp-files \
          {params.read_args} \
          2> {log} 1>&2

        mv {params.temp_dir}/final.contigs.fa {output.contigs}
        rm -rf {params.temp_dir}
        """

# Fail at load, not at binning. A sample no configured assembler can handle
# is otherwise trimmed, host filtered and profiled, then quietly dropped
# before assembly: stage 1 reports success having produced no contigs for
# it, and the only complaint comes much later from generate_binning_config.
_unassemblable = [
    sample for sample in samples
    if not any(sample in set(samples_for_assembler(assembler))
               for assembler in config['assemblers'])
]
if _unassemblable:
    _fail(
        "no configured assembler can assemble: %s\n\n"
        "Configured assemblers: %s\n\n"
        "metaSPAdes cannot take a single-end-only library, so single-end\n"
        "samples need megahit:\n\n"
        "    assemblers:\n"
        "      - metaspades\n"
        "      - megahit\n\n"
        "Both may be listed. Paired-end samples are then assembled by both\n"
        "and single-end samples by megahit alone."
        % (", ".join(_unassemblable), ", ".join(config['assemblers']))
    )


def assembly_reports(template):
    """in : a path template with {assembler} and {sample}
       out: one path per assembler for each sample that assembler can run

    A plain assembler x sample cross product would request metaSPAdes
    contigs for single-end samples, which metaSPAdes cannot produce."""
    return [template.format(assembler=assembler, sample=sample)
            for assembler in config['assemblers']
            for sample in samples_for_assembler(assembler)]


def all_assembly_reports(template):
    """in : a path template with {assembler} and {sample}
       out: one path per assembly the run builds: short-read assemblers as in
            assembly_reports, plus flye/myloasm for long_read_assembly_samples
            and hybrid assemblers for long_read_samples (the same sets the
            long-read targets in the Snakefile expand over)

    QUAST and assembly_stats.tsv covered short-read assemblies only, so the
    long-read and hybrid assemblies had no contig count, length or N50
    anywhere in the run's output."""
    out = assembly_reports(template)
    out += [template.format(assembler=a, sample=s)
            for a in (config.get('long_read_assemblers') or [])
            for s in long_read_assembly_samples]
    out += [template.format(assembler=a, sample=s)
            for a in (config.get('hybrid_assemblers') or [])
            for s in long_read_samples]
    return out


rule assembly_graph_circularity:
    """
    Calls which contigs of a SPAdes assembly are circular, from the assembly
    graph, and lets the graph be deleted.

    The graph is the only direct evidence of circularity a short-read assembly
    gives: a circular element is a path that returns to where it started.
    Without it, circularity rests on a terminal-repeat call, which is a
    signature rather than proof.

    GFA segment names and contig names do not overlap at all, so contigs.paths
    is the required bridge. Measured on metaSPAdes 4.3.0: 543,569 contigs
    named NODE_n_length_..._cov_..., 560,661 segments named as bare edge IDs,
    zero names in common.

    For a hybrid assembly the graph describes the DRAFT, before polishing, so
    the draft is what the contigs are read from.
    """
    input:
        graph="output/assemble/{assembler}/{sample}.assembly_graph.gfa",
        paths="output/assemble/{assembler}/{sample}.contigs.paths",
        contigs=lambda wildcards: (
            "output/assemble/{0}/{1}.draft.fasta".format(
                wildcards.assembler, wildcards.sample)
            if 'hybrid' in wildcards.assembler
            else "output/assemble/{0}/{1}.contigs.fasta".format(
                wildcards.assembler, wildcards.sample))
    output:
        tsv="output/assemble/{assembler}/{sample}.circularity.tsv",
        params_txt="output/assemble/{assembler}/"
                   "{sample}.circularity_params.txt"
    params:
        out_prefix="output/assemble/{assembler}/{sample}.circularity",
        script=os.path.join(workflow.basedir,
                            'resources/scripts/assembly_graph_circularity.py')
    wildcard_constraints:
        assembler=r"[A-Za-z0-9_]+",
        sample=r"[A-Za-z0-9_.\-]+"
    conda:
        "../env/assemble.yaml"
    log:
        "output/logs/assemble/assembly_graph_circularity/"
        "{assembler}/{sample}.log"
    retries:
        config['retries'].get('assembly_graph_circularity', 2)
    resources:
        mem_mb=mem_escalate('assembly_graph_circularity', base_default=16000),
        runtime=runtime_escalate('assembly_graph_circularity',
                                 base_default=120)
    shell:
        """
        export PATH="$CONDA_PREFIX/bin:$PATH"
        python3 {params.script} \
            --gfa {input.graph} \
            --paths {input.paths} \
            --contigs {input.contigs} \
            --assembler {wildcards.assembler} \
            --sample {wildcards.sample} \
            --out {params.out_prefix} > {log} 2>&1
        """


rule merge_assembly_circularity:
    """
    One circularity table for the whole run, one row per contig of every
    SPAdes assembly.

    Requesting this is what makes the per-assembly calls happen at all: the
    graph and contigs.paths are temp(), and a temp() output with no consumer
    in the DAG is removed as soon as it is produced. Rule all asks for this
    table, so every SPAdes assembly gets parsed before its graph goes.
    """
    input:
        lambda wildcards: spades_assemblies(
            "output/assemble/{assembler}/{sample}.circularity.tsv")
    output:
        "output/assemble/assembly_circularity.tsv"
    log:
        "output/logs/assemble/merge_assembly_circularity.log"
    run:
        header = None
        total = 0
        with open(output[0], 'w') as out, open(log[0], 'w') as logfh:
            for path in input:
                with open(path) as fh:
                    first = fh.readline().rstrip('\n')
                    if header is None:
                        header = first
                        out.write(header + '\n')
                    elif first != header:
                        raise ValueError(
                            '%s has a different header than the first table; '
                            'they cannot be concatenated' % path)
                    rows = 0
                    for line in fh:
                        if line.strip():
                            out.write(line)
                            rows += 1
                logfh.write('%s\t%d rows\n' % (path, rows))
                total += rows
            logfh.write('tables: %d, rows: %d\n' % (len(input), total))


rule quast:
    """
    Does an evaluation of assembly quality with Quast
    """
    input:
        # Its own assembler only. Expanding over every configured assembler
        # made the quast job for one assembler depend on all the others,
        # which cannot hold once an assembler skips some samples.
        lambda wildcards: expand("output/assemble/{assembler}/{sample}.contigs.fasta",
                                 assembler=wildcards.assembler,
                                 sample=wildcards.sample)
    output:
        report="output/assemble/{assembler}/quast/{sample}/report.txt",
    params:
        outdir=directory("output/assemble/{assembler}/quast/{sample}/")
    threads:
        1
    retries:
        config['retries'].get('quast', 2)
    resources:
        # Grows with each retry; see mem_mb.quast in config.yaml. The flat
        # 8 GB profile default gave every retry the same memory.
        mem_mb=mem_escalate('quast', base_default=16000),
    log:
        "output/logs/assemble/{assembler}/quast/{sample}.log"
    conda:
        "../env/quast.yaml"
    benchmark:
        "output/benchmarks/assemble/{assembler}/quast/{sample}_benchmark.txt"
    shell:
        # quast is a quality REPORT, not something that should gate the
        # pipeline -- the pre-existing `touch {output.report}` line only
        # makes sense as a fallback for a failed/incomplete quast run, but
        # under Snakemake's default `bash -euo pipefail` a non-zero
        # quast.py exit aborted the script before that line ever ran,
        # making the intended fallback dead code. Confirmed 2026-08-23:
        # 5 samples in Yassour_2018 failed quast simultaneously (same
        # exact second), taking the whole arm down with them despite this
        # rule clearly never being meant to be fatal.
        #
        # A failed quast run still does not stop the pipeline, but it is no
        # longer silent: report.txt then says QUAST failed and points at the
        # log, instead of being an empty file. Before 2026-11-12 the failure
        # left an empty report.txt; quast had been failing on every sample
        # (Python 3.13 has no distutils) and the only sign was MultiQC
        # finding no results. The log redirect was added earlier for the
        # same reason: `log:` was declared but nothing wrote to it.
        """
        if quast.py -o {params.outdir} -t {threads} {input} > {log} 2>&1; then
            [ -s {output.report} ] || echo "QUAST exited 0 but wrote no report; see {log}" > {output.report}
        else
            echo "QUAST failed for {wildcards.sample} ({wildcards.assembler}); see {log}" > {output.report}
            echo "QUAST failed; report.txt marks it" >> {log}
        fi
        """

rule multiqc_assemble:
    input:
        lambda wildcards: all_assembly_reports(
            "output/assemble/{assembler}/quast/{sample}/report.txt")
    output:
        "output/assemble/multiqc_assemble/multiqc.html"
    params:
        "--dirs " + config['params']['multiqc']  # Optional: extra parameters for multiqc.
    log:
        "output/logs/assemble/multiqc_assemble/multiqc_assemble.log"
    benchmark:
        "output/benchmarks/assemble/multiqc_assemble/multiqc_assemble_benchmark.txt"
    wrapper:
        "v3.1.0/bio/multiqc"

rule metaquast:
    """
    Does an evaluation of assembly quality with Quast
    """
    input:
        lambda wildcards: expand("output/assemble/{assembler}/{sample}.contigs.fasta",
                                 assembler=wildcards.assembler,
                                 sample=wildcards.sample)
    output:
        report="output/assemble/{assembler}/metaquast/{sample}/report.html"
    threads:
        config['threads']['metaquast']
    log:
        "output/logs/assemble/{assembler}/metaquast/{sample}.log"
    params:
        outdir=directory("output/assemble/{assembler}/metaquast/{sample}"),
        refs=config['params']['metaquast']['reference_dir'],
        extra=config['params']['metaquast']['extra']
    conda:
        "../env/quast.yaml"
    benchmark:
        "output/benchmarks/assemble/{assembler}/metaquast/{sample}_benchmark.txt"
    shell:
        """
        metaquast.py \
          -r {params.refs} \
          -o {params.outdir} \
          -t {threads} \
          {params.extra} \
          {input}
        """

rule merge_assembly_stats:
    """
    Merges per-sample QUAST report.tsv files into a single project-wide
    assembly stats table: one row per assembly the run builds (short-read,
    long-read and hybrid). quast_status is "ok" when QUAST wrote report.tsv;
    otherwise the row is kept, its statistics are empty, and quast_status
    carries report.txt's first line (QUAST failed, or wrote no report), so
    a failed sample is a visible row rather than a missing one.

    Requested by rule all since 2026-12-02; before that nothing asked for
    it and no run wrote it.
    """
    input:
        lambda wildcards: all_assembly_reports(
            "output/assemble/{assembler}/quast/{sample}/report.txt")
    output:
        "output/assemble/assembly_stats.tsv"
    log:
        "output/logs/assemble/merge_assembly_stats.log"
    run:
        import os
        import pandas as pd
        rows = []
        for report_txt in input:
            parts = report_txt.split('/')
            assembler = parts[2]
            sample = parts[4]
            report_tsv = report_txt.replace('report.txt', 'report.tsv')
            if os.path.exists(report_tsv):
                # dtype=str keeps QUAST's values as written: with a failed
                # row in the table, numeric columns would otherwise become
                # floats and print counts as "3.0".
                df = pd.read_csv(report_tsv, sep='\t', index_col=0, header=0, dtype=str)
                row = df.iloc[:, 0].to_dict()
                row['quast_status'] = 'ok'
            else:
                with open(report_txt) as fh:
                    first = fh.readline().strip()
                row = {'quast_status': first or 'no report.tsv and an empty report.txt'}
            row['sample'] = sample
            row['assembler'] = assembler
            rows.append(row)
        lead = ['sample', 'assembler', 'quast_status']
        merged = pd.DataFrame(rows, columns=None if rows else lead)
        cols = lead + [c for c in merged.columns if c not in lead]
        merged[cols].to_csv(output[0], sep='\t', index=False)
        n_bad = int((merged.quast_status != 'ok').sum())
        with open(log[0], 'w') as fh:
            fh.write(f"{len(merged)} assemblies; QUAST report.tsv for "
                     f"{len(merged) - n_bad}; without: {n_bad}\n")


rule multiqc_metaquast:
    input:
        lambda wildcards: assembly_reports(
            "output/assemble/{assembler}/metaquast/{sample}/report.html")
    output:
        "output/assemble/multiqc_metaquast/multiqc.html"
    params:
        "--dirs " + config['params']['multiqc']  # Optional: extra parameters for multiqc.
    log:
        "output/logs/assemble/multiqc_metaquast/multiqc_metaquast.log"
    benchmark:
        "output/benchmarks/assemble/multiqc_metaquast/multiqc_metaquast_benchmark.txt"
    wrapper:
        "v3.1.0/bio/multiqc"
