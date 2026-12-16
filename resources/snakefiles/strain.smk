# Strain analysis track: stage the inputs of a cross-run analysis set.
#
# Scope note: this track is OPT-IN and CROSS-SAMPLE. Nothing here is reachable
# from Snakefile or Snakefile-bin, and run_magmaker.sh does not call it, so a
# strain analysis never starts as a side effect of running an arm. That is the
# same reasoning that keeps dRep and vOTU dereplication out of the per-sample
# pipeline (see the scope note in virus.smk): which runs belong in one strain
# analysis is a decision per analysis, not a property of an arm.
#
# This stage only stages. It links the reads and MAGs named by the strain
# table into one directory per set, and writes a manifest of what it linked.
# Dereplication, mapping and the per-position profiles build on this and are
# not here yet.

import os
import shutil
import sys

sys.path.insert(0, os.path.join(workflow.basedir, 'resources/scripts'))
import strain_table

strain_config = config.get('strain', {}) or {}
strain_table_fp = strain_config.get('table', '')
strain_outdir = strain_config.get('outdir', 'output/strain')
# Resolved at parse time, so a config that sets both mimag_quality and
# min_completeness fails before any job is submitted, and so every rule's
# params and body see the same numbers.
strain_filters = strain_table.resolve_filters(
    strain_config.get('mag_filters', {}) or {})

if not strain_table_fp:
    raise WorkflowError(
        "The strain track needs a table: pass --config strain=<table.tsv> or "
        "set strain.table in the config file. See docs/strain.md.")

strain_rows = strain_table.read_strain_table(strain_table_fp)
strain_sets = strain_table.sets_in(strain_rows)


# A Set name is one directory level, never a path. Without this, Snakemake's
# wildcards match across slashes: strain_set matched "WF18_Vervet_All/
# compare_batches" and made stage_strain_set's manifest.tsv ambiguous with
# another rule's, so the DAG would not build. Constraining the wildcards rules
# out that whole class of collision rather than renaming one output to dodge
# it. A genome name is also one level: it is a MAG file name and may contain
# dots, but never a slash.
wildcard_constraints:
    strain_set=r'[^/]+',
    genome=r'[^/]+',


def rows_for_set(name):
    """in : a Set name from the strain table; out: its rows"""
    return [r for r in strain_rows if r['Set'] == name]


rule stage_strain_set:
    """
    Links one set's host-filtered reads and selected MAGs into its own
    directory, and writes a manifest naming every source path.

    Reads are symlinked; MAG FASTAs are copied. A read file is streamed once,
    sequentially, so a symlink costs nothing and the reads are the hundreds of
    gigabytes not worth duplicating. MAG FASTAs are read repeatedly and
    concurrently by dRep's all-pairs comparisons, and doing that through
    symlinks onto network storage has silently stalled dRep in practice: CPU
    time flat while the wall clock climbs. Copying them removes it, and they
    are only a few GB. The manifest records each absolute source and whether
    it was linked or copied, so the set can be audited later even if a source
    run has moved.

    Validation that can fail: the rule refuses to finish if any source file is
    missing, naming every one of them rather than the first. A set staged from
    a half-finished run is the failure this prevents, because a missing read
    file would otherwise surface much later as a sample with no coverage.

    The table path and mag_filters are declared as params so that changing
    either re-stages the set. Read from a global instead, they would be
    invisible to Snakemake, and a set staged under one set of filters would
    silently be reused under another.

    reads/ and mags/ are emptied first, so what is staged is exactly what the
    current table and filters select. Without that, a MAG selected by an
    earlier, looser filter would stay behind and be dereplicated and mapped as
    though it had been chosen.
    """
    output:
        manifest = os.path.join(strain_outdir, '{strain_set}', 'manifest.tsv'),
        done = touch(os.path.join(strain_outdir, '{strain_set}', '.staged'))
    params:
        outdir = lambda wildcards: os.path.join(strain_outdir,
                                                wildcards.strain_set),
        table = lambda wildcards: os.path.abspath(strain_table_fp),
        filters = strain_filters
    log:
        os.path.join('output/logs/strain/stage_strain_set/{strain_set}.log')
    run:
        rows = rows_for_set(wildcards.strain_set)
        actions, stats = strain_table.plan_links(rows, params.outdir,
                                                 strain_filters)
        with open(log[0], 'w') as fh:
            fh.write('set: %s\n' % wildcards.strain_set)
            fh.write('table: %s\n' % os.path.abspath(strain_table_fp))
            fh.write('samples: %d\n' % stats['samples'])
            fh.write('read files: %d\n' % stats['read_files'])
            fh.write('MAGs considered: %d\n' % stats.get('mags_considered', 0))
            fh.write('MAGs staged: %d\n' % stats.get('mags_kept', 0))
            fh.write('MAGs filtered out: %d\n'
                     % stats.get('mags_filtered_out', 0))
            fh.write('mag_filters: %s\n'
                     % (strain_filters if strain_filters else 'none'))
            if stats['missing_files']:
                fh.write('MISSING SOURCE FILES (%d):\n'
                         % len(stats['missing_files']))
                for path in stats['missing_files']:
                    fh.write('  %s\n' % path)
        if stats['missing_files']:
            raise WorkflowError(
                'set %s: %d source file(s) do not exist, listed in %s. The '
                'first is %s' % (wildcards.strain_set,
                                 len(stats['missing_files']), log[0],
                                 stats['missing_files'][0]))
        # Clears only what this stage creates: symlinks, and the .fa copies
        # it writes into mags/. Anything else stops the stage and is named,
        # so a mistaken outdir cannot delete data that is not ours.
        for sub in ('reads', 'mags'):
            sub_dir = os.path.join(params.outdir, sub)
            if os.path.isdir(sub_dir):
                for entry in sorted(os.listdir(sub_dir)):
                    path = os.path.join(sub_dir, entry)
                    if os.path.islink(path):
                        os.remove(path)
                    elif sub == 'mags' and os.path.isfile(path) and \
                            entry.endswith('.fa'):
                        os.remove(path)
                    else:
                        raise WorkflowError(
                            'set %s: %s is not something this stage created '
                            '(a symlink, or a .fa under mags/). Move it aside '
                            'and re-run.' % (wildcards.strain_set, path))
            os.makedirs(sub_dir, exist_ok=True)
        for dest, source, how in actions:
            if how == 'copy':
                shutil.copyfile(source, dest)
            else:
                os.symlink(os.path.abspath(source), dest)
        strain_table.write_manifest(output.manifest, rows, actions, stats,
                                    strain_table_fp, strain_filters)


rule stage_strain_all:
    """Stages every set in the table."""
    input:
        expand(os.path.join(strain_outdir, '{strain_set}', 'manifest.tsv'),
               strain_set=strain_sets)


derep_config = strain_config.get('derep', {}) or {}
strain_envs = strain_config.get('envs', {}) or {}


# Local copies of common.smk's escalation helpers, with the same semantics:
# config value on the first attempt, multiplied by the attempt number on each
# retry, capped at <key>_max or cap_multiple times the base. They are repeated
# here rather than imported because common.smk loads the run's metadata table
# at include time, and a strain set has no single run and no sample sheet.
def strain_mem_escalate(key, base_default, cap_multiple=4):
    """in : a config['mem_mb'] key and a fallback
       out: a snakemake resource callable of (wildcards, attempt)"""
    def _resolve(wildcards, attempt):
        base = config.get('mem_mb', {}).get(key, base_default)
        cap = config.get('mem_mb', {}).get('%s_max' % key, base * cap_multiple)
        return min(cap, base * attempt)
    return _resolve


def strain_runtime_escalate(key, base_default, cap_multiple=3):
    """in : a config['runtime'] key and a fallback (minutes)
       out: a snakemake resource callable of (wildcards, attempt)"""
    def _resolve(wildcards, attempt):
        base = config.get('runtime', {}).get(key, base_default)
        cap = config.get('runtime', {}).get('%s_max' % key,
                                            base * cap_multiple)
        return min(cap, base * attempt)
    return _resolve


def derep_dir(wildcards):
    """in : a rule's wildcards; out: the set's dRep working directory"""
    return os.path.join(strain_outdir, wildcards.strain_set, 'derep')


rule strain_genome_info:
    """
    Writes dRep's --genomeInfo CSV for one set, from the same mag_summary.tsv
    records that chose which MAGs to stage.

    This is what keeps dRep from running CheckM: the completeness and
    contamination numbers already exist, measured by CheckM2 in the run that
    produced each MAG, and re-deriving them here would let two different
    numbers describe one genome. It also means one record decides both which
    MAGs are staged and which genome wins its cluster, since dRep scores
    genomes by these values.
    """
    input:
        manifest = os.path.join(strain_outdir, '{strain_set}', 'manifest.tsv')
    output:
        csv = os.path.join(strain_outdir, '{strain_set}', 'genomeInfo.csv')
    params:
        table = lambda wildcards: os.path.abspath(strain_table_fp),
        filters = strain_filters
    log:
        'output/logs/strain/strain_genome_info/{strain_set}.log'
    run:
        rows = rows_for_set(wildcards.strain_set)
        records, stats = strain_table.select_mag_records(rows, strain_filters)
        n = strain_table.write_genome_info(output.csv, records)
        with open(log[0], 'w') as fh:
            fh.write('set: %s\n' % wildcards.strain_set)
            fh.write('genomes written: %d\n' % n)
            fh.write('MAGs considered: %d\n' % stats.get('mags_considered', 0))
            fh.write('MAGs filtered out by mag_filters: %d\n'
                     % stats.get('mags_filtered_out', 0))
            fh.write('mag_filters: %s\n'
                     % (strain_filters if strain_filters else 'none'))
        if n == 0:
            raise WorkflowError(
                'set %s: no MAGs passed mag_filters, so there is nothing to '
                'dereplicate. See %s' % (wildcards.strain_set, log[0]))


rule dereplicate_strain_set:
    """
    Dereplicates one set's staged MAGs with dRep into a non-redundant
    reference, and records the parameters and cluster membership beside it.

    Why dereplicate at all: a mapping reference holding several near-identical
    genomes splits a sample's reads between them, so every copy looks thinly
    covered and no genome is callable. This is the opposite of the project's
    standing rule for the co-diversification scan, where collapsing genomes
    would destroy the signal being measured; a mapping reference is a
    different object from a set of observations, and this is a deliberate
    exception, not an oversight.

    dRep's own quality filters are OFF by default here (completeness 0,
    contamination 100). Quality was already decided once, by mag_filters, when
    the set was staged. Leaving dRep's defaults (-comp 75, -con 25) in place
    would silently apply a second, different threshold in a second place, and
    a MAG could vanish between staging and the reference with nothing saying
    which filter dropped it. Set strain.derep.completeness and .contamination
    only to override that on purpose.
    """
    input:
        staged = os.path.join(strain_outdir, '{strain_set}', '.staged'),
        genome_info = os.path.join(strain_outdir, '{strain_set}',
                                   'genomeInfo.csv')
    output:
        genomes = directory(os.path.join(strain_outdir, '{strain_set}',
                                         'derep', 'dereplicated_genomes')),
        cdb = os.path.join(strain_outdir, '{strain_set}', 'derep',
                           'data_tables', 'Cdb.csv'),
        wdb = os.path.join(strain_outdir, '{strain_set}', 'derep',
                           'data_tables', 'Wdb.csv'),
        params_txt = os.path.join(strain_outdir, '{strain_set}',
                                  'derep_params.txt')
    params:
        workdir = derep_dir,
        mags = lambda wildcards: os.path.join(strain_outdir,
                                              wildcards.strain_set, 'mags'),
        primary_ani = derep_config.get('primary_ani', 0.9),
        secondary_ani = derep_config.get('secondary_ani', 0.95),
        algorithm = derep_config.get('s_algorithm', 'fastANI'),
        cov_thresh = derep_config.get('cov_thresh', 0.1),
        min_length = derep_config.get('min_length', 50000),
        completeness = derep_config.get('completeness', 0),
        contamination = derep_config.get('contamination', 100),
        extra = derep_config.get('extra', ''),
        env_prefix = strain_envs.get('drep', '') or ''
    threads:
        config.get('threads', {}).get('drep', 16)
    retries:
        config.get('retries', {}).get('dereplicate_strain_set', 2)
    resources:
        mem_mb = strain_mem_escalate('dereplicate_strain_set',
                                     base_default=32000),
        runtime = strain_runtime_escalate('dereplicate_strain_set',
                                          base_default=720)
    conda:
        '../env/drep.yaml'
    log:
        'output/logs/strain/dereplicate_strain_set/{strain_set}.log'
    benchmark:
        'output/benchmarks/strain/dereplicate_strain_set/{strain_set}.txt'
    shell:
        """
        # An explicit env prefix wins over the conda env: see strain.envs in
        # config.yaml for why dRep in particular gets one.
        PREFIX_SHOWN="(none; this repo's conda env)"
        if [ -n "{params.env_prefix}" ]; then
            export PATH="{params.env_prefix}/bin:$PATH"
            PREFIX_SHOWN="{params.env_prefix}"
        fi

        # dRep refuses to reuse a work directory from a failed run, and its
        # retries would otherwise all fail on the leftover state.
        rm -rf {params.workdir}
        mkdir -p $(dirname {params.workdir})

        dRep dereplicate {params.workdir} \
            -g {params.mags}/*.fa \
            --genomeInfo {input.genome_info} \
            -p {threads} \
            -pa {params.primary_ani} \
            -sa {params.secondary_ani} \
            --S_algorithm {params.algorithm} \
            -nc {params.cov_thresh} \
            -l {params.min_length} \
            -comp {params.completeness} \
            -con {params.contamination} \
            {params.extra} \
            > {log} 2>&1

        # Parameters live beside the results: a reference set must be
        # auditable without reading this file or the config that made it.
        {{
          echo "set: {wildcards.strain_set}"
          # dRep has no --version flag; it prints its version only in the
          # banner of its own help. `dRep --version` exits 1 with
          # "unrecognized arguments", and on dRep 3.6.1 that error text is
          # what landed in this file where the version should have been.
          echo "dRep: $(dRep -h 2>&1 | grep -o 'dRep v[0-9][0-9.]*' | head -n 1)"
          echo "staged MAGs (input): $(ls {params.mags}/*.fa | wc -l | tr -d ' ')"
          echo "genomeInfo rows: $(($(wc -l < {input.genome_info}) - 1))"
          echo "dereplicated genomes (output): $(ls {output.genomes} | wc -l | tr -d ' ')"
          echo "primary_ani (-pa): {params.primary_ani}"
          echo "secondary_ani (-sa): {params.secondary_ani}"
          echo "s_algorithm (--S_algorithm): {params.algorithm}"
          echo "cov_thresh (-nc): {params.cov_thresh}"
          echo "min_length (-l): {params.min_length}"
          echo "completeness (-comp): {params.completeness}"
          echo "contamination (-con): {params.contamination}"
          echo "extra: {params.extra}"
          echo "threads: {threads}"
          echo "quality source: each run's mag_summary.tsv via genomeInfo.csv; dRep did not run CheckM"
          echo "env prefix: ${{PREFIX_SHOWN}}"
          echo "dRep path: $(command -v dRep)"
        }} > {output.params_txt}
        """


rule dereplicate_strain_all:
    """Dereplicates every set in the table."""
    input:
        expand(os.path.join(strain_outdir, '{strain_set}', 'derep_params.txt'),
               strain_set=strain_sets)


map_config = strain_config.get('map', {}) or {}
instrain_config = strain_config.get('instrain', {}) or {}


def set_path(wildcards, *parts):
    """in : wildcards carrying strain_set, and path parts
       out: that path inside the set's staging directory"""
    return os.path.join(strain_outdir, wildcards.strain_set, *parts)


def mappable_rows(name):
    """in : a Set name
       out: its rows whose reads bowtie2 can align

    The strain track is short-read only. bowtie2 cannot align ONT reads at
    all, and popANI on reads with ONT's error rate would not mean what the
    threshold assumes, so an `ont` row is excluded here rather than mapped
    badly. A `none` row has no reads by design: it exists to add a second
    run's MAGs for a library already mapped from another row, without mapping
    that library twice. Which rows were excluded, and why, is written into the
    set's compare_inputs.txt, never just dropped."""
    return [r for r in rows_for_set(name)
            if r['Platform'].startswith('illumina')]


def excluded_rows(name):
    """in : a Set name; out: its rows excluded from mapping, with the reason"""
    why = {
        'ont': 'Platform ont: bowtie2 is short-read only',
        'none': 'Platform none: contributes MAGs only, by design',
    }
    return [(r['Sample'], why.get(r['Platform'],
                                  'Platform %s is not mapped' % r['Platform']))
            for r in rows_for_set(name)
            if not r['Platform'].startswith('illumina')]


def sample_read_files(wildcards):
    """in : wildcards carrying strain_set and sample
       out: the staged read paths for that sample, R1 first

    Used as PARAMS, not as input. The staged reads are symlinks created by
    stage_strain_set as a side effect, not declared outputs, so naming them as
    input would leave Snakemake unable to build the DAG. Depending on the
    set's .staged sentinel is the real guarantee: that rule refuses to finish
    while any source file is missing."""
    row = next((r for r in rows_for_set(wildcards.strain_set)
                if r['Sample'] == wildcards.sample), None)
    if row is None:
        raise WorkflowError('set %s has no sample %s'
                            % (wildcards.strain_set, wildcards.sample))
    if not row['Platform'].startswith('illumina'):
        raise WorkflowError(
            'set %s sample %s is Platform %s, which this track does not map: '
            'ont because bowtie2 is short-read only, none because the row '
            'contributes MAGs only. Map that library from its illumina row.'
            % (wildcards.strain_set, wildcards.sample, row['Platform']))
    base = os.path.join(strain_outdir, wildcards.strain_set, 'reads')
    reads = [os.path.join(base, '%s.R1.fastq.gz' % wildcards.sample)]
    if row['Platform'] == 'illumina':
        reads.append(os.path.join(base, '%s.R2.fastq.gz' % wildcards.sample))
    return reads


rule build_megamag:
    """
    Concatenates the dereplicated genomes into one mapping reference (the
    MegaMAG) and writes the scaffold-to-bin file in the same pass.

    Every contig header is REWRITTEN to <genome>.fa_<contig>. It cannot be
    kept: assembler contig names such as MEGAHIT's k141_75164 are unique only
    within one sample's own assembly, so concatenating genomes from different
    samples yields duplicate names, which makes a duplicate SAM header and
    fails every mapping job identically. That has been a real, hit failure
    before, which is why this rule checks for duplicates and refuses rather
    than trusting the rewrite to have worked.

    The <genome>.fa_<contig> form is AlleleFlux's required layout, and it is
    harmless to inStrain, which takes genome membership from the
    scaffold-to-bin file rather than from the names. Using it here keeps an
    AlleleFlux profile possible later without remapping.
    """
    input:
        genomes = os.path.join(strain_outdir, '{strain_set}', 'derep',
                               'dereplicated_genomes')
    output:
        fasta = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                             'megamag.fna'),
        stb = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                           'megamag.stb'),
        report = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                              'megamag_report.txt')
    log:
        'output/logs/strain/build_megamag/{strain_set}.log'
    run:
        genomes = sorted(f for f in os.listdir(input.genomes)
                         if f.endswith(('.fa', '.fna', '.fasta')))
        if not genomes:
            raise WorkflowError(
                'set %s: no genomes in %s, so there is no reference to build'
                % (wildcards.strain_set, input.genomes))
        seen = {}
        n_contigs = 0
        total_bp = 0
        os.makedirs(os.path.dirname(output.fasta), exist_ok=True)
        with open(output.fasta, 'w') as fa, open(output.stb, 'w') as stb:
            for genome in genomes:
                # dRep's genome file names are already unique, so prefixing
                # with the file name is what makes every scaffold unique.
                tag = genome
                with open(os.path.join(input.genomes, genome)) as fh:
                    for line in fh:
                        if line.startswith('>'):
                            contig = line[1:].split()[0]
                            scaffold = '%s_%s' % (tag, contig)
                            if scaffold in seen:
                                raise WorkflowError(
                                    'set %s: scaffold %s would appear twice '
                                    '(from %s and %s). bowtie2 and inStrain '
                                    'both need unique names.'
                                    % (wildcards.strain_set, scaffold,
                                       seen[scaffold], genome))
                            seen[scaffold] = genome
                            n_contigs += 1
                            fa.write('>%s\n' % scaffold)
                            stb.write('%s\t%s\n' % (scaffold, tag))
                        else:
                            fa.write(line)
                            total_bp += len(line.strip())
        with open(output.report, 'w') as fh:
            fh.write('set: %s\n' % wildcards.strain_set)
            fh.write('genomes: %d\n' % len(genomes))
            fh.write('scaffolds: %d\n' % n_contigs)
            fh.write('total_bp: %d\n' % total_bp)
            fh.write('header form: <genome file name>_<contig name>\n')
            fh.write('duplicate scaffold names: 0 (checked; the rule fails '
                     'if any)\n')
        shutil.copyfile(output.report, log[0])


rule bowtie2_index_megamag:
    """
    bowtie2 index of one set's MegaMAG.

    Tracks a sentinel rather than fixed .bt2 files: bowtie2-build writes
    small-index (.bt2) files below about 4 Gbp and large-index (.bt2l) files
    above it, and a MegaMAG of a whole cohort's species representatives can
    land either side. `bowtie2 -x` detects the layout at align time. Same
    reasoning as the host index in host_index_prebuilt.smk.
    """
    input:
        fasta = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                             'megamag.fna')
    output:
        done = touch(os.path.join(strain_outdir, '{strain_set}', 'megamag',
                                  'megamag.bowtie2_build.done'))
    params:
        base = lambda wildcards: set_path(wildcards, 'megamag', 'megamag'),
        extra = map_config.get('bowtie2_build_extra', '')
    threads:
        config.get('threads', {}).get('strain_bowtie2_build', 32)
    retries:
        config.get('retries', {}).get('bowtie2_index_megamag', 2)
    resources:
        mem_mb = strain_mem_escalate('bowtie2_index_megamag',
                                     base_default=64000),
        runtime = strain_runtime_escalate('bowtie2_index_megamag',
                                          base_default=480)
    conda:
        '../env/bowtie2.yaml'
    log:
        'output/logs/strain/bowtie2_index_megamag/{strain_set}.log'
    benchmark:
        'output/benchmarks/strain/bowtie2_index_megamag/{strain_set}.txt'
    shell:
        """
        bowtie2-build --threads {threads} {params.extra} \
            {input.fasta} {params.base} > {log} 2>&1
        """


rule map_strain_sample:
    """
    Maps one staged sample against its set's MegaMAG, keeping a sorted,
    indexed BAM.

    These BAMs are NOT temp(), unlike the per-sample pipeline's: inStrain
    profile reads them, and a second analysis of the same set should not have
    to remap. They are the large output of this track.
    """
    input:
        staged = os.path.join(strain_outdir, '{strain_set}', '.staged'),
        index = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                             'megamag.bowtie2_build.done')
    output:
        bam = os.path.join(strain_outdir, '{strain_set}', 'mapping',
                           '{sample}.sorted.bam'),
        bai = os.path.join(strain_outdir, '{strain_set}', 'mapping',
                           '{sample}.sorted.bam.bai')
    params:
        base = lambda wildcards: set_path(wildcards, 'megamag', 'megamag'),
        reads = sample_read_files,
        reads_arg = lambda wildcards: (
            '-1 %s -2 %s' % tuple(sample_read_files(wildcards))
            if len(sample_read_files(wildcards)) == 2
            else '-U %s' % sample_read_files(wildcards)[0]),
        extra = map_config.get('bowtie2_extra', '')
    threads:
        config.get('threads', {}).get('strain_bowtie2', 16)
    retries:
        config.get('retries', {}).get('map_strain_sample', 2)
    resources:
        mem_mb = strain_mem_escalate('map_strain_sample', base_default=32000),
        runtime = strain_runtime_escalate('map_strain_sample',
                                          base_default=480)
    conda:
        '../env/bowtie2.yaml'
    log:
        'output/logs/strain/map_strain_sample/{strain_set}/{sample}.log'
    benchmark:
        'output/benchmarks/strain/map_strain_sample/{strain_set}/{sample}.txt'
    shell:
        """
        # The staged reads are symlinks made by stage_strain_set, which
        # refuses to finish while any source is missing; this re-checks at
        # run time because a set can be staged long before it is mapped.
        for f in {params.reads}; do
            if [ ! -e "$f" ]; then
                echo "staged read file missing: $f (re-run stage_strain_set)" \
                  | tee {log} >&2
                exit 1
            fi
        done

        bowtie2 -p {threads} -x {params.base} {params.reads_arg} \
            {params.extra} 2> {log} \
          | samtools sort -@ {threads} -o {output.bam} - 2>> {log}
        samtools index -@ {threads} {output.bam} 2>> {log}
        """


rule instrain_profile:
    """
    inStrain profile for one sample against its set's MegaMAG.

    --database_mode is what makes per-genome information exist in the profile
    at all, which instrain_compare then needs; --skip_plot_generation because
    the plots are unused here and cost time.
    """
    input:
        bam = os.path.join(strain_outdir, '{strain_set}', 'mapping',
                           '{sample}.sorted.bam'),
        bai = os.path.join(strain_outdir, '{strain_set}', 'mapping',
                           '{sample}.sorted.bam.bai'),
        fasta = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                             'megamag.fna'),
        stb = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                           'megamag.stb')
    output:
        done = touch(os.path.join(strain_outdir, '{strain_set}', 'profiles',
                                  '{sample}.done'))
    params:
        outdir = lambda wildcards: set_path(wildcards, 'profiles',
                                            wildcards.sample),
        extra = instrain_config.get('profile_extra', '')
    threads:
        config.get('threads', {}).get('instrain_profile', 16)
    retries:
        config.get('retries', {}).get('instrain_profile', 2)
    resources:
        # 64 GB killed 36 of the first 165 profiles against a 2,291-genome
        # reference; see mem_mb.instrain_profile in config.yaml.
        mem_mb = strain_mem_escalate('instrain_profile', base_default=256000),
        runtime = strain_runtime_escalate('instrain_profile', base_default=720)
    conda:
        '../env/instrain.yaml'
    log:
        'output/logs/strain/instrain_profile/{strain_set}/{sample}.log'
    benchmark:
        'output/benchmarks/strain/instrain_profile/{strain_set}/{sample}.txt'
    shell:
        # The output is a directory, tracked by a sentinel: inStrain writes a
        # tree whose file set depends on the data (a sample with no coverage
        # produces no genome_info.tsv), so declaring the files would make a
        # legitimately sparse profile look like a failed job.
        """
        rm -rf {params.outdir}
        inStrain profile {input.bam} {input.fasta} \
            -o {params.outdir} \
            -s {input.stb} \
            -p {threads} \
            --database_mode --skip_plot_generation \
            {params.extra} > {log} 2>&1
        """


def compare_genomes(wildcards):
    """in : wildcards carrying strain_set
       out: the genome names in that set's MegaMAG, from the checkpoint

    Reading the stb AFTER list_compare_genomes has run is why that rule is a
    checkpoint: the genome list does not exist until the MegaMAG is built, so
    the number of compare jobs cannot be known when the workflow is parsed."""
    done = checkpoints.list_compare_genomes.get(**wildcards).output.listing
    with open(done) as fh:
        return [line.strip() for line in fh if line.strip()]


rule select_compare_profiles:
    """
    Choose which profiles go into the comparison, once, for every batch.

    inStrain compare fails outright the moment ONE input profile lacks
    genome-level information, and a sample with essentially no coverage
    against the MegaMAG never produces that file. So the usable profiles are
    selected at run time rather than assumed, and every sample left out is
    named in compare_inputs.txt together with why. Samples excluded earlier
    for being long-read are listed there too: a sample missing from an
    analysis has to be visible in that analysis's own output, not merely
    absent.

    Selecting once and writing the list to a file matters now that compare is
    batched: every batch must compare exactly the same samples, or the batches
    would not be parts of one analysis.
    """
    input:
        profiles = lambda wildcards: expand(
            os.path.join(strain_outdir, '{strain_set}', 'profiles',
                         '{sample}.done'),
            strain_set=wildcards.strain_set,
            sample=[r['Sample'] for r in mappable_rows(wildcards.strain_set)])
    output:
        inputs_txt = os.path.join(strain_outdir, '{strain_set}',
                                  'compare_inputs.txt'),
        usable = os.path.join(strain_outdir, '{strain_set}',
                              'compare_profiles.txt')
    params:
        profiles_dir = lambda wildcards: set_path(wildcards, 'profiles'),
        samples = lambda wildcards: [r['Sample'] for r
                                     in mappable_rows(wildcards.strain_set)],
        excluded = lambda wildcards: excluded_rows(wildcards.strain_set)
    run:
        usable, no_genome_info = [], []
        for sample in params.samples:
            profile = os.path.join(params.profiles_dir, sample)
            gi = os.path.join(profile, 'output',
                              '%s_genome_info.tsv' % sample)
            if os.path.exists(gi) and os.path.getsize(gi) > 0:
                usable.append(profile)
            else:
                no_genome_info.append(sample)

        total = len(params.samples) + len(params.excluded)
        with open(output.inputs_txt, 'w') as fh:
            fh.write('set: %s\n' % wildcards.strain_set)
            fh.write('samples in the strain table: %d\n' % total)
            fh.write('compared: %d\n' % len(usable))
            fh.write('compare: one job per genome (inStrain --genome)\n')
            fh.write('excluded, long-read (never mapped): %d\n'
                     % len(params.excluded))
            for sample, why in params.excluded:
                fh.write('  %s\t%s\n' % (sample, why))
            fh.write('excluded, no genome-level profile info (no usable '
                     'coverage against the MegaMAG): %d\n'
                     % len(no_genome_info))
            for sample in no_genome_info:
                fh.write('  %s\n' % sample)
            fh.write('compared samples:\n')
            for profile in usable:
                fh.write('  %s\n' % os.path.basename(profile))

        if len(usable) < 2:
            raise WorkflowError(
                'set %s: only %d of %d samples have a usable profile, and a '
                'pairwise comparison needs at least 2. See %s'
                % (wildcards.strain_set, len(usable), total,
                   output.inputs_txt))

        with open(output.usable, 'w') as fh:
            for profile in usable:
                fh.write('%s\n' % profile)


checkpoint list_compare_genomes:
    """
    List the MegaMAG's genomes, one per line, as the unit of compare work.

    A checkpoint because the genome list does not exist until the MegaMAG is
    built, so the number of compare jobs is not knowable when the workflow is
    parsed.
    """
    input:
        stb = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                           'megamag.stb')
    output:
        listing = os.path.join(strain_outdir, '{strain_set}',
                               'compare_genomes.txt')
    run:
        seen = []
        have = set()
        with open(input.stb) as fh:
            for n, line in enumerate(fh, 1):
                if not line.strip():
                    continue
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 2 or not parts[1].strip():
                    raise WorkflowError(
                        '%s line %d is not "scaffold<TAB>genome": %r'
                        % (input.stb, n, line.rstrip('\n')))
                genome = parts[1].strip()
                if genome not in have:
                    have.add(genome)
                    seen.append(genome)
        if not seen:
            raise WorkflowError('%s names no genomes' % input.stb)
        with open(output.listing, 'w') as fh:
            for genome in seen:
                fh.write('%s\n' % genome)


rule instrain_compare_genome:
    """
    Pairwise popANI for ONE genome, which is how inStrain supports splitting.

    inStrain's own manual says to split a large comparison as one job per
    genome with --genome, together with -s <stb> --database_mode, and that it
    "parallelizes nicely with snakemake". That is the mechanism used here.

    DO NOT use -sc with a scaffold subset. It does not restrict the
    comparison: on 2026-12-16, 96 jobs each given a 5,868-scaffold list had
    compared 6,878 scaffolds apiece, every one of them OUTSIDE its own list,
    with two batches overlapping on 6,128. All 96 were redundantly comparing
    the whole reference. --database_mode is itself a scaffold-selection
    mechanism ("automatically determine which genomes are present in each
    Profile and only compare scaffolds from those genomes") and takes
    precedence.

    popANI is computed per genome independently, so comparing one genome
    yields exactly the comparisons it would get from a whole-reference run:
    splitting changes the scheduling, not the arithmetic.

    One job over a whole MegaMAG does not scale. Measured on the WF18 vervet
    set (2,291 species, 563,264 scaffolds, 191 samples) on 2026-12-15, a single
    32-core job reached 32,626 of 563,264 scaffolds in 26.3 wall hours while
    averaging 5.5 of its 32 cores: 145.1 CPU hours, 17% CPU efficiency, 157.6
    GB peak of 250 GB. Extrapolated, the scaffold phase alone needed about 14
    days. It is bound on reading 191 profiles, not on CPU, so raising the core
    count of ONE process buys almost nothing; separate processes each get their
    own I/O stream, which is the resource that is saturated.

    Cores per job stay low because cores were never the limit. Parallelism
    comes from the number of genomes, which on the WF18 vervet set is 2,291.

    It is given the WHOLE stb with -s. A subset stb does NOT work: inStrain
    checks every genome in every input profile against the stb and raises
    "<genome> is in input <profile> but not the provided stb file!", which
    killed all 96 batches of an earlier attempt in argument parsing, before
    any work. The stb describes the whole reference; --genome selects.

    A genome present in fewer than two profiles has nothing to compare, and
    inStrain stops with "No scaffolds are shared among the IS objects".
    Measured 2026-12-16 on WF18_Vervet_All (2,291 genomes, 191 profiles):
    1,013 genomes were present in 2 or more profiles at --breadth 0.5 and
    1,818 at 0.1. That stop is accepted as done by tolerant_compare.py, with a
    marker in the log and no output tables, so the merge can run and
    compare_merge.txt lists these genomes as having no output. Any other
    failure still fails the job.
    """
    input:
        usable = os.path.join(strain_outdir, '{strain_set}',
                              'compare_profiles.txt'),
        # The WHOLE stb: inStrain validates every genome in every profile
        # against it. The batch is expressed by the scaffold list instead.
        stb = os.path.join(strain_outdir, '{strain_set}', 'megamag',
                           'megamag.stb')
    output:
        done = touch(os.path.join(strain_outdir, '{strain_set}',
                                  'compare_genomes', '{genome}.done'))
    params:
        outdir = lambda wildcards: set_path(wildcards, 'compare_genomes',
                                            wildcards.genome, 'compare'),
        extra = instrain_config.get('compare_extra', ''),
        helper = os.path.join(workflow.basedir, 'resources', 'scripts',
                              'tolerant_compare.py')
    threads:
        config.get('threads', {}).get('instrain_compare_genome', 8)
    retries:
        config.get('retries', {}).get('instrain_compare_genome', 2)
    resources:
        mem_mb = strain_mem_escalate('instrain_compare_genome',
                                     base_default=64000),
        runtime = strain_runtime_escalate('instrain_compare_genome',
                                          base_default=720)
    conda:
        '../env/instrain.yaml'
    log:
        'output/logs/strain/instrain_compare_genome/{strain_set}.{genome}.log'
    benchmark:
        'output/benchmarks/strain/instrain_compare_genome/{strain_set}.{genome}.txt'
    shell:
        # -i takes a file listing one profile per line, which is the
        # documented form and avoids a command line of 191 paths.
        # tolerant_compare.py writes {log} itself and accepts exactly one
        # failure as done: inStrain's "No scaffolds are shared among the IS
        # objects", meaning the genome is present in fewer than two profiles
        # at --breadth. Every other failure keeps its exit status.
        'rm -rf {params.outdir} && '
        'python3 {params.helper} --log {log} -- '
        'inStrain compare -i {input.usable} -o {params.outdir} '
        '  -s {input.stb} --genome {wildcards.genome} -p {threads} '
        '  --database_mode --skip_plot_generation {params.extra}'


rule instrain_compare:
    """
    Merge the batches into one set of comparison tables.

    Each table type is concatenated with a single header. Every batch holds a
    distinct set of genomes, so no row can appear twice and no deduplication
    is needed or done. An empty batch contributes nothing and is counted in
    compare_merge.txt, so a batch that produced no output is visible rather
    than silently absent.
    """
    input:
        dones = lambda wildcards: expand(
            os.path.join(strain_outdir, wildcards.strain_set,
                         'compare_genomes', '{genome}.done'),
            genome=compare_genomes(wildcards)),
        listing = os.path.join(strain_outdir, '{strain_set}',
                               'compare_genomes.txt'),
        inputs_txt = os.path.join(strain_outdir, '{strain_set}',
                                  'compare_inputs.txt')
    output:
        done = touch(os.path.join(strain_outdir, '{strain_set}',
                                  'compare.done')),
        report = os.path.join(strain_outdir, '{strain_set}',
                              'compare_merge.txt')
    params:
        batch_dir = lambda wildcards: set_path(wildcards, 'compare_genomes'),
        outdir = lambda wildcards: set_path(wildcards, 'compare', 'output'),
        batches = lambda wildcards: compare_genomes(wildcards)
    log:
        'output/logs/strain/instrain_compare_merge/{strain_set}.log'
    run:
        import glob as _glob

        os.makedirs(params.outdir, exist_ok=True)
        # Group every batch's output tables by their name without the batch's
        # own prefix, so the merged files are named as a single run's would be.
        tables = {}
        empty_batches = []
        for batch in params.batches:
            out = os.path.join(params.batch_dir, str(batch), 'compare',
                               'output')
            found = sorted(_glob.glob(os.path.join(out, '*.tsv')))
            if not found:
                empty_batches.append(batch)
                continue
            for path in found:
                name = os.path.basename(path)
                # inStrain names outputs <dirname>_<table>.tsv; the dirname is
                # 'compare' for every batch, so the table name is already
                # common across batches.
                tables.setdefault(name, []).append((batch, path))

        written = {}
        for name, parts in sorted(tables.items()):
            target = os.path.join(params.outdir, name)
            rows = 0
            with open(target, 'w') as out_fh:
                header_written = False
                for _, path in parts:
                    with open(path) as in_fh:
                        header = in_fh.readline()
                        if not header:
                            continue
                        if not header_written:
                            out_fh.write(header)
                            header_written = True
                        for line in in_fh:
                            out_fh.write(line)
                            rows += 1
            written[name] = (len(parts), rows)

        with open(output.report, 'w') as fh:
            fh.write('set: %s\n' % wildcards.strain_set)
            fh.write('batches: %d\n' % len(params.batches))
            fh.write('batches with output: %d\n'
                     % (len(params.batches) - len(empty_batches)))
            fh.write('batches with no output: %d\n' % len(empty_batches))
            if empty_batches:
                fh.write('  %s\n' % ', '.join(str(b) for b in empty_batches))
                fh.write('  (expected only where a batch held no genomes; '
                         'check manifest.tsv)\n')
            fh.write('merged tables:\n')
            for name in sorted(written):
                n_parts, rows = written[name]
                fh.write('  %-46s %d rows from %d batches\n'
                         % (name, rows, n_parts))
            fh.write('\nNothing is deduplicated: each batch holds a distinct '
                     'set of genomes,\nso a row cannot appear twice.\n')

        if not written:
            raise WorkflowError(
                'set %s: no batch produced any comparison table. See %s and '
                'the per-batch logs.'
                % (wildcards.strain_set, output.report))


rule strain_all:
    """Everything, for every set in the table: stage, dereplicate, build the
    MegaMAG, map, profile, compare."""
    input:
        expand(os.path.join(strain_outdir, '{strain_set}', 'compare.done'),
               strain_set=strain_sets)
