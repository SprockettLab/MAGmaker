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
import sys

sys.path.insert(0, os.path.join(workflow.basedir, 'resources/scripts'))
import strain_table

strain_config = config.get('strain', {}) or {}
strain_table_fp = strain_config.get('table', '')
strain_outdir = strain_config.get('outdir', 'output/strain')
strain_filters = strain_config.get('mag_filters', {}) or {}

if not strain_table_fp:
    raise WorkflowError(
        "The strain track needs a table: pass --config strain=<table.tsv> or "
        "set strain.table in the config file. See docs/strain.md.")

strain_rows = strain_table.read_strain_table(strain_table_fp)
strain_sets = strain_table.sets_in(strain_rows)


def rows_for_set(name):
    """in : a Set name from the strain table; out: its rows"""
    return [r for r in strain_rows if r['Set'] == name]


rule stage_strain_set:
    """
    Links one set's host-filtered reads and selected MAGs into its own
    directory, and writes a manifest naming every source path.

    Symlinks, not copies: the reads and MAGs of a set can be hundreds of GB,
    and a set exists to be analyzed, not to be a second copy of the data. The
    manifest records absolute sources so the set can be audited later even if
    a source run has moved.

    Validation that can fail: the rule refuses to finish if any source file is
    missing, naming every one of them rather than the first. A set staged from
    a half-finished run is the failure this prevents, because a missing read
    file would otherwise surface much later as a sample with no coverage.
    """
    output:
        manifest = os.path.join(strain_outdir, '{strain_set}', 'manifest.tsv'),
        done = touch(os.path.join(strain_outdir, '{strain_set}', '.staged'))
    params:
        outdir = lambda wildcards: os.path.join(strain_outdir,
                                                wildcards.strain_set)
    log:
        os.path.join('output/logs/strain/stage_strain_set/{strain_set}.log')
    run:
        rows = rows_for_set(wildcards.strain_set)
        links, stats = strain_table.plan_links(rows, params.outdir,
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
        for sub in ('reads', 'mags'):
            os.makedirs(os.path.join(params.outdir, sub), exist_ok=True)
        for link, target in links:
            if os.path.islink(link) or os.path.exists(link):
                os.remove(link)
            os.symlink(os.path.abspath(target), link)
        strain_table.write_manifest(output.manifest, rows, links, stats,
                                    strain_table_fp, strain_filters)


rule stage_strain_all:
    """Stages every set in the table."""
    input:
        expand(os.path.join(strain_outdir, '{strain_set}', 'manifest.tsv'),
               strain_set=strain_sets)
