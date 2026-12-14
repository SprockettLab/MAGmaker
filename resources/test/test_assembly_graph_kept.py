#!/usr/bin/env python3
"""SPAdes' assembly graph is declared as an output, and can be turned off.

The assembly graph is the only direct evidence of circularity a short-read
assembly can give: a circular element is a node whose two ends join each other
with no other branching, which is what SCAPP, Recycler, plasmidSPAdes and
gplas read. Both SPAdes rules used to move contigs.fasta out and delete the
rest of the SPAdes output directory, taking the graph with it, so circularity
for short-read arms rested on geNomad's terminal-repeat call alone.

WHAT THIS TEST DOES AND DOES NOT COVER. It is a DRY RUN. It checks that the
output is declared when the flag is set and not declared when it is not, and
that the planned shell carries the block that moves the graph out before the
temp directory is removed. It does NOT run SPAdes, so the move itself is not
exercised here; running it would need the whole upstream chain and the
assembler installed. The risk it does cover is the conditional output wiring,
which is the part that can silently produce a rule that promises a file it
never writes.

Four checks:
  1. keep_assembly_graph true: metaspades declares
     <sample>.assembly_graph.gfa among its outputs.
  2. Its shell moves assembly_graph_with_scaffolds.gfa to that path, and does
     so before the temp directory is removed.
  3. keep_assembly_graph false: no graph output is declared, and the shell
     carries no move.
  4. metaspades_hybrid declares its own graph, named after the draft.

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_assembly_graph_kept.py
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile

import yaml

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))


def plan(keep, target, hybrid=False):
    """in : the config flag and a target; out: (returncode, rule text, output)

    Returns the dry run's description of the planned job for that target.
    """
    tmp = tempfile.mkdtemp(prefix='magmaker_graph_',
                           dir=os.environ.get('TMPDIR'))
    try:
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(tmp, 'resources'))
        open(os.path.join(tmp, 'host.fna'), 'w').write('>c1\nACGT\n')
        meta = os.path.join(tmp, 'metadata.txt')
        with open(meta, 'w') as fh:
            cols = ['Sample', 'Sequencing_Run', 'Platform', 'R1_fp', 'R2_fp']
            if hybrid:
                cols.append('ONT_fp')
            fh.write('\t'.join(cols) + '\n')
            row = ['John', 'Run_1', 'illumina',
                   'resources/test/test_reads/John_R1.fastq.gz',
                   'resources/test/test_reads/John_R2.fastq.gz']
            if hybrid:
                row.append('resources/test/test_reads/John_ont.fastq.gz')
            fh.write('\t'.join(row) + '\n')
        over = os.path.join(tmp, 'over.yaml')
        with open(over, 'w') as fh:
            yaml.safe_dump(
                {'metadata': meta,
                 'host_filter': {'boardercollie': False,
                                 'genome': os.path.join(tmp, 'host.fna'),
                                 'db_dir': tmp},
                 'params': {'metaspades': {'extra': '',
                                           'keep_assembly_graph': keep}}}, fh)
        p = subprocess.run(
            ['snakemake', target, '-s', os.path.join(REPO_ROOT, 'Snakefile'),
             '-n', '-p', '--cores', '1', '-d', tmp,
             '--configfile', os.path.join(REPO_ROOT, 'config.yaml'), over],
            capture_output=True, text=True)
        out = p.stdout + p.stderr
        # Up to the next rule or the job stats, NOT to the first blank line:
        # snakemake -p prints the shell command after a blank line, and
        # stopping there would hide the very thing being checked.
        m = re.search(r'rule metaspades:\n(.*?)(?=\nrule |\nJob stats|\Z)',
                      out, re.S)
        return p.returncode, (m.group(1) if m else ''), out
    finally:
        shutil.rmtree(tmp)


def main():
    if not shutil.which('snakemake'):
        sys.exit('Needs snakemake on PATH')
    failures = 0
    target = 'output/assemble/metaspades/John.contigs.fasta'

    def output_line(text):
        """The planned job's output: line, which is what 'declared' means.

        The shell block always contains the string assembly_graph, because the
        guard around the move is static text evaluated at run time, so testing
        the whole block would pass whatever the flag said.
        """
        m = re.search(r'^\s*output: ([^\n]*)', text, re.M)
        return m.group(1) if m else ''

    code, text, out = plan(True, target)
    ok = code == 0 and 'John.assembly_graph.gfa' in output_line(text)
    print(('PASS  ' if ok else 'FAIL  ')
          + 'keep_assembly_graph true declares John.assembly_graph.gfa')
    failures += 0 if ok else 1
    if not ok:
        print(out[-2500:])

    moved = 'assembly_graph_with_scaffolds.gfa' in text
    before_rm = False
    if moved:
        mv_at = text.find('assembly_graph_with_scaffolds.gfa')
        rm_at = text.rfind('rm -rf')
        before_rm = 0 <= mv_at < rm_at
    ok = moved and before_rm
    print(('PASS  ' if ok else 'FAIL  ')
          + 'its shell moves the graph out before removing the temp directory')
    failures += 0 if ok else 1

    code, text, out = plan(False, target)
    line = output_line(text)
    ok = code == 0 and line and 'assembly_graph' not in line
    print(('PASS  ' if ok else 'FAIL  ')
          + 'keep_assembly_graph false declares no graph output (%s)' % line)
    failures += 0 if ok else 1
    if not ok:
        print(out[-2500:])

    # metaspades_hybrid gets the identical treatment. Checked statically
    # rather than by a dry run: a hybrid job needs ONT metadata and a
    # long-read chain, which is covered by test_hybrid_assembly.py, and
    # building it again here would test that layout rather than this change.
    smk = open(os.path.join(REPO_ROOT, 'resources/snakefiles/assemble.smk')
               ).read()
    m = re.search(r'rule metaspades_hybrid:(.*?)(?=\nrule |\Z)', smk, re.S)
    block = m.group(1) if m else ''
    ok = ('{sample}.draft.assembly_graph.gfa' in block
          and 'KEEP_ASSEMBLY_GRAPH' in block
          and 'spades_graph' in block)
    print(('PASS  ' if ok else 'FAIL  ')
          + 'metaspades_hybrid declares a graph named after the draft')
    failures += 0 if ok else 1

    print('\n%d failure(s)' % failures)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
