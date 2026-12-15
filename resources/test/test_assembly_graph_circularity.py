#!/usr/bin/env python3
"""Circularity is extracted from the SPAdes graph, and the graph is temp().

The assembly graph is the only direct evidence of circularity a short-read
assembly gives. Keeping it costs 1.5 to 3 times the contigs FASTA, order
100 GB across a 90-sample arm, so the graph and contigs.paths are temp(),
rule assembly_graph_circularity consumes them, and only the calls persist.

The wiring that makes this work is easy to get wrong in a way that produces
no error: a temp() output with no consumer in the DAG is removed as soon as it
is produced, so if nothing asks for the circularity table the graph is written
and deleted without ever being parsed. These checks are mostly about that.

Checks:
  1. The extractor itself, run directly on a fake SPAdes output with a known
     answer: a self-loop, a closed multi-edge path, an open path, and a
     circle whose link is written only in reverse-complement form.
  2. Assembler and sample are written into every row, so per-assembly tables
     merge without re-deriving provenance from the path.
  3. metaspades declares the graph and contigs.paths as temp().
  4. A dry run plans assembly_graph_circularity, so the graph has a consumer.
  5. rule all asks for assembly_circularity.tsv.
  6. config.yaml no longer carries keep_assembly_graph.

Needs snakemake on PATH for check 4. Run from the repository root:

    python3 resources/test/test_assembly_graph_circularity.py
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
SCRIPT = os.path.join(REPO_ROOT, 'resources/scripts/'
                                 'assembly_graph_circularity.py')

SEGMENTS = ['11', '21', '22', '31', '32', '41']
LINKS = [
    ('11', '+', '11', '+'),    # NODE_1 self-loop        -> circular
    ('21', '+', '22', '+'),
    ('22', '+', '21', '+'),    # NODE_2 closes           -> circular
    ('31', '+', '32', '+'),    # NODE_3 open             -> not circular
    ('41', '-', '41', '-'),    # NODE_4, reverse form    -> circular
]
PATHS = [
    ('NODE_1_length_1000_cov_10.0', '11+'),
    ('NODE_2_length_2000_cov_11.0', '21+,22+'),
    ('NODE_3_length_3000_cov_12.0', '31+,32+'),
    ('NODE_4_length_4000_cov_13.0', '41+'),
]


def build_spades(where):
    os.makedirs(where, exist_ok=True)
    with open(os.path.join(where, 'assembly_graph_with_scaffolds.gfa'),
              'w') as fh:
        fh.write('H\tVN:Z:1.0\n')
        for seg in SEGMENTS:
            fh.write('S\t%s\tACGTACGTAC\n' % seg)
        for a, sa, b, sb in LINKS:
            fh.write('L\t%s\t%s\t%s\t%s\t55M\n' % (a, sa, b, sb))
    with open(os.path.join(where, 'contigs.paths'), 'w') as fh:
        for name, path in PATHS:
            fh.write('%s\n%s\n' % (name, path))
            rev = ','.join(reversed(
                [t[:-1] + ('-' if t[-1] == '+' else '+')
                 for t in path.split(',')]))
            fh.write("%s'\n%s\n" % (name, rev))
    with open(os.path.join(where, 'contigs.fasta'), 'w') as fh:
        for name, _ in PATHS:
            fh.write('>%s\nACGTACGTACGTACGT\n' % name)
    return where


def main():
    failures = 0

    def report(ok, text):
        nonlocal failures
        print(('PASS  ' if ok else 'FAIL  ') + text)
        failures += 0 if ok else 1

    tmp = tempfile.mkdtemp(prefix='magmaker_circ_',
                           dir=os.environ.get('TMPDIR'))
    try:
        # ---- 1 and 2: the extractor
        d = build_spades(os.path.join(tmp, 'spades_out'))
        out = os.path.join(tmp, 'circ')
        res = subprocess.run(
            [sys.executable, SCRIPT, '--spades-dir', d, '--out', out,
             '--assembler', 'metaspades', '--sample', 'John'],
            capture_output=True, text=True)
        report(res.returncode == 0, 'the extractor runs')
        if res.returncode != 0:
            print(res.stdout + res.stderr)

        rows = {}
        if os.path.exists(out + '.tsv'):
            with open(out + '.tsv') as fh:
                cols = fh.readline().rstrip('\n').split('\t')
                for line in fh:
                    r = dict(zip(cols, line.rstrip('\n').split('\t')))
                    rows[r['Contig']] = r
        report(len(rows) == 4, 'one row per contig (%d)' % len(rows))
        if rows:
            report(rows['NODE_1_length_1000_cov_10.0']['Circular'] == 'yes'
                   and rows['NODE_1_length_1000_cov_10.0']['Evidence']
                   == 'self_link', 'a self-loop is circular')
            report(rows['NODE_2_length_2000_cov_11.0']['Circular'] == 'yes'
                   and rows['NODE_2_length_2000_cov_11.0']['Evidence']
                   == 'path_closes', 'a closed multi-edge path is circular')
            report(rows['NODE_3_length_3000_cov_12.0']['Circular'] == 'no'
                   and rows['NODE_3_length_3000_cov_12.0']['Evidence']
                   == 'no_closing_link',
                   'an open path says no_closing_link, not linear')
            report(rows['NODE_4_length_4000_cov_13.0']['Circular'] == 'yes',
                   'a link written in reverse complement still closes')
            report(all(r['Assembler'] == 'metaspades' and r['Sample'] == 'John'
                       for r in rows.values()),
                   'assembler and sample are on every row')
            text = open(out + '_params.txt').read()
            report('CIRCULAR: 3 of 4' in text,
                   'the count carries its denominator')

        # ---- 3: temp() on the graph and the paths
        smk = open(os.path.join(REPO_ROOT,
                                'resources/snakefiles/assemble.smk')).read()
        block = re.search(r'rule metaspades:(.*?)(?=\nrule )', smk, re.S)
        body = block.group(1) if block else ''
        report('temp("output/assemble/metaspades/'
               '{sample}.assembly_graph.gfa")' in body,
               'metaspades declares the graph as temp()')
        report('temp("output/assemble/metaspades/{sample}.contigs.paths")'
               in body, 'and contigs.paths as temp()')

        # ---- 5 and 6: the DAG request, and the flag is gone
        report('"output/assemble/assembly_circularity.tsv"' in open(
            os.path.join(REPO_ROOT,
                         'resources/snakefiles/Snakefile.smk')).read(),
            'rule all asks for assembly_circularity.tsv')
        report('keep_assembly_graph' not in open(
            os.path.join(REPO_ROOT, 'resources/config/config.yaml')).read(),
            'the keep_assembly_graph flag is gone')

        # ---- 4: a dry run plans the rule, so the graph has a consumer
        if shutil.which('snakemake'):
            work = os.path.join(tmp, 'work')
            os.makedirs(work)
            os.symlink(os.path.join(REPO_ROOT, 'resources'),
                       os.path.join(work, 'resources'))
            open(os.path.join(work, 'host.fna'), 'w').write('>c1\nACGT\n')
            meta = os.path.join(work, 'metadata.txt')
            with open(meta, 'w') as fh:
                fh.write('Sample\tSequencing_Run\tPlatform\tR1_fp\tR2_fp\n')
                fh.write('John\tRun_1\tillumina\t'
                         'resources/test/test_reads/John_R1.fastq.gz\t'
                         'resources/test/test_reads/John_R2.fastq.gz\n')
            over = os.path.join(work, 'over.yaml')
            with open(over, 'w') as fh:
                # metaspades is commented out in the shipped config, so the
                # default run has no SPAdes assembly and no graph to parse.
                # The WF18 arms enable it, which is the case being tested.
                yaml.safe_dump(
                    {'metadata': meta,
                     'assemblers': ['megahit', 'metaspades'],
                     'host_filter': {'boardercollie': False,
                                     'genome': os.path.join(work, 'host.fna'),
                                     'db_dir': work}}, fh)
            p = subprocess.run(
                ['snakemake', 'output/assemble/assembly_circularity.tsv',
                 '-s', os.path.join(REPO_ROOT, 'Snakefile'), '-n',
                 '--cores', '1', '-d', work,
                 '--configfile', os.path.join(REPO_ROOT, 'config.yaml'),
                 over], capture_output=True, text=True)
            text = p.stdout + p.stderr
            report('assembly_graph_circularity' in text,
                   'a dry run plans assembly_graph_circularity, so the graph '
                   'has a consumer')
            if 'assembly_graph_circularity' not in text:
                print(text[-2500:])
        else:
            print('SKIP  dry run (needs snakemake on PATH)')
    finally:
        shutil.rmtree(tmp)

    print('\n%d failure(s)' % failures)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
