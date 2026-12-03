#!/usr/bin/env python3
"""assembly_stats.tsv: requested by rule all, covering every assembly.

Two samples, John and Paul, with short and long reads; MEGAHIT, flye and
hybrid metaSPAdes on, Paul excluded from flye (the workspace of
test_long_read_assembler_exclude.py).
  - Stage 1 dry run (`all`): merge_assembly_stats is planned, and QUAST is
    planned for exactly the assemblies the run builds: megahit John and
    Paul, flye John only, metaspades_hybrid John and Paul.
  - merge_assembly_stats run for real on hand-written QUAST output: one row
    per assembly; statistics from report.tsv where QUAST wrote one, and a
    row with quast_status = report.txt's first line where it failed or
    wrote nothing. Before this, such samples were silently left out.

Needs snakemake (with scikit-bio) on PATH. Run from the repository root:

    python3 resources/test/test_assembly_stats.py
"""

import csv
import os
import re
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_long_read_assembler_exclude as lr  # noqa: E402

FAILURES = []


def check(name, condition, detail=''):
    print(("PASS  " if condition else "FAIL  ") + name)
    if not condition:
        FAILURES.append(name)
        if detail:
            print("      " + str(detail)[-1500:])


def planned_pairs(out, rule):
    """(assembler, sample) pairs a printed dry run plans `rule` for."""
    found = set()
    for block in re.split(r"\n(?=\[[^\]]+\]\n(?:local)?rule )", out):
        m = re.match(r"\s*\[[^\]]+\]\n(?:local)?rule (\w+):", block)
        if m and m.group(1) == rule:
            w = re.search(r"^\s*wildcards: (.*)$", block, re.M)
            if w:
                d = dict(kv.split('=', 1) for kv in w.group(1).split(', '))
                found.add((d.get('assembler'), d.get('sample')))
    return found


def main():
    if not shutil.which('snakemake'):
        sys.exit("Needs snakemake on PATH")

    tmp, over = lr.workdir(['Paul'])
    rc, out = lr.snakemake(tmp, over, 'all', '-n')
    check("stage 1 plans", rc == 0, out)
    if rc == 0:
        check("merge_assembly_stats is planned by rule all",
              re.search(r"^(local)?rule merge_assembly_stats:", out, re.M) is not None)
        want = {('megahit', 'John'), ('megahit', 'Paul'), ('flye', 'John'),
                ('metaspades_hybrid', 'John'), ('metaspades_hybrid', 'Paul')}
        got = planned_pairs(out, 'quast')
        check("QUAST planned for every assembly built, and only those", got == want,
              f"planned {sorted(got)}, expected {sorted(want)}")
    shutil.rmtree(tmp)

    # merge_assembly_stats for real, on hand-written QUAST output.
    tmp, over = lr.workdir(['Paul'])
    reports = {
        ('megahit', 'John'): ('ok', '10', '1500'),
        ('megahit', 'Paul'): ('QUAST failed for Paul (megahit); see output/logs/x.log', None, None),
        ('flye', 'John'): ('ok', '3', '250000'),
        ('metaspades_hybrid', 'John'): ('ok', '7', '9000'),
        ('metaspades_hybrid', 'Paul'): ('', None, None),
    }
    for (a, s), (status, n, n50) in reports.items():
        d = os.path.join(tmp, 'output', 'assemble', a, 'quast', s)
        os.makedirs(d)
        with open(os.path.join(d, 'report.txt'), 'w') as fh:
            fh.write('' if status in ('ok', '') else status + '\n')
            if status == 'ok':
                fh.write('All statistics are based on contigs\n')
        if status == 'ok':
            with open(os.path.join(d, 'report.tsv'), 'w') as fh:
                fh.write(f'Assembly\t{s}.contigs\n# contigs\t{n}\nN50\t{n50}\n')
    rc, out = lr.snakemake(tmp, over, 'output/assemble/assembly_stats.tsv',
                           '--allowed-rules', 'merge_assembly_stats',
                           '--rerun-triggers', 'mtime')
    table = os.path.join(tmp, 'output/assemble/assembly_stats.tsv')
    check("merge_assembly_stats runs", rc == 0 and os.path.exists(table), out)
    if rc == 0 and os.path.exists(table):
        with open(table) as fh:
            rows = {(r['assembler'], r['sample']): r for r in csv.DictReader(fh, delimiter='\t')}
        check("one row per assembly (5), failed ones included", set(rows) == set(reports),
              sorted(rows))
        check("first three columns are sample, assembler, quast_status",
              open(table).readline().split('\t')[:3] == ['sample', 'assembler', 'quast_status'])
        check("statistics carried where QUAST wrote report.tsv",
              rows[('flye', 'John')]['N50'] == '250000'
              and rows[('megahit', 'John')]['# contigs'] == '10'
              and rows[('flye', 'John')]['quast_status'] == 'ok',
              rows.get(('flye', 'John')))
        check("failed QUAST row carries report.txt's message, no statistics",
              rows[('megahit', 'Paul')]['quast_status'].startswith('QUAST failed for Paul')
              and rows[('megahit', 'Paul')]['N50'] == '',
              rows.get(('megahit', 'Paul')))
        check("empty report.txt is named as such",
              rows[('metaspades_hybrid', 'Paul')]['quast_status'].startswith('no report.tsv'),
              rows.get(('metaspades_hybrid', 'Paul')))
        log = os.path.join(tmp, 'output/logs/assemble/merge_assembly_stats.log')
        check("log counts assemblies with and without QUAST output",
              os.path.exists(log) and open(log).read().startswith(
                  '5 assemblies; QUAST report.tsv for 3; without: 2'),
              open(log).read() if os.path.exists(log) else 'no log')
    shutil.rmtree(tmp)

    print()
    print(f"{len(FAILURES)} failure(s)")
    sys.exit(1 if FAILURES else 0)


if __name__ == '__main__':
    main()
