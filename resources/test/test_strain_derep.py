#!/usr/bin/env python3
"""Dereplication of a strain set: genomeInfo.csv and the dRep rule.

Checks:
  1. genomeInfo.csv has dRep's documented columns, one row per staged MAG,
     and the `genome` field is the staged FILE NAME, not a path.
  2. Its completeness and contamination come from mag_summary.tsv, and a
     value that is not a number is an error rather than a default.
  3. A set where mag_filters leave no MAGs fails instead of dereplicating
     nothing.
  4. The dRep command line Snakemake builds carries the configured
     thresholds, --genomeInfo, and dRep's own quality filters turned off.
  5. The rule runs end to end against a stub dRep, writes derep_params.txt
     with the parameters and both counts, and clears a stale work directory
     first so a retry is not poisoned by a failed attempt.

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_strain_derep.py
"""

import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO_ROOT, 'resources/scripts'))
sys.path.insert(0, os.path.join(REPO_ROOT, 'resources/test'))

import strain_table as st                          # noqa: E402
from test_strain_table import make_run, write_table  # noqa: E402

# A stub that writes the outputs dRep would, so the rule's own logic (work
# directory handling, the parameter record, the counts) is tested without
# installing dRep. It also records the command line it was given.
#
# The stub answers -h and --version the way dRep 3.6.1 really does, which is
# the point of these two branches. dRep has NO --version flag: it exits 1
# with "unrecognized arguments" and prints its version only in the banner of
# its own help. An earlier stub answered --version with a version string,
# which made this test agree with the rule's wrong assumption instead of
# testing it, and the version capture failed silently on the real tool: all
# three WF18 vervet references recorded dRep's usage error in
# derep_params.txt where the version belonged.
STUB_DREP = r'''#!/bin/bash
set -euo pipefail
if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
  printf '\n                ...::: dRep v3.6.1 (stub) :::...\n\n'
  exit 0
fi
if [[ "${1:-}" == "--version" ]]; then
  echo "usage: dRep [-h] {dereplicate,compare,check_dependencies} ..." >&2
  echo "dRep: error: unrecognized arguments: --version" >&2
  exit 1
fi
echo "$@" > "$STUB_DREP_ARGS"
shift                      # drop "dereplicate"
WORK="$1"; shift
mkdir -p "$WORK/dereplicated_genomes" "$WORK/data_tables"
# Keep one genome per two inputs, so the output count differs from the input
# count and a test can tell them apart.
i=0
for g in $(ls "$STUB_DREP_MAGS"/*.fa); do
  if (( i % 2 == 0 )); then cp "$g" "$WORK/dereplicated_genomes/"; fi
  i=$((i + 1))
done
echo "genome,secondary_cluster" > "$WORK/data_tables/Cdb.csv"
echo "cluster,genome" > "$WORK/data_tables/Wdb.csv"
'''


def make_set(tmp, mags, name='SetX'):
    """in : staging root and a list of MAG tuples
       out: (work dir, strain config dict, strain table rows)"""
    run = make_run(tmp, 'runA', ['s1'], mags)
    work = os.path.join(tmp, 'work')
    os.makedirs(work, exist_ok=True)
    link = os.path.join(work, 'resources')
    if not os.path.exists(link):
        os.symlink(os.path.join(REPO_ROOT, 'resources'), link)
    table = write_table(os.path.join(tmp, 'strain.tsv'), [
        [name, 'sample_one', 'A', run, 's1', 'illumina', 'megahit',
         'v1', 'g1', 'T1', '1'],
    ])
    rows = st.read_strain_table(table)
    return work, {'table': table, 'outdir': 'output/strain'}, rows


def snakemake(workdir, args, strain, extra_path=None):
    """in : working directory, targets and flags, strain config, PATH prefix
       out: (returncode, combined output)

    Targets go before --configfile and --config: both take any number of
    values and would otherwise swallow them."""
    env = dict(os.environ)
    if extra_path:
        env['PATH'] = extra_path + os.pathsep + env['PATH']
    cmd = ['snakemake'] + args + [
        '--snakefile', os.path.join(REPO_ROOT, 'Snakefile-strain'),
        '-d', workdir, '--cores', '4',
        '--configfile', os.path.join(REPO_ROOT, 'config.yaml'),
        '--config', 'strain=' + json.dumps(strain)]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    return p.returncode, p.stdout + p.stderr


def main():
    if not shutil.which('snakemake'):
        sys.exit("Needs snakemake on PATH")
    tmp = tempfile.mkdtemp(prefix='magmaker_derep_', dir=os.environ.get('TMPDIR'))
    failures = 0
    try:
        mags = [('MAG_0001', 's1', 'megahit', 99.5, 0.9, 'HQ', 'True'),
                ('MAG_0002', 's1', 'megahit', 88.25, 4.5, 'MQ', 'True'),
                ('MAG_0003', 's1', 'megahit', 60.0, 1.0, 'MQ', 'True'),
                ('MAG_0004', 's1', 'megahit', 95.0, 2.0, 'HQ', 'True')]
        work, cfg, rows = make_set(tmp, mags)

        # 1 and 2: genomeInfo.csv contents.
        records, _ = st.select_mag_records(rows, {})
        info = os.path.join(tmp, 'genomeInfo.csv')
        n = st.write_genome_info(info, records)
        with open(info) as fh:
            lines = [ln.strip() for ln in fh if ln.strip()]
        ok = (n == 4 and lines[0] == 'genome,completeness,contamination'
              and len(lines) == 5)
        print(('PASS  ' if ok else 'FAIL  ')
              + 'genomeInfo.csv has dRep\'s columns and one row per MAG '
                '(%d rows)' % (len(lines) - 1))
        failures += 0 if ok else 1

        body = dict((ln.split(',')[0], ln.split(',')[1:]) for ln in lines[1:])
        ok = ('A__MAG_0001.fa' in body
              and body['A__MAG_0001.fa'] == ['99.5', '0.9']
              and body['A__MAG_0002.fa'] == ['88.25', '4.5']
              and all('/' not in name for name in body))
        print(('PASS  ' if ok else 'FAIL  ')
              + 'quality comes from mag_summary.tsv and genome is a bare '
                'file name')
        failures += 0 if ok else 1

        bad_run = make_run(tmp, 'runBad', ['u1'],
                           [('MAG_0001', 'u1', 'megahit', 'NA', 1.0, 'HQ',
                             'True')])
        bad_rows = st.read_strain_table(write_table(
            os.path.join(tmp, 'bad.tsv'),
            [['S', 'u1', 'C', bad_run, 'u1', 'illumina', 'megahit',
              'v', 'g', '', '1']]))
        bad_records, _ = st.select_mag_records(bad_rows, {})
        try:
            st.write_genome_info(os.path.join(tmp, 'bad.csv'), bad_records)
            print('FAIL  a non-numeric Completeness is an error, not a default'
                  ': no error raised')
            failures += 1
        except st.StrainTableError as exc:
            ok = 'not a number' in str(exc) and 'MAG_0001' in str(exc)
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'a non-numeric Completeness is an error, not a default')
            failures += 0 if ok else 1

        # 3: no MAGs left means failure, not an empty reference.
        code, out = snakemake(
            work, [os.path.join('output/strain/SetX/genomeInfo.csv')],
            dict(cfg, mag_filters={'min_completeness': 99.9,
                                   'max_contamination': 0.0}))
        ok = code != 0 and 'no MAGs passed mag_filters' in out
        print(('PASS  ' if ok else 'FAIL  ')
              + 'filters that leave no MAGs fail the set')
        failures += 0 if ok else 1

        # 4: the planned dRep command line.
        code, out = snakemake(work, ['dereplicate_strain_all', '-n', '-p'],
                              dict(cfg, derep={'secondary_ani': 0.98,
                                               's_algorithm': 'ANImf'}))
        wanted = ['--genomeInfo', '-sa 0.98', '--S_algorithm ANImf',
                  '-comp 0', '-con 100', '-pa 0.9', '-nc 0.1', '-l 50000']
        absent = [w for w in wanted if w not in out]
        ok = code == 0 and not absent
        print(('PASS  ' if ok else 'FAIL  ')
              + 'the dRep command line carries the configured thresholds and '
                'dRep\'s own filters off%s'
                % ('' if ok else '; missing %s' % absent))
        failures += 0 if ok else 1
        if not ok:
            print(out[-2500:])

        # 5: end to end against the stub, including a stale work directory.
        stub_dir = os.path.join(tmp, 'stub')
        os.makedirs(stub_dir, exist_ok=True)
        stub = os.path.join(stub_dir, 'dRep')
        with open(stub, 'w') as fh:
            fh.write(STUB_DREP)
        os.chmod(stub, os.stat(stub).st_mode | stat.S_IEXEC | stat.S_IXGRP
                 | stat.S_IXOTH)
        args_file = os.path.join(tmp, 'stub_args.txt')
        os.environ['STUB_DREP_ARGS'] = args_file
        os.environ['STUB_DREP_MAGS'] = os.path.join(
            work, 'output/strain/SetX/mags')

        stale = os.path.join(work, 'output/strain/SetX/derep')
        os.makedirs(stale, exist_ok=True)
        with open(os.path.join(stale, 'LEFTOVER_FROM_A_FAILED_RUN'), 'w') as fh:
            fh.write('x')

        code, out = snakemake(work, ['dereplicate_strain_all'], cfg,
                              extra_path=stub_dir)
        params_txt = os.path.join(work, 'output/strain/SetX/derep_params.txt')
        ok = code == 0 and os.path.exists(params_txt)
        print(('PASS  ' if ok else 'FAIL  ')
              + 'the rule runs end to end against a stub dRep')
        failures += 0 if ok else 1
        if not ok:
            print(out[-3000:])

        if os.path.exists(params_txt):
            text = open(params_txt).read()
            ok = ('staged MAGs (input): 4' in text
                  and 'dereplicated genomes (output): 2' in text
                  and 'genomeInfo rows: 4' in text
                  and 'secondary_ani (-sa): 0.95' in text
                  and 'dRep did not run CheckM' in text
                  # The version, not dRep's usage error in its place.
                  and 'dRep: dRep v3.6.1' in text
                  and 'unrecognized arguments' not in text)
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'derep_params.txt records the parameters, both counts and '
                    'the dRep version')
            failures += 0 if ok else 1
            if not ok:
                print(text)

            ok = not os.path.exists(
                os.path.join(stale, 'LEFTOVER_FROM_A_FAILED_RUN'))
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'a stale dRep work directory is cleared before the run')
            failures += 0 if ok else 1

            derep_genomes = os.path.join(stale, 'dereplicated_genomes')
            ok = os.path.isdir(derep_genomes) and os.path.exists(
                os.path.join(stale, 'data_tables/Cdb.csv'))
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'dereplicated_genomes/ and data_tables/Cdb.csv are the '
                    'declared outputs')
            failures += 0 if ok else 1

        print('\n%d failure(s)' % failures)
        return 1 if failures else 0
    finally:
        for key in ('STUB_DREP_ARGS', 'STUB_DREP_MAGS'):
            os.environ.pop(key, None)
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main())
