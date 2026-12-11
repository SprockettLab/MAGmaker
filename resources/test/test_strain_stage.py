#!/usr/bin/env python3
"""Snakefile-strain stages a set end to end, and refuses a broken one.

Checks, by running Snakemake on a fake pair of runs:
  1. Snakefile-strain parses and plans stage_strain_all.
  2. A real run creates the symlinks, they resolve, and the manifest names
     every source path.
  3. A set whose source file is missing FAILS rather than staging silently.
  4. Snakefile-strain refuses to run with no strain table configured.
  5. Neither Snakefile nor Snakefile-bin can reach the strain rules, so no arm
     starts a strain analysis as a side effect.

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_strain_stage.py
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO_ROOT, 'resources/test'))

from test_strain_table import make_run, write_table   # noqa: E402


def snakemake(workdir, args, strain=None):
    """in : working directory, extra snakemake args, optional strain config
       out: (returncode, combined output)"""
    # Both --configfile and --config take any number of values, so the
    # targets go FIRST or those flags swallow them.
    cmd = ['snakemake'] + args + [
        '--snakefile', os.path.join(REPO_ROOT, 'Snakefile-strain'),
        '-d', workdir, '--cores', '1',
        '--configfile', os.path.join(REPO_ROOT, 'config.yaml')]
    if strain is not None:
        cmd += ['--config', 'strain=' + json.dumps(strain)]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main():
    if not shutil.which('snakemake'):
        sys.exit("Needs snakemake on PATH")
    tmp = tempfile.mkdtemp(prefix='magmaker_strain_e2e_',
                           dir=os.environ.get('TMPDIR'))
    failures = 0
    try:
        run_a = make_run(tmp, 'runA', ['s1', 's2'],
                         [('MAG_0001', 's1', 'megahit', 99.0, 1.0, 'HQ', 'True'),
                          ('MAG_0002', 's1', 'megahit', 40.0, 2.0, 'LQ', 'True'),
                          ('MAG_0003', 's2', 'megahit', 95.0, 1.0, 'HQ', 'True')])
        run_b = make_run(tmp, 'runB', ['t1'],
                         [('MAG_0001', 't1', 'flye', 97.0, 1.0, 'HQ', 'True')],
                         platform='ont')
        work = os.path.join(tmp, 'work')
        os.makedirs(work)
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(work, 'resources'))

        table = write_table(os.path.join(tmp, 'strain.tsv'), [
            ['SetX', 'infant_d7', 'A', run_a, 's1', 'illumina', 'megahit',
             'v1', 'infant', 'Day7', '1'],
            ['SetX', 'mother_d7', 'A', run_a, 's2', 'illumina', 'megahit',
             'v2', 'mother', 'Day7', '1'],
            ['SetX', 'infant_lr', 'B', run_b, 't1', 'ont', 'flye',
             'v1', 'infant', 'Day7', '1'],
        ])
        cfg = {'table': table, 'outdir': 'output/strain',
               'mag_filters': {'min_completeness': 50}}

        code, out = snakemake(work, ['stage_strain_all', '-n', '-p'], cfg)
        ok = code == 0 and 'stage_strain_set' in out
        print(('PASS  ' if ok else 'FAIL  ')
              + 'Snakefile-strain plans stage_strain_all')
        failures += 0 if ok else 1
        if not ok:
            print(out[-2500:])

        code, out = snakemake(work, ['stage_strain_all'], cfg)
        base = os.path.join(work, 'output/strain/SetX')
        manifest = os.path.join(base, 'manifest.tsv')
        ok = code == 0 and os.path.exists(manifest)
        print(('PASS  ' if ok else 'FAIL  ') + 'staging run succeeds')
        failures += 0 if ok else 1
        if not ok:
            print(out[-3000:])

        if os.path.exists(manifest):
            reads = sorted(os.listdir(os.path.join(base, 'reads')))
            mags = sorted(os.listdir(os.path.join(base, 'mags')))
            want_reads = ['infant_d7.R1.fastq.gz', 'infant_d7.R2.fastq.gz',
                          'infant_lr.ont.fastq.gz', 'mother_d7.R1.fastq.gz',
                          'mother_d7.R2.fastq.gz']
            want_mags = ['A__MAG_0001.fa', 'A__MAG_0003.fa', 'B__MAG_0001.fa']
            ok = reads == want_reads and mags == want_mags
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'staged names: reads %s, mags %s' % (reads, mags))
            failures += 0 if ok else 1

            # Reads are symlinks (streamed once); MAG FASTAs are real copies,
            # because dRep reads them repeatedly and concurrently and doing
            # that through symlinks onto network storage has stalled it.
            read_paths = [os.path.join(base, 'reads', f)
                          for f in os.listdir(os.path.join(base, 'reads'))]
            mag_paths = [os.path.join(base, 'mags', f)
                         for f in os.listdir(os.path.join(base, 'mags'))]
            ok = (read_paths and all(os.path.islink(p) for p in read_paths)
                  and all(os.path.exists(os.path.realpath(p))
                          for p in read_paths))
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'every staged read is a symlink that resolves (%d)'
                    % len(read_paths))
            failures += 0 if ok else 1

            ok = (mag_paths and not any(os.path.islink(p) for p in mag_paths)
                  and all(os.path.isfile(p) and os.path.getsize(p) > 0
                          for p in mag_paths))
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'every staged MAG is a real copy with content (%d)'
                    % len(mag_paths))
            failures += 0 if ok else 1

            # Re-staging must replace the copies, not refuse them.
            code2, out2 = snakemake(
                work, ['stage_strain_all', '--forcerun', 'stage_strain_set'],
                cfg)
            ok = code2 == 0
            print(('PASS  ' if ok else 'FAIL  ')
                  + 're-staging replaces the MAG copies it made')
            failures += 0 if ok else 1
            if not ok:
                print(out2[-2000:])

            with open(manifest) as fh:
                text = fh.read()
            body = [ln for ln in text.splitlines()
                    if ln and not ln.startswith('#')
                    and not ln.startswith('Staged_Path')]
            ok = (len(body) == 8 and run_a in text and run_b in text
                  and 'MAGs: 4 considered, 3 staged, 1 filtered out' in text
                  and text.count('\tlink\n') == 5
                  and text.count('\tcopy\n') == 3)
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'manifest lists 8 entries, 5 linked and 3 copied, with '
                    'the filter counts (%d rows)' % len(body))
            failures += 0 if ok else 1

        # A missing source must fail the stage. Removing R2 of a row declared
        # `illumina` is the case that matters: before Platform said what to
        # expect, that silently became a single-end sample.
        os.remove(os.path.join(run_a,
                               'output/qc/host_filter/nonhost/s2.R2.fastq.gz'))
        work2 = os.path.join(tmp, 'work2')
        os.makedirs(work2)
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(work2, 'resources'))
        code, out = snakemake(work2, ['stage_strain_all'], cfg)
        ok = code != 0 and 'do not exist' in out
        print(('PASS  ' if ok else 'FAIL  ')
              + 'a missing source file fails the stage')
        failures += 0 if ok else 1
        if not ok:
            print(out[-2000:])

        # No table configured: refuse.
        code, out = snakemake(work2, ['stage_strain_all', '-n'],
                              {'table': '', 'outdir': 'output/strain'})
        ok = code != 0 and 'needs a table' in out
        print(('PASS  ' if ok else 'FAIL  ')
              + 'no strain table configured is refused')
        failures += 0 if ok else 1

        # The strain rules must be unreachable from the other entry points,
        # and run_magmaker.sh must never invoke them. Checked statically: a
        # dry run of Snakefile needs a full sample sheet and would fail for
        # unrelated reasons, which would make the check pass for the wrong
        # reason.
        for name in ('Snakefile', 'Snakefile-bin'):
            with open(os.path.join(REPO_ROOT, name)) as fh:
                text = fh.read()
            ok = 'strain.smk' not in text and 'Snakefile-strain' not in text
            print(('PASS  ' if ok else 'FAIL  ')
                  + '%s does not include the strain track' % name)
            failures += 0 if ok else 1
        with open(os.path.join(REPO_ROOT, 'run_magmaker.sh')) as fh:
            launcher = fh.read()
        ok = 'Snakefile-strain' not in launcher
        print(('PASS  ' if ok else 'FAIL  ')
              + 'run_magmaker.sh never invokes Snakefile-strain')
        failures += 0 if ok else 1

        print('\n%d failure(s)' % failures)
        return 1 if failures else 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main())
