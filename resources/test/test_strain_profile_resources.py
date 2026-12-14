#!/usr/bin/env python3
"""inStrain profile reserves enough memory for a large reference.

inStrain's memory scales with the number of scaffolds it keeps after
coverage filtering, and so with the size of the dereplicated reference
rather than with the sample.

On WF18_Vervet_All (2026-12-14), a reference of 2,291 dereplicated genomes,
4.2 Gbp in 563,264 scaffolds, the previous 64 GB default killed 36 of the
first 165 profiles OUT_OF_MEMORY, each after 1 to 4 hours. sacct recorded
MaxRSS 66,130,008 KiB (63.1 GiB) against a 62.5 GiB request, so the jobs
died pinned at the ceiling. Reprofiled at 256 GB there were no failures.

Three checks:
  1. A dry run of Snakefile-strain plans instrain_profile with
     mem_mb.instrain_profile from config.yaml.
  2. config.yaml carries both instrain_profile and instrain_profile_max, so
     a retry can ask for more.
  3. The first attempt exceeds the MaxRSS that was actually killed. This is
     the check that fails if the default is ever lowered back under the
     measured evidence.

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_strain_profile_resources.py
"""

import os
import re
import shutil
import sys
import tempfile

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from test_strain_instrain import (  # noqa: E402
    REPO_ROOT, install_stubs, snakemake)
from test_strain_table import make_run, write_table  # noqa: E402

# sacct MaxRSS of the jobs that were killed, in MB. The first attempt must
# ask for more than this, or the same failure recurs.
KILLED_AT_MB = 66130008 // 1024          # 64580 MB


def planned_profile_mem():
    """in : nothing; builds a small strain set
       out: (returncode, planned mem_mb for instrain_profile or None, output)
    """
    tmp = tempfile.mkdtemp(prefix='magmaker_strain_mem_',
                           dir=os.environ.get('TMPDIR'))
    try:
        stub_dir = install_stubs(os.path.join(tmp, 'stubs'))
        run_a = make_run(tmp, 'runA', ['s1', 's2'],
                         [('MAG_0001', 's1', 'megahit', 99.0, 1.0, 'HQ',
                           'True'),
                          ('MAG_0002', 's2', 'megahit', 98.0, 1.0, 'HQ',
                           'True')])
        work = os.path.join(tmp, 'work')
        os.makedirs(work)
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(work, 'resources'))
        table = write_table(os.path.join(tmp, 'strain.tsv'), [
            ['S', 'pe_one', 'A', run_a, 's1', 'illumina', 'megahit',
             'v1', 'infant', 'Day7', '1'],
            ['S', 'pe_two', 'A', run_a, 's2', 'illumina', 'megahit',
             'v2', 'mother', 'Day7', '1'],
        ])
        cfg = {'table': table, 'outdir': 'output/strain'}
        code, out = snakemake(work, ['strain_all', '-n', '-p'], cfg, stub_dir)
        m = re.search(r'rule instrain_profile:.*?resources: ([^\n]*)', out,
                      re.S)
        mem = None
        if m:
            got = re.search(r'mem_mb=(\d+)', m.group(1))
            mem = int(got.group(1)) if got else None
        return code, mem, out
    finally:
        shutil.rmtree(tmp)


def main():
    if not shutil.which('snakemake'):
        sys.exit('Needs snakemake on PATH')

    with open(os.path.join(REPO_ROOT, 'config.yaml')) as fh:
        config = yaml.safe_load(fh)
    mem_cfg = config.get('mem_mb', {})
    configured = mem_cfg.get('instrain_profile')
    cap = mem_cfg.get('instrain_profile_max')

    failures = 0

    ok = configured is not None
    print(('PASS  ' if ok else 'FAIL  ')
          + 'config.yaml sets mem_mb.instrain_profile (%s)' % configured)
    failures += 0 if ok else 1

    ok = cap is not None and configured is not None and cap > configured
    print(('PASS  ' if ok else 'FAIL  ')
          + 'config.yaml sets a higher instrain_profile_max, so a retry can '
            'ask for more (%s)' % cap)
    failures += 0 if ok else 1

    ok = configured is not None and configured > KILLED_AT_MB
    print(('PASS  ' if ok else 'FAIL  ')
          + 'the first attempt (%s MB) exceeds the %s MB MaxRSS that was '
            'killed' % (configured, KILLED_AT_MB))
    failures += 0 if ok else 1

    code, mem, out = planned_profile_mem()
    ok = code == 0 and mem == configured
    print(('PASS  ' if ok else 'FAIL  ')
          + 'a dry run plans instrain_profile with mem_mb=%s (got %s)'
          % (configured, mem))
    failures += 0 if ok else 1
    if not ok:
        print(out[-3000:])

    print('\n%d failure(s)' % failures)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
