#!/usr/bin/env python3
"""quast reserves its own memory, and the request grows with each retry.

At the flat 8 GB profile default, QUAST on a 975 Mbp hybrid assembly
(WF18_Sprockett_2026 v2193, 2026-12-10) was killed OUT_OF_MEMORY on all
three attempts, because every retry asked for the same 8 GB.

Two checks:
  1. A dry run of the main Snakefile plans the quast job with
     mem_mb.quast from config.yaml (16000).
  2. The memory callable the rule uses returns 16000, 32000 and 48000 for
     attempts 1, 2 and 3, and stops at mem_mb.quast_max (64000).

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_quast_resources.py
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


def planned_quast_resources():
    """in : nothing; builds a one-sample test directory
       out: (returncode, resources line of the planned quast job or None, output)"""
    tmp = tempfile.mkdtemp(prefix='magmaker_quast_mem_', dir=os.environ.get('TMPDIR'))
    os.symlink(os.path.join(REPO_ROOT, 'resources'), os.path.join(tmp, 'resources'))
    os.makedirs(os.path.join(tmp, 'output/assemble/megahit'))
    with open(os.path.join(tmp, 'output/assemble/megahit/John.contigs.fasta'), 'w') as fh:
        fh.write('>c1\nACGTACGTACGGTTAACCGG\n')
    open(os.path.join(tmp, 'host.fna'), 'w').write('>c1\nACGTACGTACGGTTAACCGG\n')
    meta = os.path.join(tmp, 'metadata.txt')
    with open(meta, 'w') as fh:
        fh.write('Sample\tSequencing_Run\tPlatform\tR1_fp\tR2_fp\n')
        fh.write('John\tRun_1\tillumina\tresources/test/test_reads/John_R1.fastq.gz\t'
                 'resources/test/test_reads/John_R2.fastq.gz\n')
    over = os.path.join(tmp, 'over.yaml')
    with open(over, 'w') as fh:
        yaml.safe_dump({'metadata': meta,
                        'host_filter': {'boardercollie': False,
                                        'genome': os.path.join(tmp, 'host.fna'), 'db_dir': tmp}}, fh)
    p = subprocess.run(['snakemake', 'output/assemble/megahit/quast/John/report.txt',
                        '-s', os.path.join(REPO_ROOT, 'Snakefile'), '-n', '-p',
                        '--cores', '1', '-d', tmp,
                        '--configfile', os.path.join(REPO_ROOT, 'config.yaml'), over],
                       capture_output=True, text=True)
    out = p.stdout + p.stderr
    shutil.rmtree(tmp)
    m = re.search(r'rule quast:.*?resources: ([^\n]*)', out, re.S)
    return p.returncode, (m.group(1) if m else None), out


def escalation_values():
    """in : nothing
       out: memory for attempts 1-5 from the rule's own callable and config

    Loads mem_escalate from common.smk (the function is plain Python) with
    config.yaml's mem_mb block, so the numbers come from the code the rule
    runs, not from a copy of it."""
    with open(os.path.join(REPO_ROOT, 'resources/config/config.yaml')) as fh:
        config = yaml.safe_load(fh)
    src = open(os.path.join(REPO_ROOT, 'resources/snakefiles/common.smk')).read()
    m = re.search(r'^def mem_escalate\(.*?^    return _resolve\n', src, re.S | re.M)
    if m is None:
        sys.exit("mem_escalate not found in common.smk")
    scope = {'config': config}
    exec(m.group(0), scope)
    resolve = scope['mem_escalate']('quast', base_default=16000)
    return [resolve(None, attempt) for attempt in range(1, 6)]


def main():
    if not shutil.which('snakemake'):
        sys.exit("Needs snakemake on PATH")
    failures = 0

    code, res, out = planned_quast_resources()
    ok = code == 0 and res is not None and re.search(r'\bmem_mb=16000\b', res)
    print(("PASS  " if ok else "FAIL  ") + "quast plans with mem_mb=16000 on attempt 1"
          + ("" if res is None else " (planned: %s)" % res))
    if not ok:
        failures += 1
        print(out[-2000:])

    got = escalation_values()
    want = [16000, 32000, 48000, 64000, 64000]
    ok = got == want
    print(("PASS  " if ok else "FAIL  ")
          + "quast memory by attempt 1-5: %s (want %s)" % (got, want))
    failures += 0 if ok else 1

    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
