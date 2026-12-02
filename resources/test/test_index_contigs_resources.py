#!/usr/bin/env python3
"""index_contigs_minimap2 reserves its own memory and retries.

With no resources it ran at the 8 GB profile default and minimap2 -d was
killed on every long-read and hybrid assembly of WF18_Sprockett_2026
(1.2-2.2 Gbp, 2026-11-25). Dry-runs Snakefile-bin with one binning row and
checks the planned index job asks for mem_mb.index_contigs_minimap2 (32000).

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_index_contigs_resources.py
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


def main():
    if not shutil.which('snakemake'):
        sys.exit("Needs snakemake on PATH")
    tmp = tempfile.mkdtemp(prefix='magmaker_index_mem_', dir=os.environ.get('TMPDIR'))
    os.symlink(os.path.join(REPO_ROOT, 'resources'), os.path.join(tmp, 'resources'))
    open(os.path.join(tmp, 'host.fna'), 'w').write('>c1\nACGTACGTACGGTTAACCGG\n')
    meta = os.path.join(tmp, 'metadata.txt')
    with open(meta, 'w') as fh:
        fh.write('Sample\tSequencing_Run\tPlatform\tR1_fp\tR2_fp\n')
        fh.write('John\tRun_1\tillumina\tresources/test/test_reads/John_R1.fastq.gz\t'
                 'resources/test/test_reads/John_R2.fastq.gz\n')
    binning = os.path.join(tmp, 'binning.txt')
    with open(binning, 'w') as fh:
        fh.write('Sample\tContigs\tRead_Groups\tContig_Groups\tSource_Sample\tAssembler\n')
        fh.write('John\toutput/assemble/megahit/John.contigs.fasta\tGroup1\tGroup1\tJohn\tmegahit\n')
    over = os.path.join(tmp, 'over.yaml')
    with open(over, 'w') as fh:
        yaml.safe_dump({'metadata': meta, 'binning': binning,
                        'host_filter': {'boardercollie': False,
                                        'genome': os.path.join(tmp, 'host.fna'), 'db_dir': tmp}}, fh)
    p = subprocess.run(['snakemake', 'output/mapping/minimap2/indexed_contigs/John.mmi',
                        '-s', os.path.join(REPO_ROOT, 'Snakefile-bin'), '-n', '-p',
                        '--cores', '1', '-d', tmp,
                        '--configfile', os.path.join(REPO_ROOT, 'config.yaml'), over],
                       capture_output=True, text=True)
    out = p.stdout + p.stderr
    shutil.rmtree(tmp)
    m = re.search(r'rule index_contigs_minimap2:.*?resources: ([^\n]*)', out, re.S)
    ok = p.returncode == 0 and m is not None and re.search(r'\bmem_mb=32000\b', m.group(1))
    print(("PASS  " if ok else "FAIL  ") + "index_contigs_minimap2 plans with mem_mb=32000")
    if not ok:
        print(out[-2000:])
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
