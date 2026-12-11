#!/usr/bin/env python3
"""MegaMAG build, bowtie2 mapping and inStrain profile/compare.

The MegaMAG build is real; bowtie2, samtools and inStrain are stubs, so the
rules' own logic is tested without installing them.

Checks:
  1. build_megamag rewrites every header to <genome>.fa_<contig>, writes a
     matching .stb, and reports the genome and scaffold counts.
  2. It FAILS on a reference whose scaffolds would collide, rather than
     producing a FASTA that breaks every mapping job later.
  3. The bowtie2 index tracks a sentinel, so a large-index (.bt2l) build is
     not mistaken for a failure.
  4. Paired and single-end rows build the right bowtie2 read arguments.
  5. An ont row is refused by the mapping rule instead of being mapped.
  6. instrain_compare uses only profiles that have genome-level info, and
     compare_inputs.txt accounts for every sample in the table: compared,
     excluded as long-read, or excluded for having no coverage.
  7. compare fails when fewer than two profiles are usable.

Needs snakemake on PATH. Run from the repository root:

    python3 resources/test/test_strain_instrain.py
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

from test_strain_table import make_run, write_table   # noqa: E402

STUBS = {
    'dRep': r'''#!/bin/bash
set -euo pipefail
if [[ "${1:-}" == "--version" ]]; then echo "dRep v3.4.2 (stub)"; exit 0; fi
shift
WORK="$1"
mkdir -p "$WORK/dereplicated_genomes" "$WORK/data_tables"
cp "$STUB_MAGS"/*.fa "$WORK/dereplicated_genomes/"
echo "genome,secondary_cluster" > "$WORK/data_tables/Cdb.csv"
echo "cluster,genome" > "$WORK/data_tables/Wdb.csv"
''',
    'bowtie2-build': r'''#!/bin/bash
set -euo pipefail
# Write .bt2l files only, as a real large reference would, to prove the rule
# does not depend on .bt2 existing.
base="${@: -1}"
touch "$base.1.bt2l" "$base.rev.1.bt2l"
echo "stub bowtie2-build wrote $base.*.bt2l"
''',
    'bowtie2': r'''#!/bin/bash
set -euo pipefail
echo "$@" >> "$STUB_BOWTIE2_ARGS"
echo "@HD	VN:1.6	SO:unsorted"
''',
    'samtools': r'''#!/bin/bash
set -euo pipefail
sub="$1"; shift
out=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -o) out="$2"; shift 2;;
    -@) shift 2;;
    *) last="$1"; shift;;
  esac
done
if [[ "$sub" == "sort" ]]; then cat > /dev/null; echo "stub bam" > "$out";
elif [[ "$sub" == "index" ]]; then echo "stub bai" > "$last.bai"; fi
''',
    'inStrain': r'''#!/bin/bash
set -euo pipefail
mode="$1"; shift
out=""
args=("$@")
for ((i=0; i<${#args[@]}; i++)); do
  if [[ "${args[$i]}" == "-o" ]]; then out="${args[$((i+1))]}"; fi
done
mkdir -p "$out/output"
if [[ "$mode" == "profile" ]]; then
  sample=$(basename "$out")
  # STUB_NO_COVERAGE names samples that get no genome_info.tsv, the real
  # behaviour for a sample with essentially no coverage.
  case " $STUB_NO_COVERAGE " in
    *" $sample "*) : ;;
    *) printf 'genome\tcoverage\n%s\t10\n' "stub.fa" > "$out/output/${sample}_genome_info.tsv";;
  esac
else
  echo "$@" > "$STUB_COMPARE_ARGS"
  printf 'genome\tname1\tname2\tpopANI\n' > "$out/output/compare_comparisonsTable.tsv"
fi
''',
}


def install_stubs(where):
    """in : a directory; out: it, with every stub installed and executable"""
    os.makedirs(where, exist_ok=True)
    for name, body in STUBS.items():
        path = os.path.join(where, name)
        with open(path, 'w') as fh:
            fh.write(body)
        os.chmod(path, os.stat(path).st_mode | stat.S_IEXEC | stat.S_IXGRP
                 | stat.S_IXOTH)
    return where


def snakemake(workdir, args, strain, path_prefix, env=None):
    """in : workdir, targets and flags, strain config, PATH prefix, env extras
       out: (returncode, combined output)

    Targets go first: --configfile and --config both take any number of
    values and would otherwise swallow them."""
    environ = dict(os.environ)
    environ['PATH'] = path_prefix + os.pathsep + environ['PATH']
    environ.update(env or {})
    cmd = ['snakemake'] + args + [
        '--snakefile', os.path.join(REPO_ROOT, 'Snakefile-strain'),
        '-d', workdir, '--cores', '4',
        '--configfile', os.path.join(REPO_ROOT, 'config.yaml'),
        '--config', 'strain=' + json.dumps(strain)]
    p = subprocess.run(cmd, capture_output=True, text=True, env=environ)
    return p.returncode, p.stdout + p.stderr


def main():
    if not shutil.which('snakemake'):
        sys.exit("Needs snakemake on PATH")
    tmp = tempfile.mkdtemp(prefix='magmaker_strain_is_',
                           dir=os.environ.get('TMPDIR'))
    failures = 0
    try:
        stub_dir = install_stubs(os.path.join(tmp, 'stubs'))
        run_a = make_run(tmp, 'runA', ['s1', 's2', 's3'],
                         [('MAG_0001', 's1', 'megahit', 99.0, 1.0, 'HQ', 'True'),
                          ('MAG_0002', 's2', 'megahit', 98.0, 1.0, 'HQ', 'True')])
        run_b = make_run(tmp, 'runB', ['t1'],
                         [('MAG_0001', 't1', 'flye', 97.0, 1.0, 'HQ', 'True')],
                         platform='ont')
        # s3 is single-end.
        se_dir = os.path.join(run_a, 'output/qc/host_filter/nonhost')
        os.remove(os.path.join(se_dir, 's3.R2.fastq.gz'))

        work = os.path.join(tmp, 'work')
        os.makedirs(work)
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(work, 'resources'))
        table = write_table(os.path.join(tmp, 'strain.tsv'), [
            ['S', 'pe_one', 'A', run_a, 's1', 'illumina', 'megahit',
             'v1', 'infant', 'Day7', '1'],
            ['S', 'pe_two', 'A', run_a, 's2', 'illumina', 'megahit',
             'v2', 'mother', 'Day7', '1'],
            ['S', 'se_one', 'A', run_a, 's3', 'illumina_se', '',
             'v3', 'infant', 'Day7', '1'],
            ['S', 'lr_one', 'B', run_b, 't1', 'ont', 'flye',
             'v1', 'infant', 'Day7', '1'],
        ])
        cfg = {'table': table, 'outdir': 'output/strain'}
        base = os.path.join(work, 'output/strain/S')
        env = {
            'STUB_MAGS': os.path.join(base, 'mags'),
            'STUB_BOWTIE2_ARGS': os.path.join(tmp, 'bt2_args.txt'),
            'STUB_COMPARE_ARGS': os.path.join(tmp, 'compare_args.txt'),
            'STUB_NO_COVERAGE': 'se_one',
        }

        code, out = snakemake(work, ['strain_all'], cfg, stub_dir, env)
        ok = code == 0
        print(('PASS  ' if ok else 'FAIL  ')
              + 'strain_all runs stage -> derep -> megamag -> map -> profile '
                '-> compare against stubs')
        failures += 0 if ok else 1
        if not ok:
            print(out[-3500:])

        # 1. MegaMAG headers and .stb.
        fasta = os.path.join(base, 'megamag/megamag.fna')
        stb = os.path.join(base, 'megamag/megamag.stb')
        if os.path.exists(fasta):
            headers = [ln[1:].strip() for ln in open(fasta)
                       if ln.startswith('>')]
            stb_rows = [ln.split('\t') for ln in
                        open(stb).read().strip().split('\n')]
            ok = (len(headers) == 3
                  and all(h.startswith(('A__MAG_0001.fa_', 'A__MAG_0002.fa_',
                                        'B__MAG_0001.fa_')) for h in headers)
                  and len(stb_rows) == 3
                  and [r[0] for r in stb_rows] == headers
                  and all(r[1].strip().endswith('.fa') for r in stb_rows))
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'MegaMAG headers are <genome>.fa_<contig> and the .stb '
                    'matches (%d scaffolds)' % len(headers))
            failures += 0 if ok else 1
            if not ok:
                print(headers, stb_rows)

            report = open(os.path.join(base,
                                       'megamag/megamag_report.txt')).read()
            ok = 'genomes: 3' in report and 'scaffolds: 3' in report
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'megamag_report.txt records the genome and scaffold counts')
            failures += 0 if ok else 1

        # 3. The index is a sentinel, and only .bt2l files exist.
        idx_done = os.path.join(base, 'megamag/megamag.bowtie2_build.done')
        built = [f for f in os.listdir(os.path.join(base, 'megamag'))
                 if '.bt2' in f]
        ok = (os.path.exists(idx_done)
              and built and all(f.endswith('.bt2l') for f in built))
        print(('PASS  ' if ok else 'FAIL  ')
              + 'a .bt2l-only build satisfies the sentinel (%s)' % built)
        failures += 0 if ok else 1

        # 4. Read arguments, paired and single-end.
        bt2_args = open(env['STUB_BOWTIE2_ARGS']).read()
        ok = ('-1 ' in bt2_args and '-2 ' in bt2_args
              and '-U ' in bt2_args
              and 'se_one.R2' not in bt2_args)
        print(('PASS  ' if ok else 'FAIL  ')
              + 'paired rows map with -1/-2 and the single-end row with -U')
        failures += 0 if ok else 1

        # 5. The ont row is never mapped.
        mapped = sorted(f for f in os.listdir(os.path.join(base, 'mapping'))
                        if f.endswith('.sorted.bam'))
        ok = mapped == ['pe_one.sorted.bam', 'pe_two.sorted.bam',
                        'se_one.sorted.bam']
        print(('PASS  ' if ok else 'FAIL  ')
              + 'the ont row is not mapped (%s)' % mapped)
        failures += 0 if ok else 1

        code2, out2 = snakemake(
            work, [os.path.join('output/strain/S/mapping/lr_one.sorted.bam')],
            cfg, stub_dir, env)
        ok = code2 != 0 and 'bowtie2 is short-read only' in out2
        print(('PASS  ' if ok else 'FAIL  ')
              + 'asking to map the ont row fails with a clear reason')
        failures += 0 if ok else 1

        # 6. compare_inputs.txt accounts for every sample.
        inputs_txt = os.path.join(base, 'compare_inputs.txt')
        if os.path.exists(inputs_txt):
            text = open(inputs_txt).read()
            ok = ('samples in the strain table: 4' in text
                  and 'compared: 2' in text
                  and 'excluded, long-read (never mapped): 1' in text
                  and 'lr_one' in text
                  and 'no genome-level profile info' in text
                  and 'se_one' in text)
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'compare_inputs.txt accounts for all 4 samples: 2 '
                    'compared, 1 long-read, 1 with no coverage')
            failures += 0 if ok else 1
            if not ok:
                print(text)

            compare_args = open(env['STUB_COMPARE_ARGS']).read()
            ok = ('profiles/pe_one' in compare_args
                  and 'profiles/pe_two' in compare_args
                  and 'profiles/se_one' not in compare_args
                  and '--database_mode' in compare_args)
            print(('PASS  ' if ok else 'FAIL  ')
                  + 'compare is given only the profiles with genome-level '
                    'info, in database_mode')
            failures += 0 if ok else 1
            if not ok:
                print(compare_args)

        # 7. Fewer than two usable profiles must fail.
        work2 = os.path.join(tmp, 'work2')
        os.makedirs(work2)
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(work2, 'resources'))
        env2 = dict(env)
        env2['STUB_MAGS'] = os.path.join(work2, 'output/strain/S/mags')
        env2['STUB_NO_COVERAGE'] = 'se_one pe_two'
        code3, out3 = snakemake(work2, ['strain_all'], cfg, stub_dir, env2)
        ok = code3 != 0 and 'needs at least 2' in out3
        print(('PASS  ' if ok else 'FAIL  ')
              + 'compare fails when fewer than two profiles are usable')
        failures += 0 if ok else 1
        if not ok:
            print(out3[-2000:])

        # 2. Colliding scaffolds must fail the MegaMAG build.
        work3 = os.path.join(tmp, 'work3')
        derep = os.path.join(work3, 'output/strain/S/derep/dereplicated_genomes')
        os.makedirs(derep)
        os.symlink(os.path.join(REPO_ROOT, 'resources'),
                   os.path.join(work3, 'resources'))
        # Two genome files cannot share a name, so the collision is built
        # through the contig names: '<name>_<contig>' is the same string for
        # ('g.fa', 'x.fa_c1') and ('g.fa_x.fa', 'c1'), both 'g.fa_x.fa_c1'.
        with open(os.path.join(derep, 'g.fa'), 'w') as fh:
            fh.write('>x.fa_c1\nACGT\n')
        with open(os.path.join(derep, 'g.fa_x.fa'), 'w') as fh:
            fh.write('>c1\nACGT\n')
        os.makedirs(os.path.join(work3, 'output/strain/S/mags'))
        code4, out4 = snakemake(
            work3, ['output/strain/S/megamag/megamag.fna'], cfg, stub_dir, env)
        ok = code4 != 0 and 'would appear twice' in out4
        print(('PASS  ' if ok else 'FAIL  ')
              + 'colliding scaffold names fail the MegaMAG build')
        failures += 0 if ok else 1
        if not ok:
            print(out4[-2000:])

        print('\n%d failure(s)' % failures)
        return 1 if failures else 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main())
