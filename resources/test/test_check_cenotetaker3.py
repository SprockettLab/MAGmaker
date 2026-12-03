#!/usr/bin/env python3
"""Tests resources/scripts/check_cenotetaker3.py on Cenote-Taker3 3.4.4 logs:
the real failure seen on WF18 (pyrodigal missing), a normal finish, an early
stop with no viruses, an input error and a run cut off part way.

Run from the repository root:

    python3 resources/test/test_check_cenotetaker3.py
"""

import os
import subprocess
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
SCRIPT = os.path.join(REPO_ROOT, 'resources', 'scripts', 'check_cenotetaker3.py')
sys.path.insert(0, os.path.dirname(SCRIPT))
import check_cenotetaker3 as c  # noqa: E402

FAILURES = []


def check(name, condition, detail=''):
    print(("PASS  " if condition else "FAIL  ") + name)
    if not condition:
        FAILURES.append(name)
        if detail:
            print("      " + str(detail))


HEADER = """FASTA checked.
minimum linear contig length:      1000
ORF Caller:                        prodigal-gv
Sequencing Technology:             Illumina
time update: running pyrodigal on all contigs  11-25-26---09:12:16
"""

# Verbatim from WF18_Sprockett_2026 megahit/v1928 (2026-11-25), the run that
# exited 0 and was recorded as having no viruses.
PYRODIGAL_MISSING = HEADER + """Traceback (most recent call last):
  File "/x/envs/cenotetaker3-3.4.4/lib/python3.13/site-packages/cenote/python_modules/pyrodigal_gv_runner.py", line 10, in <module>
    import pyrodigal
ModuleNotFoundError: No module named 'pyrodigal'
[ERRO] stat output/virus/cenotetaker3/megahit/v1928/ct3/ct_processing/ORF_orig_contigs/pyrodigal_gv_AAs.prod.faa: no such file or directory
find: 'output/virus/cenotetaker3/megahit/v1928/ct3/ct_processing/ORF_orig_contigs/split': No such file or directory
couldn't find prodigal AA seqs in output/virus/cenotetaker3/megahit/v1928/ct3/ct_processing/ORF_orig_contigs/split
couldn't find output/virus/cenotetaker3/megahit/v1928/ct3/ct_processing/contigs_to_keep.txt. Exiting.
This Cenote-Taker run finished in 0:00:05.400000
"""

FINISHED = HEADER + """grabbing contigs with minimum marker gene number 11-15-26---10:01:02
detecting DTRs and ITRs 11-15-26---10:01:40
Cenote-Taker finishing now 11-15-26---10:20:11
output: ct3
This Cenote-Taker run finished in 0:19:09
"""

# Gene calling and the hallmark search ran; no contig passed the thresholds.
NO_VIRUSES = HEADER + """grabbing contigs with minimum marker gene number 11-15-26---10:01:02
detecting DTRs and ITRs 11-15-26---10:01:40
couldn't find contigs_over_threshold.txt. No virus contigs over set thresholds.
couldn't find threshold contigs with processed terminal repeats at ct3/ct_processing/threshold_trimmed_TRs_contigs.fasta
couldn't find prodigal_seqs1.txt or phanotate_seqs1.txt
This Cenote-Taker run finished in 0:02:13
"""

INPUT_MISSING = """output/assemble/megahit/v1.contigs.fasta not found
This Cenote-Taker run finished in 0:00:01
"""

CUT_OFF = HEADER + """grabbing contigs with minimum marker gene number 11-15-26---10:01:02
"""

KILLED = HEADER + """/x/cenote_main.sh: line 250: 12345 Killed    python pyhmmer_runner.py
couldn't find ct3/ct_processing/contigs_to_keep.txt. Exiting.
"""

s, m = c.classify(PYRODIGAL_MISSING)
check('pyrodigal missing (real WF18 log) is a failure', s == 'failed', (s, m))
check('  reason names the missing module', 'pyrodigal' in m or 'traceback' in m.lower(), m)
s, m = c.classify(FINISHED)
check('normal finish is finished', s == 'finished', (s, m))
s, m = c.classify(NO_VIRUSES)
check('early stop after the hallmark search is no viruses', s == 'no viruses', (s, m))
check('  reason is the last early-stop message', m.endswith("couldn't find prodigal_seqs1.txt or phanotate_seqs1.txt"), m)
s, m = c.classify(INPUT_MISSING)
check('missing input FASTA is a failure', s == 'failed', (s, m))
s, m = c.classify(CUT_OFF)
check('log with no ending is a failure', s == 'failed', (s, m))
s, m = c.classify(KILLED)
check('killed process is a failure', s == 'failed', (s, m))
s, m = c.classify('')
check('empty log is a failure', s == 'failed', (s, m))

# The command-line contract the rule relies on: exit 1 on failure, 0 and one
# stdout line otherwise.
with tempfile.TemporaryDirectory() as d:
    for name, text, code, out in (('fail', PYRODIGAL_MISSING, 1, ''),
                                  ('done', FINISHED, 0, 'finished'),
                                  ('none', NO_VIRUSES, 0, 'no viruses: ')):
        p = os.path.join(d, name + '.log')
        with open(p, 'w') as fh:
            fh.write(text)
        r = subprocess.run([sys.executable, SCRIPT, p], capture_output=True, text=True)
        check(f'command line: {name} exits {code}', r.returncode == code, (r.returncode, r.stderr))
        if code == 0:
            check(f'command line: {name} prints "{out}..."',
                  r.stdout.startswith(out) and r.stdout.count('\n') == 1, r.stdout)
        else:
            check(f'command line: {name} explains on stderr', 'FAILED' in r.stderr, r.stderr)

print()
if FAILURES:
    print(f"{len(FAILURES)} check(s) failed")
    sys.exit(1)
print("all checks passed")
