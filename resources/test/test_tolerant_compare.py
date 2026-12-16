#!/usr/bin/env python3
"""Checks for resources/scripts/tolerant_compare.py and its use in strain.smk.

The behaviour checks run the real helper against stand-in commands, so they
test the exit-status logic itself. They do NOT run inStrain; whether inStrain
still prints the sentence is only known from a run against the real binary.

Run from the repository root:

    python3 resources/test/test_tolerant_compare.py
"""

import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
HELPER = os.path.join(ROOT, 'resources', 'scripts', 'tolerant_compare.py')
SMK = os.path.join(ROOT, 'resources', 'snakefiles', 'strain.smk')

PASS = []
FAIL = []


def check(name, expected, got):
    if expected == got:
        PASS.append(name)
        print('  ok   %s' % name)
    else:
        FAIL.append(name)
        print('  FAIL %s\n       expected %r\n       got      %r'
              % (name, expected, got))


def run(log, code):
    """in : log path, python source for the stand-in command;
    out: (exit status, log text)"""
    res = subprocess.run(
        [sys.executable, '-I', HELPER, '--log', log, '--',
         sys.executable, '-I', '-c', code])
    with open(log) as fh:
        return res.returncode, fh.read()


def main():
    with tempfile.TemporaryDirectory() as tmp:
        log = os.path.join(tmp, 'job.log')

        status, text = run(log, 'print("compared 10 scaffolds")')
        check('success exits 0', 0, status)
        check('success log has the output', True, 'compared 10' in text)
        check('success writes no marker', False, 'NO_COMPARISON' in text)

        shared = ('import sys; print("0 of 0 scaffolds are in at least 2 '
                  'samples"); sys.stderr.write("AssertionError: No '
                  'scaffolds are shared among the IS objects\\n"); '
                  'sys.exit(1)')
        status, text = run(log, shared)
        check('no shared scaffolds exits 0', 0, status)
        check('no shared scaffolds is marked in the log', True,
              'NO_COMPARISON_POSSIBLE' in text)
        check('stderr of the failed command is kept', True,
              'AssertionError' in text)

        other = ('import sys; sys.stderr.write("MemoryError: out of '
                 'memory\\n"); sys.exit(137)')
        status, text = run(log, other)
        check('a different failure keeps its exit status', 137, status)
        check('a different failure is not marked', False,
              'NO_COMPARISON' in text)

        reworded = ('import sys; sys.stderr.write("AssertionError: no '
                    'scaffolds shared\\n"); sys.exit(1)')
        status, _ = run(log, reworded)
        check('a reworded message is NOT accepted (fails loudly)', 1, status)

        res = subprocess.run(
            [sys.executable, '-I', HELPER, '--log', log, '--',
             os.path.join(tmp, 'no_such_program')])
        check('a missing program fails', 127, res.returncode)

        res = subprocess.run([sys.executable, '-I', HELPER],
                             capture_output=True)
        check('missing arguments are a usage error', 2, res.returncode)

    with open(SMK) as fh:
        text = fh.read()
    match = re.search(r'^rule instrain_compare_genome:\n(.*?)(?=^rule )',
                      text, re.S | re.M)
    body = match.group(1) if match else ''
    check('the compare rule calls the helper', True,
          'tolerant_compare.py' in body)
    check('the helper is given the log and the inStrain command', True,
          '--log {log} --' in body and 'inStrain compare' in body)

    print('\n%d passed, %d failed' % (len(PASS), len(FAIL)))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
