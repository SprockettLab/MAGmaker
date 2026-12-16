#!/usr/bin/env python3
"""Run `inStrain compare` for one genome and accept ONE known outcome as done.

Why this exists
---------------
`inStrain compare --genome G --database_mode` keeps only the profiles in which
genome G is present (breadth_minCov at or above --breadth) and compares the
scaffolds those profiles share. When G is present in fewer than two profiles,
inStrain has nothing to compare and stops with

    AssertionError: No scaffolds are shared among the IS objects

That is a property of the data, not a fault. Measured on WF18_Vervet_All
(2,291 genomes, 191 profiles) on 2026-12-16, 1,013 genomes were present in 2
or more profiles at --breadth 0.5 and 1,818 at 0.1, so hundreds of genomes can
never produce a comparison. Left as a failure, each of them is retried and the
`instrain_compare` merge never runs, because it needs every genome's marker.

What it does
------------
    tolerant_compare.py --log LOG -- <command and arguments>

Runs the command with stdout and stderr both written to LOG. Then:
  * exit status 0                       -> exit 0
  * non-zero AND LOG contains exactly the sentence above
                                        -> append a marker line to LOG, exit 0
  * any other non-zero status           -> exit with that status (loud)
The sentence is matched exactly, so if a later inStrain words it differently
the job fails loudly instead of being accepted. The merge rule counts a genome
with no output tables, so these genomes are listed in compare_merge.txt and
are not silently lost.

Run the tests with:  python3 resources/test/test_tolerant_compare.py
"""

import subprocess
import sys

NO_SHARED = 'No scaffolds are shared among the IS objects'
MARKER = ('tolerant_compare: NO_COMPARISON_POSSIBLE. inStrain found no '
          'scaffolds shared between 2 or more profiles at the --breadth '
          'used, so this genome has no comparison tables. Counted as done, '
          'not as a failure.')


def main(argv):
    """in : argv = ['--log', LOG, '--', cmd, args...]; out: exit status"""
    if len(argv) < 4 or argv[0] != '--log' or argv[2] != '--':
        sys.stderr.write('usage: tolerant_compare.py --log LOG -- '
                         'command [args...]\n')
        return 2
    log_path = argv[1]
    command = argv[3:]
    if not command:
        sys.stderr.write('no command given after --\n')
        return 2

    with open(log_path, 'w') as log:
        try:
            status = subprocess.run(command, stdout=log,
                                    stderr=subprocess.STDOUT).returncode
        except OSError as exc:
            log.write('tolerant_compare: could not run %r: %s\n'
                      % (command[0], exc))
            return 127

    if status == 0:
        return 0

    with open(log_path) as fh:
        text = fh.read()
    if NO_SHARED in text:
        with open(log_path, 'a') as fh:
            fh.write('\n' + MARKER + '\n')
        return 0
    return status if status > 0 else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
