#!/usr/bin/env python3
"""Decide from its log whether a Cenote-Taker3 run failed, finished, or
stopped early because the assembly holds no viruses.

in : the rule log (Cenote-Taker3's stdout and stderr)
out: one line on stdout, "finished" or "no viruses: <Cenote-Taker3's last
     message>"; exit status 1, with the reason on stderr, when the run failed

Why: cenote_main.sh (Cenote-Taker3 3.4.4) leaves with a bare `exit`, status
0, at every early stop, and the cenotetaker3 wrapper does not check it. Its
exit status therefore cannot tell a failed run from an assembly with no
viruses. On WF18 (2026-11-25 on) Cenote-Taker3's bare `python` resolved to
another environment's interpreter, which has no pyrodigal (the Cenote-Taker3
env itself has pyrodigal 3.7.1); gene calling failed on every assembly
(ModuleNotFoundError in pyrodigal_gv_runner.py), the run exited 0, and 316 of
316 assemblies in five runs were recorded as having no viruses.

Failure: a Python traceback, a missing module or command, a killed process,
gene calling that produced nothing ("couldn't find prodigal AA seqs"), or
one of the input errors cenote_main.sh stops on before any analysis.
Finished: the line cenote_main.sh prints at its normal end.
Anything else is an early stop after gene calling and the hallmark search,
which is how Cenote-Taker3 ends when nothing passes its filters; its last
"couldn't find ..." or "Exiting" message is reported as the reason.
"""
import re
import sys

FINISHED = 'Cenote-Taker finishing now'
FAILURE = [
    (re.compile(r'Traceback \(most recent call last\)'), 'Python traceback'),
    (re.compile(r'ModuleNotFoundError|ImportError'), 'missing Python module'),
    (re.compile(r'command not found'), 'missing command'),
    (re.compile(r'\bKilled\b|MemoryError|Segmentation fault|core dumped'), 'process killed or crashed'),
    (re.compile(r"couldn't find prodigal AA seqs"), 'gene calling produced no proteins'),
    (re.compile(r'cannot find output directory'), 'input error'),
    (re.compile(r'^\S+ not found\.?$'), 'input error'),
    (re.compile(r"couldn't find \S+\.contigs_over_\d+nt\.fasta"), 'input error'),
]
EARLY_STOP = re.compile(r"couldn't find|Exiting|No virus contigs")


def classify(text):
    """(status, message): status 'failed', 'finished' or 'no viruses'."""
    lines = [l.strip() for l in text.splitlines()]
    for pattern, kind in FAILURE:
        hits = [l for l in lines if pattern.search(l)]
        if hits:
            return 'failed', f'{kind}: {hits[0]}'
    if any(FINISHED in l for l in lines):
        return 'finished', 'finished'
    stops = [l for l in lines if EARLY_STOP.search(l)]
    if stops:
        return 'no viruses', 'no viruses: ' + stops[-1]
    return 'failed', ('no finishing line and no early-stop message '
                      '(the run may have been cut off)')


def main():
    if len(sys.argv) != 2:
        sys.exit('usage: check_cenotetaker3.py <rule log>')
    with open(sys.argv[1], errors='replace') as fh:
        status, message = classify(fh.read())
    if status == 'failed':
        sys.exit(f'check_cenotetaker3: Cenote-Taker3 FAILED ({message}); '
                 f'see {sys.argv[1]}')
    print(message)


if __name__ == '__main__':
    main()
