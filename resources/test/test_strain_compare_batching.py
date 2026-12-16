#!/usr/bin/env python3
"""inStrain compare is split ONE JOB PER GENOME, as inStrain's manual says.

WHY. A single whole-reference compare on WF18_Vervet_All (2,291 species,
563,264 scaffolds, 191 samples) reached 32,626 of 563,264 scaffolds in 26.3
wall hours at 17% CPU efficiency (145.1 CPU hours of a possible 842), peaking
at 157.6 GB of 250 GB. It is bound on reading the 191 profiles, not on CPU.

WHY NOT -sc. An earlier attempt split by scaffold list with
`-sc <batch.scaffolds>`. It does not restrict the comparison: 96 jobs each
given a 5,868-scaffold list had compared 6,878 scaffolds apiece, every one
OUTSIDE its own list, with two batches overlapping on 6,128 scaffolds. All 96
were redundantly comparing the whole reference, for about 5,600 core-hours and
no output. --database_mode is itself a scaffold-selection mechanism and takes
precedence over -sc.

inStrain's manual gives the supported split: one job per genome with --genome,
plus -s <stb> --database_mode, which it says "parallelizes nicely with
snakemake".

These are STATIC checks on the workflow text and config, so they run without
snakemake on PATH. They cannot check inStrain's runtime behaviour; only a run
against the real binary does that, which is how both of the above were found.

Run from the repository root:

    python3 resources/test/test_strain_compare_batching.py
"""

import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..'))
SMK = os.path.join(ROOT, 'resources', 'snakefiles', 'strain.smk')
CONFIG = os.path.join(ROOT, 'resources', 'config', 'config.yaml')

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


def rule_body(text, name):
    match = re.search(
        r'^(?:rule|checkpoint) %s:\n(.*?)(?=^rule |^checkpoint |\Z)'
        % re.escape(name), text, re.S | re.M)
    return match.group(1) if match else ''


def main():
    text = open(SMK).read()
    config_text = open(CONFIG).read()

    print('== the rules exist')
    for name in ('select_compare_profiles', 'list_compare_genomes',
                 'instrain_compare_genome', 'instrain_compare'):
        check('rule %s' % name, True, bool(rule_body(text, name)))

    print()
    print('== the genome list is a CHECKPOINT, since it cannot be known early')
    check('list_compare_genomes is a checkpoint', True,
          bool(re.search(r'^checkpoint list_compare_genomes:', text, re.M)))
    check('the aggregator reads it through checkpoints', True,
          'checkpoints.list_compare_genomes.get' in text)
    check('a stb line without a genome is an error', True,
          'is not "scaffold<TAB>genome"' in rule_body(
              text, 'list_compare_genomes'))
    check('an stb naming no genomes is an error', True,
          'names no genomes' in rule_body(text, 'list_compare_genomes'))

    print()
    print('== compare is split with --genome, NOT -sc')
    genome = rule_body(text, 'instrain_compare_genome')
    check('the command passes --genome', True,
          '--genome {wildcards.genome}' in genome)
    check('with the WHOLE stb', True, '-s {input.stb}' in genome)
    check('and --database_mode', True, '--database_mode' in genome)
    # Count USE, not prose: the docstring deliberately warns about -sc.
    check('-sc is never passed to inStrain', 0, text.count('-sc {'))
    check('and the warning about it is kept', True,
          'DO NOT use -sc' in text)
    check('no scaffold-list file is referenced', 0,
          text.count('.scaffolds'))
    check('the -sc failure is recorded so it is not retried', True,
          'OUTSIDE its own list' in genome)
    check("inStrain's recommendation is cited", True,
          'parallelizes nicely with snakemake' in genome)

    print()
    print('== the profile list is passed as a FILE, not expanded')
    check('-i takes the list file', True, '-i {input.usable}' in genome)
    check('no tr expansion of 191 paths', 0, text.count('tr "\\\\n"'))
    select = rule_body(text, 'select_compare_profiles')
    check('selection still happens once for all jobs', True,
          'compare_profiles.txt' in select)
    check('and a set with fewer than 2 profiles still fails', True,
          'needs at least 2' in select)

    print()
    print('== sized for I/O, not CPU')
    check('threads come from instrain_compare_genome', True,
          "get('instrain_compare_genome', 8)" in genome)
    check('memory escalates on retry', True,
          "strain_mem_escalate('instrain_compare_genome'" in genome)
    check('config sets the thread default', True,
          re.search(r'^  instrain_compare_genome: 8$', config_text, re.M)
          is not None)
    check('config sets memory and a ceiling', True,
          re.search(r'^  instrain_compare_genome: 64000$', config_text, re.M)
          is not None
          and re.search(r'^  instrain_compare_genome_max: 256000$',
                        config_text, re.M) is not None)
    check('the measured inefficiency is recorded', True,
          '17% efficiency' in config_text or '17% CPU efficiency' in text)

    print()
    print('== wildcards cannot match across directory levels')
    check('strain_set is one level', True,
          bool(re.search(r"strain_set\s*=\s*r?'\[\^/\]\+'", text)))
    check('genome is one level and may contain dots', True,
          bool(re.search(r"genome\s*=\s*r?'\[\^/\]\+'", text)))
    check('the constraints precede the rules', True,
          text.index('wildcard_constraints:') < text.index('rule '))

    print()
    print('== the merge aggregates over genomes and reports gaps')
    merge = rule_body(text, 'instrain_compare')
    check('it waits on a done file per genome', True,
          "'{genome}.done'" in merge)
    check('it expands over the checkpoint', True,
          'compare_genomes(wildcards)' in merge)
    check('it writes a merge report', True, 'compare_merge.txt' in merge)
    check('it counts jobs that produced nothing', True,
          'batches with no output' in merge)
    check('it states that nothing is deduplicated', True,
          'Nothing is deduplicated' in merge)
    check('and fails if nothing produced a table', True,
          'no batch produced any comparison table' in merge)

    print()
    print('== the overall target is unchanged')
    check('strain_all still asks for compare.done', True,
          bool(re.search(r"rule strain_all:.*?compare\.done", text, re.S)))
    check('inStrain compare is invoked exactly once', 1,
          text.count('inStrain compare -i'))

    print('\n%d passed, %d failed' % (len(PASS), len(FAIL)))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
