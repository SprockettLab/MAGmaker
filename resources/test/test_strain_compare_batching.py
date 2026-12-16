#!/usr/bin/env python3
"""inStrain compare is batched across genomes, and every batch sees the same samples.

WHY. On WF18_Vervet_All (2,291 species, 563,264 scaffolds, 191 samples), one
32-core compare reached 32,626 of 563,264 scaffolds in 26.3 wall hours while
averaging 5.5 of its 32 cores (145.1 CPU hours, 17% efficiency, 157.6 GB peak
of 250 GB). The scaffold phase alone extrapolated to about 14 days against a
72-hour limit, and compare does not checkpoint. It is bound on reading the 191
profiles, so widening one process does nothing; parallelism has to come from
separate processes.

These are STATIC checks on the workflow text and config, so they run without
snakemake on PATH. What they cannot check is the merge rule's behaviour at
run time; the partition itself is covered functionally by
test_partition_stb.py.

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
    """in : the smk text and a rule name; out: that rule's text"""
    match = re.search(r'^rule %s:\n(.*?)(?=^rule |\Z)' % re.escape(name),
                      text, re.S | re.M)
    return match.group(1) if match else ''


def main():
    text = open(SMK).read()
    config_text = open(CONFIG).read()

    print('== the four rules exist')
    for name in ('select_compare_profiles', 'partition_compare_stb',
                 'instrain_compare_batch', 'instrain_compare'):
        check('rule %s' % name, True, bool(rule_body(text, name)))

    print()
    print('== batching is configurable and defaults to 48')
    check('compare_batches read from config', True,
          "instrain_config.get('compare_batches', 48)" in text)
    check('a batch count below 1 is refused', True,
          'compare_batches must be at least 1' in text)

    print()
    print('== every batch compares the SAME samples')
    select = rule_body(text, 'select_compare_profiles')
    batch = rule_body(text, 'instrain_compare_batch')
    check('selection writes the profile list once', True,
          'compare_profiles.txt' in select)
    check('the batch rule reads that list', True,
          'compare_profiles.txt' in batch)
    check('and does not re-select profiles itself', True,
          'genome_info.tsv' not in batch)
    check('a set with fewer than 2 usable profiles still fails', True,
          'needs at least 2' in select)

    print()
    print('== the batch rule is sized for I/O, not CPU')
    check('threads come from instrain_compare_batch', True,
          "get('instrain_compare_batch', 8)" in batch)
    check('memory escalates on retry', True,
          "strain_mem_escalate('instrain_compare_batch'" in batch)
    check('config sets the batch thread default', True,
          re.search(r'^  instrain_compare_batch: 8$', config_text, re.M)
          is not None)
    check('config sets the batch memory and a ceiling', True,
          re.search(r'^  instrain_compare_batch: 64000$', config_text, re.M)
          is not None
          and re.search(r'^  instrain_compare_batch_max: 256000$',
                        config_text, re.M) is not None)
    check('the measured inefficiency is recorded next to the setting', True,
          '17% efficiency' in config_text or '17% CPU efficiency' in text)

    print()
    print('== the subset is a SCAFFOLD LIST, never a subset stb')
    # inStrain's find_relevant_scaffolds checks every genome in every input
    # profile against the stb and raises if one is missing, so a subset stb
    # fails in argument parsing. All 96 batches died that way on 2026-12-15.
    check('the batch gets the WHOLE megamag.stb', True,
          "'megamag', \n" in batch or "'megamag',\n" in batch
          or "'megamag'," in batch)
    check('and its own scaffold list', True,
          'batch_{batch}.scaffolds' in batch)
    check('the command passes -sc', True, '-sc {input.scaffolds}' in batch)
    check('and -s with the whole stb', True, '-s {input.stb}' in batch)
    check('no batch stb is referenced anywhere', 0,
          text.count('batch_{batch}.stb'))
    check('the failure that forced this is recorded', True,
          'but not\n    the provided stb file!' in batch
          or 'not the provided stb file' in batch)

    print()
    print('== an empty batch does no work instead of failing')
    check('the shell tests the scaffold list for content', True,
          '[ ! -s {input.scaffolds} ]' in batch)
    check('and says so in its log', True,
          'no scaffolds, nothing to compare' in batch)

    print()
    print('== partitioning keeps genomes whole and balances on scaffolds')
    part = rule_body(text, 'partition_compare_stb')
    check('it calls partition_stb.py', True, 'partition_stb.py' in part)
    check('it writes one scaffold list per batch', True,
          'batch_{batch}.scaffolds' in part)
    check('and a manifest', True, 'manifest.tsv' in part)
    check('the partition script exists', True,
          os.path.exists(os.path.join(ROOT, 'resources', 'scripts',
                                      'partition_stb.py')))

    print()
    print('== the merge produces one table set and reports gaps')
    merge = rule_body(text, 'instrain_compare')
    check('it waits on every batch', True, "'{batch}.done'" in merge)
    check('it writes a merge report', True, 'compare_merge.txt' in merge)
    check('it counts batches that produced nothing', True,
          'batches with no output' in merge)
    check('it states that nothing is deduplicated', True,
          'Nothing is deduplicated' in merge)
    check('and fails if no batch produced a table', True,
          'no batch produced any comparison table' in merge)
    check('rows are counted per merged table', True,
          'rows from %d batches' in merge)

    print()
    print('== wildcards cannot match across directory levels')
    # Without this, strain_set matched "WF18_Vervet_All/compare_batches" and
    # stage_strain_set's manifest.tsv became ambiguous with the partition's,
    # so the DAG would not build at all.
    check('strain_set is constrained to one level', True,
          bool(re.search(r"strain_set\s*=\s*r?'\[\^/\]\+'", text)))
    check('batch is constrained to digits', True,
          bool(re.search(r"batch\s*=\s*r?'\\\\?d\+'", text)))
    check('the constraint block comes before the rules', True,
          text.index('wildcard_constraints:') < text.index('rule '))

    print()
    print('== the overall target is unchanged')
    check('strain_all still asks for compare.done', True,
          bool(re.search(r"rule strain_all:.*?compare\.done", text, re.S)))

    print()
    print('== the old single-job compare is gone')
    # Count invocations, not prose: the word also appears in docstrings.
    check('inStrain compare is invoked exactly once in the workflow', 1,
          text.count('inStrain compare -i'))
    check('and it is the batch rule that does it', True,
          'inStrain compare -i' in batch)
    check('the invocation uses the per-batch stb', True,
          '-s {input.stb}' in batch)

    print('\n%d passed, %d failed' % (len(PASS), len(FAIL)))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
