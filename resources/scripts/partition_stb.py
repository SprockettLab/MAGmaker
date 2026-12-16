#!/usr/bin/env python3
"""Split a reference's scaffolds into batches balanced by scaffold count.

Why
---
`inStrain compare` computes popANI per genome independently, so comparing a
subset of genomes gives exactly the comparisons that subset would get from a
whole-reference run: partitioning changes the scheduling, not the arithmetic.

HOW THE SUBSET IS GIVEN TO inStrain, and how it is NOT
------------------------------------------------------
This writes a SCAFFOLD LIST per batch, for `inStrain compare -sc`, and the
caller passes the WHOLE stb with `-s`.

It must not pass a subset stb. inStrain's find_relevant_scaffolds checks every
genome found in every input profile against the stb and raises
"<genome> is in input <profile> but not the provided stb file!" the moment one
is missing. A subset stb therefore fails in argument parsing, before any work:
on 2026-12-15 all 96 batches died that way in about 10 minutes, every log
identical. The stb has to describe the whole reference; the batch is expressed
as the scaffold list instead.

One compare job over a whole MegaMAG does not scale. Measured on the WF18
vervet set on 2026-12-15, a single 32-core job reached 32,626 of 563,264
scaffolds in 26.3 wall hours while averaging 5.5 of its 32 cores (145.1 CPU
hours), i.e. 17% CPU efficiency: it is bound on reading profiles, not on CPU,
so adding cores to one process buys almost nothing. Separate processes each
get their own I/O stream, which is the resource that is actually saturated.

Balancing
---------
Batches are balanced by SCAFFOLD COUNT, not by genome count, because compare's
work scales with scaffolds and MAG scaffold counts vary by orders of
magnitude. Genomes are placed largest first into whichever batch is currently
smallest, which keeps the largest batch close to the mean. Balancing on genome
count instead would let one batch inherit all the fragmented MAGs and run
several times longer than the rest, and a batched job is only as fast as its
slowest batch.

A genome is never split across batches: splitting one would change which
scaffolds are compared together and so could change the per-genome result.

Exactly --batches files are written, even when there are fewer genomes than
batches, so a workflow's job list can be fixed before the reference exists.
Empty batches are written as empty files, counted in the manifest, and are
expected to be skipped by the caller.

Usage:
    python3 partition_stb.py --stb megamag.stb --batches 48 \\
        --out-dir compare_batches --manifest compare_batches/manifest.tsv

Writes <out-dir>/<prefix>_<i>.scaffolds, one scaffold name per line.
"""

import argparse
import os
import sys


def read_stb(path):
    """in : a scaffold-to-bin TSV, 'scaffold<TAB>genome'
       out: (ordered genome list, {genome: [scaffolds]})

    A line with fewer than two fields is an ERROR: a silently skipped scaffold
    would be left out of every batch and so out of the comparison, which no
    downstream count would reveal."""
    order = []
    genomes = {}
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 2 or not parts[0].strip() or not parts[1].strip():
                raise SystemExit(
                    '%s line %d is not "scaffold<TAB>genome": %r'
                    % (path, n, line.rstrip('\n')))
            scaffold, genome = parts[0].strip(), parts[1].strip()
            if genome not in genomes:
                genomes[genome] = []
                order.append(genome)
            genomes[genome].append(scaffold)
    if not order:
        raise SystemExit('%s has no scaffolds' % path)
    return order, genomes


def partition(order, genomes, batches):
    """in : genome order, {genome: [scaffolds]}, batch count
       out: list of lists of genome names, one per batch

    Largest genome first into the currently smallest batch. Ties break on the
    genome's position in the stb, so the same input always gives the same
    batches: a rerun must reproduce the partition, or a resumed workflow would
    compare different genomes together than the completed batches did."""
    position = {g: i for i, g in enumerate(order)}
    ranked = sorted(order,
                    key=lambda g: (-len(genomes[g]), position[g]))
    assigned = [[] for _ in range(batches)]
    sizes = [0] * batches
    for genome in ranked:
        target = min(range(batches), key=lambda i: (sizes[i], i))
        assigned[target].append(genome)
        sizes[target] += len(genomes[genome])
    return assigned


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stb', required=True, help='megamag.stb')
    ap.add_argument('--batches', type=int, required=True,
                    help='how many batch files to write')
    ap.add_argument('--out-dir', required=True,
                    help='directory for batch_<i>.stb')
    ap.add_argument('--manifest', required=True,
                    help='TSV recording what went where')
    ap.add_argument('--prefix', default='batch',
                    help='batch file name prefix (default batch)')
    args = ap.parse_args()

    if args.batches < 1:
        raise SystemExit('--batches must be at least 1, got %d' % args.batches)

    order, genomes = read_stb(args.stb)
    assigned = partition(order, genomes, args.batches)

    if not os.path.isdir(args.out_dir):
        os.makedirs(args.out_dir)

    total_scaffolds = sum(len(v) for v in genomes.values())
    written = 0
    empty = 0
    rows = []
    for i, group in enumerate(assigned):
        path = os.path.join(args.out_dir, '%s_%d.scaffolds' % (args.prefix, i))
        n_scaffolds = sum(len(genomes[g]) for g in group)
        # One scaffold name per line, which is what `inStrain compare -sc`
        # reads. Genomes in stb order inside a batch, so the file is readable
        # and diffable rather than ordered by the packing heuristic.
        with open(path, 'w') as fh:
            for genome in sorted(group, key=lambda g: order.index(g)):
                for scaffold in genomes[genome]:
                    fh.write('%s\n' % scaffold)
        rows.append((i, len(group), n_scaffolds))
        written += n_scaffolds
        if not group:
            empty += 1

    if written != total_scaffolds:
        raise SystemExit(
            'wrote %d scaffolds but the stb has %d; the partition lost or '
            'duplicated scaffolds' % (written, total_scaffolds))

    sizes = [r[2] for r in rows if r[1]]
    with open(args.manifest, 'w') as fh:
        fh.write('# partition_stb.py\n')
        fh.write('# stb: %s\n' % os.path.abspath(args.stb))
        fh.write('# genomes: %d\n' % len(order))
        fh.write('# scaffolds: %d\n' % total_scaffolds)
        fh.write('# batches requested: %d\n' % args.batches)
        fh.write('# batches with at least one genome: %d\n'
                 % (args.batches - empty))
        fh.write('# empty batches: %d (expected when genomes < batches)\n'
                 % empty)
        if sizes:
            fh.write('# scaffolds per non-empty batch: min %d, max %d, '
                     'mean %.1f\n'
                     % (min(sizes), max(sizes), float(sum(sizes)) / len(sizes)))
            fh.write('# balance: largest batch is %.2fx the mean\n'
                     % (max(sizes) / (float(sum(sizes)) / len(sizes))))
        fh.write('Batch\tGenomes\tScaffolds\n')
        for i, n_genomes, n_scaffolds in rows:
            fh.write('%d\t%d\t%d\n' % (i, n_genomes, n_scaffolds))

    print('partitioned %d genomes, %d scaffolds into %d batches'
          % (len(order), total_scaffolds, args.batches))
    if sizes:
        print('  scaffolds per non-empty batch: min %d, max %d, mean %.1f'
              % (min(sizes), max(sizes), float(sum(sizes)) / len(sizes)))
    if empty:
        print('  %d empty batch(es): fewer genomes than batches' % empty)
    return 0


if __name__ == '__main__':
    sys.exit(main())
