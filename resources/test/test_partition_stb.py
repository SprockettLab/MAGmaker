#!/usr/bin/env python3
"""Checks for partition_stb.py.

The properties that matter: every scaffold lands in exactly one batch, no
genome is split, batches are balanced by SCAFFOLD count rather than genome
count, and the partition is reproducible.

Run: python3 resources/test/test_partition_stb.py
"""

import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, '..', 'scripts', 'partition_stb.py')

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


def write_stb(path, spec):
    """spec: {genome: scaffold count}, written in insertion order"""
    with open(path, 'w') as fh:
        for genome, n in spec.items():
            for i in range(n):
                fh.write('%s_scaffold_%d\t%s\n' % (genome, i, genome))


def read_batches(out_dir, batches, prefix='batch'):
    """out: list of (genomes set, scaffold list) per batch

    The batch files are plain scaffold lists, one name per line, which is what
    `inStrain compare -sc` reads. The fixture names scaffolds
    '<genome>_scaffold_<n>', so the genome is recovered from the name."""
    result = []
    for i in range(batches):
        path = os.path.join(out_dir, '%s_%d.scaffolds' % (prefix, i))
        genomes, scaffolds = set(), []
        if os.path.exists(path):
            with open(path) as fh:
                for line in fh:
                    name = line.rstrip('\n').strip()
                    if not name:
                        continue
                    if '\t' in name:
                        raise AssertionError(
                            'batch file has a tab, so it is an stb and not a '
                            'scaffold list: %r' % name)
                    scaffolds.append(name)
                    genomes.add(name.rsplit('_scaffold_', 1)[0])
        result.append((genomes, scaffolds))
    return result


def run(stb, batches, out_dir, manifest):
    return subprocess.run(
        [sys.executable, SCRIPT, '--stb', stb, '--batches', str(batches),
         '--out-dir', out_dir, '--manifest', manifest],
        capture_output=True, text=True)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        # Deliberately lopsided: one genome holds more scaffolds than many
        # small ones together, which is what real MAG sets look like.
        spec = {'big': 100, 'mid_a': 30, 'mid_b': 30, 'mid_c': 25}
        for i in range(10):
            spec['small_%d' % i] = 3
        stb = os.path.join(tmp, 'megamag.stb')
        write_stb(stb, spec)
        total = sum(spec.values())

        out_dir = os.path.join(tmp, 'batches')
        manifest = os.path.join(tmp, 'manifest.tsv')
        res = run(stb, 4, out_dir, manifest)
        check('it succeeds', 0, res.returncode)

        batches = read_batches(out_dir, 4)
        all_scaffolds = [s for _, ss in batches for s in ss]
        check('every scaffold appears exactly once', total,
              len(all_scaffolds))
        check('and none is duplicated', len(all_scaffolds),
              len(set(all_scaffolds)))

        # No genome split across batches.
        seen = {}
        split = []
        for i, (genomes, _) in enumerate(batches):
            for g in genomes:
                if g in seen:
                    split.append(g)
                seen[g] = i
        check('no genome is split across batches', [], split)
        check('every genome is placed', len(spec), len(seen))

        # Balance: the largest batch must be closer to the mean than a
        # genome-count split would give. With 14 genomes in 4 batches, a
        # naive even-genome split puts 'big' (100 of 191) with 2-3 others.
        sizes = sorted(len(ss) for _, ss in batches)
        check('the biggest batch is the one holding the biggest genome',
              True, sizes[-1] >= 100)
        check('the other batches share the rest roughly evenly', True,
              max(sizes[:-1]) - min(sizes[:-1]) <= 10)

        text = open(manifest).read()
        check('the manifest counts genomes', True, '# genomes: 14' in text)
        check('and scaffolds', True, '# scaffolds: %d' % total in text)
        check('and reports balance against the mean', True,
              '# balance: largest batch is' in text)
        check('and has a row per batch', 4,
              sum(1 for line in text.splitlines()
                  if line and not line.startswith('#')
                  and not line.startswith('Batch')))

        # Reproducible: the same input must give the same partition, or a
        # resumed workflow would compare different genomes together.
        out2 = os.path.join(tmp, 'batches2')
        run(stb, 4, out2, os.path.join(tmp, 'manifest2.tsv'))
        check('the partition is reproducible',
              [sorted(g) for g, _ in batches],
              [sorted(g) for g, _ in read_batches(out2, 4)])

        # More batches than genomes: still exactly N files, some empty.
        out3 = os.path.join(tmp, 'batches3')
        res = run(stb, 20, out3, os.path.join(tmp, 'manifest3.tsv'))
        check('more batches than genomes succeeds', 0, res.returncode)
        b3 = read_batches(out3, 20)
        check('exactly N files are written', 20,
              len([1 for i in range(20)
                   if os.path.exists(os.path.join(out3, 'batch_%d.scaffolds' % i))]))
        check('the empty ones are empty', 6,
              sum(1 for g, _ in b3 if not g))
        check('and all scaffolds are still placed', total,
              sum(len(ss) for _, ss in b3))
        check('the manifest names the empty batches', True,
              '# empty batches: 6' in open(
                  os.path.join(tmp, 'manifest3.tsv')).read())

        # One batch is the degenerate case and must still work.
        out4 = os.path.join(tmp, 'batches4')
        run(stb, 1, out4, os.path.join(tmp, 'manifest4.tsv'))
        b4 = read_batches(out4, 1)
        check('one batch holds everything', total, len(b4[0][1]))

        # Failure modes.
        res = run(stb, 0, os.path.join(tmp, 'b0'),
                  os.path.join(tmp, 'm0.tsv'))
        check('zero batches is refused', 1, res.returncode)

        bad = os.path.join(tmp, 'bad.stb')
        with open(bad, 'w') as fh:
            fh.write('scaffold_with_no_genome\n')
        res = run(bad, 2, os.path.join(tmp, 'bb'),
                  os.path.join(tmp, 'mb.tsv'))
        check('a malformed stb line fails', 1, res.returncode)
        check('and names the line', True, 'line 1' in res.stderr)

        empty = os.path.join(tmp, 'empty.stb')
        open(empty, 'w').close()
        res = run(empty, 2, os.path.join(tmp, 'be'),
                  os.path.join(tmp, 'me.tsv'))
        check('an empty stb fails', 1, res.returncode)

    print('\n%d passed, %d failed' % (len(PASS), len(FAIL)))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
