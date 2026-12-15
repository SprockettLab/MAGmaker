#!/usr/bin/env python3
"""Call contig circularity from a SPAdes assembly graph.

The assembly graph is the only direct evidence of circularity a short-read
assembly gives. A circular element is a path through the graph that returns to
where it started.

Why this is not a one-line grep
-------------------------------
GFA segment names and contig names do not overlap at all. Measured on a
metaSPAdes 4.3.0 assembly (2026-12-14): 543,569 contigs named
`NODE_100000_length_478_cov_1.572104`, 560,661 GFA segments named as bare edge
IDs like `10001`, and ZERO names in common. There is no direct join, and an
extractor written on the assumption that there is would match nothing.

`contigs.paths` is the bridge. It gives, for each contig, the ordered list of
signed edges the contig traverses:

    NODE_1_length_164948_cov_90.232514
    14705+
    NODE_1_length_164948_cov_90.232514'
    14705-
    NODE_2_length_122163_cov_90.435229
    14841+,573323+

An entry whose name ends in `'` is the reverse-complement path of the one
before it and is skipped, since it describes the same contig.

The rule
--------
A contig is circular when the graph holds a link from the END of the last edge
of its path to the START of the first edge, at the orientations the path uses.
A single-edge path needs a self-link, which is the `L 14063 + 14063 +` case.

GFA links are symmetric under reverse complement: `L a sa b sb` also means
`L b flip(sb) a flip(sa)`. Both directions are stored, or a circle whose link
happens to be written the other way round would be missed.

Not circular is NOT proof of linear: a contig can be a genuine circle whose
closing link the assembler never resolved. The output says `no_closing_link`
rather than `linear` for that reason.

This is MAGmaker's canonical copy, run by rule assembly_graph_circularity in
assemble.smk. The SPAdes rules move the graph and contigs.paths out of the
SPAdes output directory as temp() files; this rule consumes them, and
Snakemake deletes them afterwards, so a run keeps a few kilobytes of calls per
assembly instead of a graph that is 1.5 to 3 times the contigs FASTA.

--assembler and --sample are written into every row, so one table per assembly
merges into a run-wide one without re-deriving provenance from the path.

Usage:
    python3 assembly_graph_circularity.py --spades-dir DIR --out PREFIX
    python3 assembly_graph_circularity.py --gfa G --paths P --contigs C \\
        --out PREFIX [--assembler NAME] [--sample NAME]
"""

import argparse
import hashlib
import os
import sys

FLIP = {'+': '-', '-': '+'}


class CircularityError(Exception):
    pass


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_links(path):
    """in : a GFA; out: (set of (from, from_sign, to, to_sign), stats)

    Both orientations of every link are stored. A GFA L line is an edge
    between two segment ends, and writing it the other way round describes
    the same edge, so a circle closed by a link recorded in the opposite
    direction would otherwise look open.
    """
    if not os.path.exists(path):
        raise CircularityError('no GFA at %s' % path)
    links = set()
    stats = {'S': 0, 'L': 0, 'self_links': 0}
    with open(path) as fh:
        for line in fh:
            if line.startswith('S\t'):
                stats['S'] += 1
            elif line.startswith('L\t'):
                parts = line.rstrip('\n').split('\t')
                if len(parts) < 5:
                    continue
                a, sa, b, sb = parts[1], parts[2], parts[3], parts[4]
                if sa not in FLIP or sb not in FLIP:
                    continue
                stats['L'] += 1
                if a == b:
                    stats['self_links'] += 1
                links.add((a, sa, b, sb))
                links.add((b, FLIP[sb], a, FLIP[sa]))
    if not stats['S']:
        raise CircularityError('%s has no S lines; is it a GFA?' % path)
    return links, stats


def parse_edge(token):
    """in : a path token like 14705+; out: (edge id, sign)"""
    token = token.strip()
    if not token or token[-1] not in FLIP:
        return None
    return token[:-1], token[-1]


def read_paths(path):
    """in : a contigs.paths; out: ({contig: [(edge, sign), ...]}, stats)

    Reverse-complement entries, whose name ends in ', are skipped: they
    describe the same contig as the entry before them.

    A ';' in a path marks a break, which scaffolding introduces. A contig
    whose path is broken is recorded with has_gap so it can be excluded
    rather than silently treated as one continuous traversal.
    """
    if not os.path.exists(path):
        raise CircularityError('no contigs.paths at %s' % path)
    out = {}
    gaps = set()
    stats = {'entries': 0, 'reverse_entries': 0, 'contigs': 0, 'gapped': 0}
    name = None
    with open(path) as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if not line[0].isdigit() and ('+' not in line and '-' not in line
                                          or line.startswith('NODE')):
                # A name line.
                stats['entries'] += 1
                if line.endswith("'"):
                    stats['reverse_entries'] += 1
                    name = None
                else:
                    name = line
                continue
            if name is None:
                continue
            if ';' in line:
                gaps.add(name)
            edges = []
            for chunk in line.replace(';', ',').split(','):
                parsed = parse_edge(chunk)
                if parsed:
                    edges.append(parsed)
            if edges:
                out.setdefault(name, []).extend(edges)
            name = None
    stats['contigs'] = len(out)
    stats['gapped'] = len(gaps)
    if not out:
        raise CircularityError(
            '%s yielded no contig paths; the format is not what this script '
            'expects' % path)
    return out, gaps, stats


def read_contig_names(path):
    """in : contigs.fasta; out: the set of header first tokens"""
    if not os.path.exists(path):
        raise CircularityError('no contigs.fasta at %s' % path)
    names = set()
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                token = line[1:].strip().split()
                if token:
                    names.add(token[0])
    if not names:
        raise CircularityError('%s holds no sequences' % path)
    return names


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--spades-dir',
                    help='a SPAdes output directory holding all three files')
    ap.add_argument('--gfa')
    ap.add_argument('--paths')
    ap.add_argument('--contigs')
    ap.add_argument('--out', required=True, help='output path prefix')
    ap.add_argument('--assembler', default='',
                    help='written into every row, for merging')
    ap.add_argument('--sample', default='',
                    help='written into every row, for merging')
    args = ap.parse_args()

    if args.spades_dir:
        gfa = args.gfa or os.path.join(args.spades_dir,
                                       'assembly_graph_with_scaffolds.gfa')
        paths = args.paths or os.path.join(args.spades_dir, 'contigs.paths')
        contigs = args.contigs or os.path.join(args.spades_dir,
                                               'contigs.fasta')
    else:
        missing = [n for n, v in (('--gfa', args.gfa), ('--paths', args.paths),
                                  ('--contigs', args.contigs)) if not v]
        if missing:
            raise CircularityError(
                'give --spades-dir, or all of %s' % ', '.join(missing))
        gfa, paths, contigs = args.gfa, args.paths, args.contigs

    links, gfa_stats = read_links(gfa)
    contig_paths, gapped, path_stats = read_paths(paths)
    contig_names = read_contig_names(contigs)

    # Every contig must have a path. One without means the join is wrong, and
    # a wrong join assigns circularity to the wrong contigs, which is a silent
    # wrong answer rather than an error.
    without_path = sorted(contig_names - set(contig_paths))
    extra_paths = sorted(set(contig_paths) - contig_names)

    out_dir = os.path.dirname(os.path.abspath(args.out + '_params.txt'))
    if out_dir and not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    columns = ['Assembler', 'Sample', 'Contig', 'Circular', 'Evidence',
               'N_Edges', 'First_Edge', 'Last_Edge', 'Has_Gap']
    prefix = [args.assembler, args.sample]
    circular = 0
    single_edge_circles = 0
    with open(args.out + '.tsv', 'w') as fh:
        fh.write('\t'.join(columns) + '\n')
        for name in sorted(contig_names):
            edges = contig_paths.get(name, [])
            if not edges:
                fh.write('\t'.join(prefix + [name, 'NA', 'no_path', '0', '',
                                             '',
                                             'yes' if name in gapped
                                             else 'no'])
                         + '\n')
                continue
            first_edge, first_sign = edges[0]
            last_edge, last_sign = edges[-1]
            closes = (last_edge, last_sign, first_edge, first_sign) in links
            if closes:
                circular += 1
                evidence = ('self_link' if len(edges) == 1
                            else 'path_closes')
                if len(edges) == 1:
                    single_edge_circles += 1
            else:
                evidence = 'no_closing_link'
            fh.write('\t'.join(prefix + [
                name, 'yes' if closes else 'no', evidence, str(len(edges)),
                first_edge + first_sign, last_edge + last_sign,
                'yes' if name in gapped else 'no']) + '\n')

    n = len(contig_names)

    def pct(part, whole):
        return '%.2f%%' % (100.0 * part / whole) if whole else 'NA'

    with open(args.out + '_params.txt', 'w') as fh:
        fh.write('script: %s\n\n' % os.path.abspath(__file__))
        for label, path in (('GFA', gfa), ('contigs.paths', paths),
                            ('contigs.fasta', contigs)):
            fh.write('%s: %s\n  md5: %s\n' % (label, os.path.abspath(path),
                                              md5(path)))
        fh.write('\nGFA S lines (segments): %d\n' % gfa_stats['S'])
        fh.write('GFA L lines (links): %d\n' % gfa_stats['L'])
        fh.write('  of those, self-links: %d of %d (%s)\n'
                 % (gfa_stats['self_links'], gfa_stats['L'],
                    pct(gfa_stats['self_links'], gfa_stats['L'])))
        fh.write('\ncontigs.paths entries: %d, of which reverse-complement '
                 '(skipped): %d\n'
                 % (path_stats['entries'], path_stats['reverse_entries']))
        fh.write('contigs with a path: %d\n' % path_stats['contigs'])
        fh.write('paths containing a gap (;): %d\n' % path_stats['gapped'])
        fh.write('\ncontigs in contigs.fasta: %d\n' % n)
        fh.write('contigs with NO path (join failure if non-zero): %d of %d '
                 '(%s)\n' % (len(without_path), n, pct(len(without_path), n)))
        if without_path:
            fh.write('  first few: %s\n' % ', '.join(without_path[:5]))
        fh.write('paths with no matching contig: %d\n' % len(extra_paths))
        fh.write('\nCIRCULAR: %d of %d (%s)\n' % (circular, n, pct(circular, n)))
        fh.write('  single-edge (self-link): %d of %d (%s)\n'
                 % (single_edge_circles, circular,
                    pct(single_edge_circles, circular)))
        fh.write('  multi-edge (path closes): %d of %d (%s)\n'
                 % (circular - single_edge_circles, circular,
                    pct(circular - single_edge_circles, circular)))
        fh.write('\nTHE RULE: a contig is circular when the graph holds a link\n'
                 'from the END of the last edge of its path to the START of the\n'
                 'first, at the orientations the path uses. A single-edge path\n'
                 'needs a self-link. Both orientations of every GFA link are\n'
                 'stored, since L a sa b sb and L b flip(sb) a flip(sa)\n'
                 'describe the same edge.\n')
        fh.write('\nNOT CIRCULAR IS NOT LINEAR. A contig can be a real circle\n'
                 'whose closing link the assembler never resolved, so the\n'
                 'Evidence column says no_closing_link rather than linear.\n')
        fh.write('\nNothing is sampled: every contig in contigs.fasta gets a\n'
                 'row, and a contig with no path is reported rather than\n'
                 'dropped.\n')

    print('contigs: %d' % n)
    print('circular: %d of %d (%s)' % (circular, n, pct(circular, n)))
    print('  single-edge self-links: %d' % single_edge_circles)
    print('  multi-edge closing paths: %d' % (circular - single_edge_circles))
    print('contigs with no path: %d' % len(without_path))
    print('wrote %s.tsv' % args.out)
    print('wrote %s_params.txt' % args.out)
    if without_path:
        sys.stderr.write(
            '\n%d of %d contigs have no path in %s. The join is incomplete, so '
            'their circularity is unknown rather than no.\n'
            % (len(without_path), n, paths))
        return 1
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except CircularityError as exc:
        sys.stderr.write('%s\n' % exc)
        sys.exit(1)
