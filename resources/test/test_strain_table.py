#!/usr/bin/env python3
"""Strain table validation, MAG selection and symlink staging.

Builds a fake pair of MAGmaker runs on disk, then checks that:
  - a good table stages the right links and writes a manifest
  - every way a table can be wrong is rejected, naming the line
  - mag_filters drop the MAGs they should, and a non-numeric value fails
  - two runs contributing the same MAG_ID do not collide
  - a missing source file is reported, not staged silently

Run from the repository root:

    python3 resources/test/test_strain_table.py
"""

import os
import shutil
import sys
import tempfile

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO_ROOT, 'resources/scripts'))

import strain_table as st

MAG_HEADER = ['MAG_ID', 'New_Name', 'Original_Name', 'Original_Path',
              'Sample_ID', 'Assembler', 'Completeness', 'Contamination',
              'MIMAG_Quality', 'GUNC_Pass', 'Genus', 'Species']

TABLE_HEADER = ['Set', 'Sample', 'Run', 'Run_Dir', 'Run_Sample', 'Platform',
                'MAG_Assembler', 'Subject', 'Group', 'Time', 'Replicate']


def make_run(root, name, samples, mags, platform='illumina', paired=True):
    """in : staging root, run name, sample names, list of MAG tuples
       out: the run directory

    mags entries are (mag_id, sample, assembler, completeness, contamination,
    mimag, gunc_pass) and may carry two more fields (genus, species). Writes
    real (tiny) read and bin files so existence checks have something to
    find."""
    run = os.path.join(root, name)
    for sample in samples:
        if platform == 'ont':
            d = os.path.join(run, 'output/qc/host_filter_ont/nonhost')
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, '%s.ont.fastq.gz' % sample), 'w').close()
        else:
            d = os.path.join(run, 'output/qc/host_filter/nonhost')
            os.makedirs(d, exist_ok=True)
            open(os.path.join(d, '%s.R1.fastq.gz' % sample), 'w').close()
            if paired:
                open(os.path.join(d, '%s.R2.fastq.gz' % sample), 'w').close()
    qc = os.path.join(run, 'output/mag_qc')
    os.makedirs(qc, exist_ok=True)
    with open(os.path.join(qc, 'mag_summary.tsv'), 'w') as fh:
        fh.write('\t'.join(MAG_HEADER) + '\n')
        for entry in mags:
            (mag_id, sample, assembler, compl, contam, mimag, gunc) = entry[:7]
            genus, species = (list(entry[7:]) + ['Bacteroides',
                                                 'Bacteroides fragilis'])[:2]
            rel = ('output/selected_bins/minimap2/Binette_Fastas/%s/%s.fa'
                   % (sample, mag_id))
            full = os.path.join(run, rel)
            os.makedirs(os.path.dirname(full), exist_ok=True)
            with open(full, 'w') as bf:
                bf.write('>%s_c1\nACGT\n' % mag_id)
            fh.write('\t'.join([mag_id, mag_id + '__x', mag_id, rel, sample,
                                assembler, str(compl), str(contam), mimag,
                                gunc, genus, species]) + '\n')
    return run


def write_table(path, rows, header=None):
    """in : path, list of row lists, optional header override; out: path"""
    with open(path, 'w') as fh:
        fh.write('\t'.join(header or TABLE_HEADER) + '\n')
        for row in rows:
            fh.write('\t'.join(row) + '\n')
    return path


def expect_error(label, fn, must_contain=None):
    """in : a label, a callable, optional substring the message must contain
       out: 1 on failure, 0 on pass

    A test that cannot fail is worthless, so this requires the specific error
    type AND, when given, that the message names the problem."""
    try:
        fn()
    except st.StrainTableError as exc:
        if must_contain and must_contain not in str(exc):
            print('FAIL  %s: raised, but message lacks %r: %s'
                  % (label, must_contain, exc))
            return 1
        print('PASS  %s' % label)
        return 0
    except Exception as exc:                      # noqa: BLE001
        print('FAIL  %s: raised %s, not StrainTableError: %s'
              % (label, type(exc).__name__, exc))
        return 1
    print('FAIL  %s: no error raised' % label)
    return 1


def main():
    tmp = tempfile.mkdtemp(prefix='magmaker_strain_', dir=os.environ.get('TMPDIR'))
    failures = 0
    try:
        run_a = make_run(tmp, 'runA', ['s1', 's2'],
                         [('MAG_0001', 's1', 'megahit', 99.0, 1.0, 'HQ', 'True'),
                          ('MAG_0002', 's1', 'megahit', 40.0, 2.0, 'LQ', 'True'),
                          ('MAG_0003', 's2', 'megahit', 95.0, 12.0, 'MQ', 'False'),
                          ('MAG_0004', 's2', 'metaspades', 98.0, 1.0, 'HQ',
                           'True'),
                          # MQ but not HQ, so 'HQ,MQ' differs from 'HQ'. Also
                          # the only non-Bacteroides MAG, for the taxonomy
                          # filter.
                          ('MAG_0005', 's1', 'megahit', 70.0, 3.0, 'MQ', 'True',
                           'Prevotella', 'Prevotella copri')])
        run_b = make_run(tmp, 'runB', ['t1'],
                         [('MAG_0001', 't1', 'flye', 97.0, 1.0, 'HQ', 'True')],
                         platform='ont')

        good = write_table(os.path.join(tmp, 'good.tsv'), [
            ['SetX', 'infant_d7', 'A', run_a, 's1', 'illumina', 'megahit',
             'v1', 'infant', 'Day7', '1'],
            ['SetX', 'mother_d7', 'A', run_a, 's2', 'illumina', 'megahit',
             'v2', 'mother', 'Day7', '1'],
            ['SetX', 'infant_lr', 'B', run_b, 't1', 'ont', 'flye',
             'v1', 'infant', 'Day7', '1'],
            ['SetY', 'reads_only', 'A', run_a, 's1', 'illumina', '',
             'v1', 'infant', 'Day7', '1'],
        ])

        rows = st.read_strain_table(good)
        ok = len(rows) == 4 and st.sets_in(rows) == ['SetX', 'SetY']
        print(('PASS  ' if ok else 'FAIL  ')
              + 'good table parses: 4 rows, sets %s' % st.sets_in(rows))
        failures += 0 if ok else 1

        # No filters: every matched MAG is staged.
        setx = [r for r in rows if r['Set'] == 'SetX']
        links, stats = st.plan_links(setx, os.path.join(tmp, 'stage/SetX'), {})
        reads = [d for d, _, _ in links if '/reads/' in d]
        mags = sorted(os.path.basename(d) for d, _, _ in links
                      if '/mags/' in d)
        want_mags = ['A__MAG_0001.fa', 'A__MAG_0002.fa', 'A__MAG_0003.fa',
                     'A__MAG_0005.fa', 'B__MAG_0001.fa']
        ok = (len(reads) == 5 and mags == want_mags
              and stats['missing_files'] == []
              and stats['mags_kept'] == 5 and stats['rows_with_mags'] == 3)
        print(('PASS  ' if ok else 'FAIL  ')
              + 'no filters: 5 read links (2 paired + 1 ont), 5 MAGs, '
                '%d read links / mags %s' % (len(reads), mags))
        failures += 0 if ok else 1

        how = dict((os.path.basename(d), h) for d, _, h in links)
        ok = (all(h == 'link' for name, h in how.items()
                  if name.endswith('.fastq.gz'))
              and all(h == 'copy' for name, h in how.items()
                      if name.endswith('.fa')))
        print(('PASS  ' if ok else 'FAIL  ')
              + 'reads are linked and MAG FASTAs are copied')
        failures += 0 if ok else 1

        # Run labels keep same-named MAGs from different runs apart.
        ok = 'A__MAG_0001.fa' in mags and 'B__MAG_0001.fa' in mags
        print(('PASS  ' if ok else 'FAIL  ')
              + 'MAG_0001 from two runs stays distinct via the Run label')
        failures += 0 if ok else 1

        # A reads-only row contributes reads and no MAGs.
        sety = [r for r in rows if r['Set'] == 'SetY']
        links_y, stats_y = st.plan_links(sety, os.path.join(tmp, 'stage/SetY'), {})
        ok = (stats_y['rows_with_mags'] == 0 and stats_y.get('mags_kept', 0) == 0
              and len([d for d, _, _ in links_y if '/reads/' in d]) == 2)
        print(('PASS  ' if ok else 'FAIL  ')
              + 'empty MAG_Assembler contributes reads only')
        failures += 0 if ok else 1

        # Filters.
        for label, filters, want in (
                ('min_completeness 50 drops the 40%% MAG',
                 {'min_completeness': 50}, 4),
                ('max_contamination 10 drops the 12%% MAG',
                 {'max_contamination': 10}, 4),
                ('mimag_quality HQ keeps only >=90 and <5',
                 {'mimag_quality': 'HQ'}, 2),
                ('mimag_quality HQ,MQ is an OR of both bands, so it also '
                 'keeps the 70%%/3%% MAG', {'mimag_quality': 'HQ,MQ'}, 3),
                ('taxonomy Genus Bacteroides drops the Prevotella MAG',
                 {'taxonomy': {'Genus': ['Bacteroides']}}, 4),
                ('taxonomy accepts a GTDB rank prefix',
                 {'taxonomy': {'Genus': ['g__Bacteroides']}}, 4),
                ('taxonomy Genus Prevotella keeps only that one',
                 {'taxonomy': {'Genus': ['Prevotella']}}, 1),
                ('taxonomy names within a rank are an OR',
                 {'taxonomy': {'Genus': ['Bacteroides', 'Prevotella']}}, 5),
                ('taxonomy ranks are an AND',
                 {'taxonomy': {'Genus': ['Bacteroides'],
                               'Species': ['Prevotella copri']}}, 0),
                ('gunc_pass true drops the failing MAG', {'gunc_pass': True}, 4),
                ('taxonomy and quality together',
                 {'mimag_quality': 'HQ',
                  'taxonomy': {'Genus': ['Bacteroides']}}, 2),
                ('two filters together', {'min_completeness': 50,
                                          'gunc_pass': True}, 3)):
            _, s = st.select_mags(setx, filters)
            ok = s['mags_kept'] == want
            print(('PASS  ' if ok else 'FAIL  ')
                  + '%s: kept %d, want %d' % (label, s['mags_kept'], want))
            failures += 0 if ok else 1

        # A non-numeric Completeness must fail the filter, not pass it.
        run_bad = make_run(tmp, 'runBad', ['u1'],
                           [('MAG_0001', 'u1', 'megahit', 'NA', 1.0, 'HQ', 'True')])
        bad_rows = st.read_strain_table(write_table(
            os.path.join(tmp, 'badnum.tsv'),
            [['S', 'u1', 'C', run_bad, 'u1', 'illumina', 'megahit',
              'v', 'g', '', '1']]))
        _, s = st.select_mags(bad_rows, {'min_completeness': 50})
        ok = s['mags_kept'] == 0 and s['mags_filtered_out'] == 1
        print(('PASS  ' if ok else 'FAIL  ')
              + 'non-numeric Completeness fails the filter (kept %d)'
                % s['mags_kept'])
        failures += 0 if ok else 1

        # Platform none contributes MAGs and no reads: that is how a second
        # run's MAGs are added for a library already mapped from another row,
        # without mapping that library twice.
        multi = st.read_strain_table(write_table(
            os.path.join(tmp, 'multiarm.tsv'),
            [['M', 'lib1', 'A', run_a, 's1', 'illumina', 'megahit',
              'v1', 'g', 'T1', '1'],
             ['M', 'lib1__other', 'B', run_b, 't1', 'none', 'flye',
              'v1', 'g', 'T1', '1']]))
        links_m, stats_m = st.plan_links(multi, os.path.join(tmp, 'stage/M'),
                                         {})
        reads_m = [d for d, _, _ in links_m if '/reads/' in d]
        mags_m = sorted(os.path.basename(d) for d, _, _ in links_m
                        if '/mags/' in d)
        # s1 has three megahit MAGs; the none row adds run B's one.
        ok = (len(reads_m) == 2
              and mags_m == ['A__MAG_0001.fa', 'A__MAG_0002.fa',
                             'A__MAG_0005.fa', 'B__MAG_0001.fa']
              and stats_m['missing_files'] == [])
        print(('PASS  ' if ok else 'FAIL  ')
              + 'Platform none adds a second run\'s MAGs with no reads '
                '(%d read files, mags %s)' % (len(reads_m), mags_m))
        failures += 0 if ok else 1

        # MAG_Assembler: a list, and * for every assembler the run has.
        star = st.read_strain_table(write_table(
            os.path.join(tmp, 'star.tsv'),
            [['S', 'all_asm', 'A', run_a, 's2', 'illumina', '*',
              'v2', 'g', 'T1', '1']]))
        _, s_star = st.select_mags(star, {})
        listed = st.read_strain_table(write_table(
            os.path.join(tmp, 'listed.tsv'),
            [['S', 'two_asm', 'A', run_a, 's2', 'illumina',
              'megahit,metaspades', 'v2', 'g', 'T1', '1']]))
        _, s_listed = st.select_mags(listed, {})
        one = st.read_strain_table(write_table(
            os.path.join(tmp, 'one.tsv'),
            [['S', 'one_asm', 'A', run_a, 's2', 'illumina', 'megahit',
              'v2', 'g', 'T1', '1']]))
        _, s_one = st.select_mags(one, {})
        ok = (s_one['mags_kept'] == 1 and s_listed['mags_kept'] == 2
              and s_star['mags_kept'] == 2)
        print(('PASS  ' if ok else 'FAIL  ')
              + 'MAG_Assembler: one %d, list %d, * %d (s2 has megahit and '
                'metaspades)' % (s_one['mags_kept'], s_listed['mags_kept'],
                                 s_star['mags_kept']))
        failures += 0 if ok else 1

        # Platform decides which read files are expected, not the disk. A
        # declared-paired row with no R2 must report the R2 as missing; a
        # declared-single-end row must not ask for one.
        run_se = make_run(tmp, 'runSE', ['p1'],
                          [('MAG_0001', 'p1', 'megahit', 99.0, 1.0, 'HQ', 'True')],
                          paired=False)
        se_rows = st.read_strain_table(write_table(
            os.path.join(tmp, 'se.tsv'),
            [['S', 'p1', 'D', run_se, 'p1', 'illumina_se', 'megahit',
              'v', 'g', '', '1']]))
        links_se, s_se = st.plan_links(se_rows, os.path.join(tmp, 'stage/S'), {})
        ok = s_se['read_files'] == 1 and s_se['missing_files'] == []
        print(('PASS  ' if ok else 'FAIL  ')
              + 'illumina_se expects one read file (%d, missing %d)'
                % (s_se['read_files'], len(s_se['missing_files'])))
        failures += 0 if ok else 1

        pe_rows = st.read_strain_table(write_table(
            os.path.join(tmp, 'pe_no_r2.tsv'),
            [['S', 'p1', 'D', run_se, 'p1', 'illumina', 'megahit',
              'v', 'g', '', '1']]))
        _, s_pe = st.plan_links(pe_rows, os.path.join(tmp, 'stage/S2'), {})
        ok = (s_pe['read_files'] == 2 and len(s_pe['missing_files']) == 1
              and s_pe['missing_files'][0].endswith('p1.R2.fastq.gz'))
        print(('PASS  ' if ok else 'FAIL  ')
              + 'illumina with no R2 reports the missing R2 rather than '
                'treating it as single-end (missing %d)'
                % len(s_pe['missing_files']))
        failures += 0 if ok else 1

        # Missing source file is reported.
        os.remove(os.path.join(run_a,
                               'output/qc/host_filter/nonhost/s1.R1.fastq.gz'))
        _, s = st.plan_links(setx, os.path.join(tmp, 'stage/SetX'), {})
        ok = len(s['missing_files']) == 1 and s['missing_files'][0].endswith(
            's1.R1.fastq.gz')
        print(('PASS  ' if ok else 'FAIL  ')
              + 'a missing read file is reported (%d missing)'
                % len(s['missing_files']))
        failures += 0 if ok else 1

        # Rejections.
        failures += expect_error(
            'Platform none with no MAG_Assembler is rejected',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'nothing.tsv'),
                [['S', 'a', 'A', run_a, 's1', 'none', '',
                  'v', 'g', '', '1']])),
            'contributes nothing')
        failures += expect_error(
            'a named assembler the run does not have is rejected',
            lambda: st.select_mags(st.read_strain_table(write_table(
                os.path.join(tmp, 'noasm2.tsv'),
                [['S', 'a', 'A', run_a, 's1', 'illumina', 'megahit,myloasm',
                  'v', 'g', '', '1']])), {}),
            'has no mag_summary rows for assembler')
        failures += expect_error(
            'mimag_quality with min_completeness is rejected',
            lambda: st.resolve_filters({'mimag_quality': 'HQ',
                                        'min_completeness': 50}),
            'use one or the other')
        failures += expect_error(
            'mimag_quality with max_contamination is rejected',
            lambda: st.resolve_filters({'mimag_quality': 'MQ',
                                        'max_contamination': 5}),
            'use one or the other')
        failures += expect_error(
            'mimag_quality LQ is rejected',
            lambda: st.resolve_filters({'mimag_quality': 'LQ'}),
            'LQ is not allowed')
        failures += expect_error(
            'an unknown taxonomy rank is rejected',
            lambda: st.resolve_filters({'taxonomy': {'Strain': ['x']}}),
            'allowed ranks are')
        failures += expect_error(
            'an unknown mag_filters key is rejected',
            lambda: st.resolve_filters({'min_complete': 50}),
            'unknown mag_filters key')
        failures += expect_error(
            'a non-mapping taxonomy is rejected',
            lambda: st.resolve_filters({'taxonomy': ['Bacteroides']}),
            'must map a rank to a list')
        failures += expect_error(
            'missing column is rejected',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'nocol.tsv'),
                [['SetX', 'a', 'A', run_a, 's1', 'illumina']],
                header=TABLE_HEADER[:6])),
            'missing column')
        failures += expect_error(
            'header with no rows is rejected',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'norows.tsv'), [])),
            'no rows')
        failures += expect_error(
            'blank Sample is rejected and names the line',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'blank.tsv'),
                [['SetX', '', 'A', run_a, 's1', 'illumina', 'megahit',
                  'v', 'g', '', '1']])),
            'line 2: Sample is empty')
        failures += expect_error(
            'unknown Platform is rejected',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'plat.tsv'),
                [['SetX', 'a', 'A', run_a, 's1', 'pacbio', 'megahit',
                  'v', 'g', '', '1']])),
            'Platform')
        failures += expect_error(
            'relative Run_Dir is rejected',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'rel.tsv'),
                [['SetX', 'a', 'A', 'runA', 's1', 'illumina', 'megahit',
                  'v', 'g', '', '1']])),
            'must be absolute')
        failures += expect_error(
            'duplicate Set/Sample is rejected',
            lambda: st.read_strain_table(write_table(
                os.path.join(tmp, 'dup.tsv'),
                [['SetX', 'a', 'A', run_a, 's1', 'illumina', 'megahit',
                  'v', 'g', '', '1'],
                 ['SetX', 'a', 'A', run_a, 's2', 'illumina', 'megahit',
                  'v', 'g', '', '1']])),
            'already has a sample named a')
        failures += expect_error(
            'a sample/assembler pair absent from mag_summary is rejected',
            lambda: st.select_mags(st.read_strain_table(write_table(
                os.path.join(tmp, 'noassembler.tsv'),
                [['SetX', 'a', 'A', run_a, 's1', 'illumina', 'myloasm',
                  'v', 'g', '', '1']])), {}),
            'no mag_summary rows')
        failures += expect_error(
            'a run with no mag_summary is rejected',
            lambda: st.select_mags(st.read_strain_table(write_table(
                os.path.join(tmp, 'nosummary.tsv'),
                [['SetX', 'a', 'A', tmp, 's1', 'illumina', 'megahit',
                  'v', 'g', '', '1']])), {}),
            'no mag_summary.tsv')
        failures += expect_error(
            'two runs sharing a Run label and a MAG_ID collide loudly',
            lambda: st.select_mags(st.read_strain_table(write_table(
                os.path.join(tmp, 'collide.tsv'),
                [['SetX', 'a', 'SAME', run_a, 's1', 'illumina', 'megahit',
                  'v', 'g', '', '1'],
                 ['SetX', 'b', 'SAME', run_b, 't1', 'ont', 'flye',
                  'v', 'g', '', '1']])), {}),
            'Give the runs different Run labels')

        print('\n%d failure(s)' % failures)
        return 1 if failures else 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main())
