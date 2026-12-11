#!/usr/bin/env python3
"""Reads and validates a strain table, and plans the symlink staging for it.

A strain table names the samples and MAGs of one or more cross-run analysis
sets. It is the only input that says where data comes from, so it is also the
record of what went into an analysis.

Why this exists as its own stage: dereplicating MAGs and mapping every sample
to the result is a CROSS-SAMPLE analysis choice, not part of per-sample genome
recovery, and MAGmaker already keeps such choices out of the per-sample
pipeline (see the scope note in resources/snakefiles/virus.smk). It is also
not something to run on every arm by default: a strain analysis may draw on
several runs at once, and which ones is a decision per analysis.

Why staging by symlink: every path inside a MAGmaker run is relative to that
run's directory, and a strain set may span several runs in different places
(this project moved runs between filesystems in December 2026). Linking the
chosen inputs into one directory lets every downstream rule use relative paths
again, and costs no disk.

The table is tab-separated with a header. Columns:

  Set             analysis set name; rows sharing a Set are analyzed together
  Sample          unique label for this sample within the Set. Becomes the
                  staged read name, the BAM name, and AlleleFlux's sample_id
  Run             short label for the source run, used to keep MAG names
                  unique when a Set draws on more than one run
  Run_Dir         absolute path to the MAGmaker run directory
  Run_Sample      the sample's name inside Run_Dir
  Platform        illumina (paired), illumina_se (single-end), ont, or none.
                  Selects the host-filtered read location and which files are
                  required. `none` contributes MAGs and no reads, which is how
                  one library's MAGs from a SECOND run are added without
                  mapping that library twice
  MAG_Assembler   the assembler whose MAGs this sample contributes, matched
                  against mag_summary.tsv's Assembler column. A comma-separated
                  list takes several; `*` takes every assembler the run has for
                  that sample. Empty means the sample contributes reads only
  Subject         subject (animal) identifier; AlleleFlux subjectID
  Group           group label; AlleleFlux group
  Time            timepoint; AlleleFlux time. Empty for a single-timepoint set
  Replicate       AlleleFlux replicate

Sample is deliberately separate from Run_Sample: the same animal and timepoint
can appear in two runs under different names, and a Set needs one label per
sample that does not change when the source run does.

Quality filters on which MAGs are taken are NOT table columns. They are one
config setting per analysis (config['strain']['mag_filters']), so a set cannot
end up with different thresholds on different rows.
"""

import os

REQUIRED_COLUMNS = ['Set', 'Sample', 'Run', 'Run_Dir', 'Run_Sample',
                    'Platform', 'MAG_Assembler', 'Subject', 'Group', 'Time',
                    'Replicate']

PLATFORMS = ('illumina', 'illumina_se', 'ont', 'none')

# MAG_Assembler value meaning "every assembler this run has for this sample".
ALL_ASSEMBLERS = '*'

# Host-filtered reads, relative to a run directory. The paired and single-end
# short-read filters write to the same place; the long-read filter does not.
ILLUMINA_READS = 'output/qc/host_filter/nonhost/{sample}.{read}.fastq.gz'
ONT_READS = 'output/qc/host_filter_ont/nonhost/{sample}.ont.fastq.gz'

MAG_SUMMARY = 'output/mag_qc/mag_summary.tsv'


class StrainTableError(Exception):
    """A strain table that cannot be used, with the reason."""


def _rows(path):
    """in : a tab-separated file with a header
       out: list of dicts, one per non-blank line

    Fields are padded to the header width: these tables are edited by hand and
    in spreadsheets, both of which drop trailing empty columns."""
    with open(path) as fh:
        lines = [ln.rstrip('\n') for ln in fh]
    lines = [ln for ln in lines if ln.strip()]
    if not lines:
        raise StrainTableError('%s is empty' % path)
    header = lines[0].split('\t')
    out = []
    for i, ln in enumerate(lines[1:], start=2):
        parts = ln.split('\t')
        if len(parts) > len(header):
            raise StrainTableError(
                '%s line %d has %d fields for %d columns'
                % (path, i, len(parts), len(header)))
        parts += [''] * (len(header) - len(parts))
        row = dict(zip(header, parts))
        row['_line'] = i
        out.append(row)
    return header, out


def read_strain_table(path):
    """in : path to a strain table
       out: list of row dicts, values stripped

    Raises StrainTableError on a table that cannot be used: a missing column,
    a blank required value, an unknown Platform, a relative Run_Dir, or a
    (Set, Sample) pair used twice. Every check names the line."""
    header, rows = _rows(path)
    missing = [c for c in REQUIRED_COLUMNS if c not in header]
    if missing:
        raise StrainTableError('%s is missing column(s): %s'
                               % (path, ', '.join(missing)))
    if not rows:
        raise StrainTableError('%s has a header but no rows' % path)

    seen = {}
    for row in rows:
        for key in header:
            row[key] = row[key].strip()
        line = row['_line']
        for col in ('Set', 'Sample', 'Run', 'Run_Dir', 'Run_Sample', 'Platform'):
            if not row[col]:
                raise StrainTableError('%s line %d: %s is empty'
                                       % (path, line, col))
        if row['Platform'] not in PLATFORMS:
            raise StrainTableError(
                '%s line %d: Platform is %r, expected one of %s'
                % (path, line, row['Platform'], ' '.join(PLATFORMS)))
        if not os.path.isabs(row['Run_Dir']):
            raise StrainTableError(
                '%s line %d: Run_Dir must be absolute, got %r'
                % (path, line, row['Run_Dir']))
        if row['Platform'] == 'none' and not row['MAG_Assembler']:
            raise StrainTableError(
                '%s line %d: Platform none with no MAG_Assembler contributes '
                'nothing. Give an assembler, or remove the row.'
                % (path, line))
        key = (row['Set'], row['Sample'])
        if key in seen:
            raise StrainTableError(
                '%s line %d: Set %s already has a sample named %s on line %d'
                % (path, line, row['Set'], row['Sample'], seen[key]))
        seen[key] = line
    return rows


def sets_in(rows):
    """in : strain table rows; out: the Set names, in first-seen order"""
    out = []
    for row in rows:
        if row['Set'] not in out:
            out.append(row['Set'])
    return out


def read_paths(row):
    """in : one strain table row
       out: list of (read_label, absolute path) for its host-filtered reads;
            empty for a Platform `none` row, which contributes MAGs only

    Which files are expected comes from Platform, NOT from what happens to be
    on disk. Inferring "single-end" from a missing R2 would stage a paired
    sample as single-end whenever its R2 was lost or never finished copying,
    and the analysis would then run on half the reads with nothing to show it.
    Say illumina_se to mean single-end; plan_links then reports a missing R2
    of an `illumina` row as the missing file it is."""
    run = row['Run_Dir']
    if row['Platform'] == 'none':
        return []
    if row['Platform'] == 'ont':
        return [('ont', os.path.join(run, ONT_READS.format(
            sample=row['Run_Sample'])))]
    wanted = ['R1'] if row['Platform'] == 'illumina_se' else ['R1', 'R2']
    return [(read, os.path.join(run, ILLUMINA_READS.format(
        sample=row['Run_Sample'], read=read))) for read in wanted]


def read_mag_summary(run_dir):
    """in : a MAGmaker run directory
       out: list of mag_summary.tsv row dicts

    MAG_ID is unique within a run but not across runs, which is why the staged
    name carries the table's Run label."""
    path = os.path.join(run_dir, MAG_SUMMARY)
    if not os.path.exists(path):
        raise StrainTableError('no mag_summary.tsv at %s' % path)
    _, rows = _rows(path)
    return rows


# MAGmaker's MIMAG_Quality column is derived from completeness and
# contamination alone (make_mag_summary.py: HQ is >= 90 and < 5, MQ is >= 50
# and < 10, everything else LQ). So mimag_quality here is shorthand that SETS
# those two bounds, rather than a third independent test.
MIMAG_BANDS = {
    'HQ': (90.0, 5.0),
    'MQ': (50.0, 10.0),
}

# Ranks that may be filtered on, named exactly as mag_summary.tsv names them.
TAXONOMY_RANKS = ('Domain', 'Phylum', 'Class', 'Order', 'Family', 'Genus',
                  'Species')

FILTER_KEYS = ('min_completeness', 'max_contamination', 'mimag_quality',
               'gunc_pass', 'taxonomy',
               # Written by resolve_filters; listed so resolving twice is a
               # no-op rather than an unknown-key error.
               '_mimag_quality')


def _strip_rank_prefix(value):
    """in : a taxon name; out: it without a GTDB rank prefix

    GTDB writes g__Name; mag_summary's rank columns are usually bare.
    Comparing both ways means a config entry works either way round."""
    value = value.strip()
    if len(value) > 3 and value[1:3] == '__':
        return value[3:]
    return value


def resolve_filters(filters):
    """in : the config['strain']['mag_filters'] dict
       out: a dict with mimag_quality translated into numeric bounds

    mimag_quality lists one or more MIMAG bands, and a MAG passes if it is in
    ANY of them: 'HQ,MQ' means HQ or MQ. Because the bands are nested regions
    of the same two axes, their union is just the loosest bound on each axis.

    Setting mimag_quality together with min_completeness or max_contamination
    is an ERROR, not a merge. They describe the same two numbers, so a config
    carrying both says the same thing twice and invites the two halves to
    drift apart; whichever lost would do so silently.

    LQ is rejected: it is the leftover region (completeness < 50 OR
    contamination >= 10), which is not expressible as a single pair of bounds,
    and a MAG in it is not a usable mapping reference anyway."""
    filters = dict(filters or {})
    unknown = [k for k in filters if k not in FILTER_KEYS]
    if unknown:
        raise StrainTableError(
            'unknown mag_filters key(s): %s. Known keys: %s'
            % (', '.join(sorted(unknown)), ', '.join(FILTER_KEYS)))

    quality = filters.pop('mimag_quality', None)
    if quality:
        clashing = [k for k in ('min_completeness', 'max_contamination')
                    if filters.get(k) is not None]
        if clashing:
            raise StrainTableError(
                'mag_filters sets mimag_quality (%s) and also %s. '
                'mimag_quality IS a completeness and contamination setting '
                '(HQ = >=90 and <5, MQ = >=50 and <10), so use one or the '
                'other, not both.' % (quality, ' and '.join(clashing)))
        bands = [b.strip().upper() for b in str(quality).split(',') if b.strip()]
        bad = [b for b in bands if b not in MIMAG_BANDS]
        if bad:
            raise StrainTableError(
                'mag_filters mimag_quality has %s; allowed values are %s. LQ '
                'is not allowed: it is the leftover region (completeness < 50 '
                'OR contamination >= 10), which is not a single pair of '
                'bounds.' % (', '.join(bad), ', '.join(sorted(MIMAG_BANDS))))
        # The union of nested bands is the loosest bound on each axis.
        filters['min_completeness'] = min(MIMAG_BANDS[b][0] for b in bands)
        filters['max_contamination'] = max(MIMAG_BANDS[b][1] for b in bands)
        filters['_mimag_quality'] = ','.join(bands)

    taxonomy = filters.get('taxonomy') or {}
    if taxonomy:
        if not isinstance(taxonomy, dict):
            raise StrainTableError(
                'mag_filters taxonomy must map a rank to a list of names, '
                'e.g. {Genus: [<GenusA>]}; got %r' % (taxonomy,))
        bad = [r for r in taxonomy if r not in TAXONOMY_RANKS]
        if bad:
            raise StrainTableError(
                'mag_filters taxonomy has rank(s) %s; allowed ranks are %s'
                % (', '.join(sorted(bad)), ', '.join(TAXONOMY_RANKS)))
        for rank, names in taxonomy.items():
            if isinstance(names, str):
                names = [names]
            if not names:
                raise StrainTableError(
                    'mag_filters taxonomy rank %s has no names' % rank)
            taxonomy[rank] = [_strip_rank_prefix(n).lower() for n in names]
        filters['taxonomy'] = taxonomy
    return filters


def _passes(mag, filters):
    """in : a mag_summary row and a RESOLVED filter dict (resolve_filters)
       out: True if the MAG is kept

    Unset filters do not filter. A MAG whose value cannot be read as a number
    is NOT silently kept: it fails the filter, and the caller counts it.

    Within a taxonomic rank the names are an OR; across ranks they are an AND,
    and a MAG with no classification at a filtered rank fails rather than
    passing by default."""
    for col, bound, op in (('Completeness', 'min_completeness', 'ge'),
                           ('Contamination', 'max_contamination', 'le')):
        want = filters.get(bound)
        if want is None:
            continue
        try:
            value = float(mag.get(col, ''))
        except ValueError:
            return False
        if op == 'ge' and value < float(want):
            return False
        # MIMAG's contamination bounds are strict (< 5, < 10), so an explicit
        # max_contamination is inclusive but a band's is not.
        if op == 'le':
            if filters.get('_mimag_quality'):
                if value >= float(want):
                    return False
            elif value > float(want):
                return False
    if filters.get('gunc_pass'):
        if mag.get('GUNC_Pass', '').strip().lower() != 'true':
            return False
    for rank, names in (filters.get('taxonomy') or {}).items():
        value = _strip_rank_prefix(mag.get(rank, '')).lower()
        if not value or value in ('na', 'none', 'unclassified'):
            return False
        if value not in names:
            return False
    return True


def select_mag_records(rows, filters):
    """in : strain table rows for ONE set, and the config filter dict
       out: (records, stats) where records is a list of
            (staged_name, absolute source path, mag_summary row dict)

    MAGs come from each run's mag_summary.tsv, matched on Sample_ID and
    Assembler, and located by its Original_Path column. Reading the summary
    rather than listing a bin directory means the quality columns used to
    filter, the quality handed to dRep, and the files staged all come from the
    same record.

    Rows with an empty MAG_Assembler contribute reads only."""
    filters = resolve_filters(filters)
    records = []
    staged = {}
    stats = {'rows_with_mags': 0, 'mags_considered': 0, 'mags_kept': 0,
             'mags_filtered_out': 0, 'missing_files': []}
    summaries = {}
    for row in rows:
        if not row['MAG_Assembler']:
            continue
        stats['rows_with_mags'] += 1
        run_dir = row['Run_Dir']
        if run_dir not in summaries:
            summaries[run_dir] = read_mag_summary(run_dir)
        wanted = [a.strip() for a in row['MAG_Assembler'].split(',')
                  if a.strip()]
        for_sample = [m for m in summaries[run_dir]
                      if m.get('Sample_ID') == row['Run_Sample']]
        if wanted == [ALL_ASSEMBLERS]:
            matched = for_sample
        else:
            matched = [m for m in for_sample
                       if m.get('Assembler') in wanted]
            missing = sorted(set(wanted)
                             - set(m.get('Assembler') for m in for_sample))
            if missing:
                raise StrainTableError(
                    'line %d: Sample_ID %s in %s has no mag_summary rows for '
                    'assembler(s) %s. It has: %s'
                    % (row['_line'], row['Run_Sample'], run_dir,
                       ', '.join(missing),
                       ', '.join(sorted(set(m.get('Assembler', '')
                                            for m in for_sample)) or ['none'])))
        if not matched:
            raise StrainTableError(
                'line %d: no mag_summary rows for Sample_ID %s with Assembler '
                '%s in %s' % (row['_line'], row['Run_Sample'],
                              row['MAG_Assembler'], run_dir))
        stats['mags_considered'] += len(matched)
        for mag in matched:
            # mag_summary carries a row for a sample that produced no MAGs,
            # with an empty MAG_ID and no Original_Path. It is not a genome.
            if not mag.get('MAG_ID', '').strip():
                continue
            if not _passes(mag, filters):
                stats['mags_filtered_out'] += 1
                continue
            name = '%s__%s' % (row['Run'], mag.get('MAG_ID', ''))
            source = os.path.join(run_dir, mag.get('Original_Path', ''))
            if name in staged:
                if staged[name] != source:
                    raise StrainTableError(
                        'line %d: two different MAGs would both be staged as '
                        '%s (%s and %s). Give the runs different Run labels.'
                        % (row['_line'], name, staged[name], source))
                continue
            staged[name] = source
            if not os.path.exists(source):
                stats['missing_files'].append(source)
            records.append((name + '.fa', source, mag))
            stats['mags_kept'] += 1
    return records, stats


def select_mags(rows, filters):
    """in : strain table rows for ONE set, and the config filter dict
       out: (links, stats); links is a list of (staged name, source path)"""
    records, stats = select_mag_records(rows, filters)
    return [(name, source) for name, source, _ in records], stats


GENOME_INFO_COLUMNS = ('genome', 'completeness', 'contamination')


def write_genome_info(path, records):
    """in : output path and select_mag_records() records
       out: the number of genomes written

    dRep's --genomeInfo CSV. Its documented columns are genome, completeness
    and contamination, and `genome` is the FILE NAME of the genome, not a path,
    which is why the staged basename is written rather than the source path.

    Supplying this is what keeps dRep from assessing quality itself: these
    numbers are CheckM2's, from the run that produced each MAG, so one record
    decides which MAGs are staged and what dRep scores them by.

    A MAG whose completeness or contamination cannot be read as a number is an
    error, not a default: dRep scores genomes by these values and picks a
    cluster representative with them, so a silent 0 or 100 would quietly
    change which genome represents a species."""
    rows = []
    for name, _, mag in records:
        values = []
        for column, source in (('completeness', 'Completeness'),
                               ('contamination', 'Contamination')):
            raw = mag.get(source, '')
            try:
                values.append(float(raw))
            except ValueError:
                raise StrainTableError(
                    'MAG %s has %s %r in mag_summary.tsv, which is not a '
                    'number. dRep scores genomes by it, so this cannot be '
                    'defaulted.' % (name, source, raw))
        rows.append((name, values[0], values[1]))
    with open(path, 'w') as fh:
        fh.write(','.join(GENOME_INFO_COLUMNS) + '\n')
        for name, completeness, contamination in rows:
            fh.write('%s,%s,%s\n' % (name, completeness, contamination))
    return len(rows)


def plan_links(rows, outdir, filters):
    """in : strain table rows for ONE set, the set's staging directory, filters
       out: (actions, stats); actions is a list of (dest, source, how) with
            how either 'link' or 'copy'

    Reads are SYMLINKED and MAG FASTAs are COPIED, because of how each is read.
    A read file is streamed once, sequentially, so a symlink to it costs
    nothing and the reads are the hundreds of gigabytes not worth duplicating.
    MAG FASTAs are read repeatedly and concurrently by dRep's all-pairs
    comparisons, and doing that through symlinks that resolve onto network
    storage has silently stalled dRep in practice: CPU time flat while the
    wall clock climbs, so it looks like a running job doing almost no work.
    Materializing the genomes locally removes it. MAG FASTAs are a few GB.

    Missing sources are collected in stats rather than raised, so one report
    can name all of them instead of stopping at the first."""
    actions = []
    stats = {'samples': len(rows), 'read_files': 0, 'missing_files': []}
    for row in rows:
        for label, path in read_paths(row):
            suffix = 'ont.fastq.gz' if label == 'ont' else '%s.fastq.gz' % label
            dest = os.path.join(outdir, 'reads',
                                '%s.%s' % (row['Sample'], suffix))
            actions.append((dest, path, 'link'))
            stats['read_files'] += 1
            if not os.path.exists(path):
                stats['missing_files'].append(path)
    mag_links, mag_stats = select_mags(rows, filters)
    for name, source in mag_links:
        actions.append((os.path.join(outdir, 'mags', name), source, 'copy'))
    stats['missing_files'].extend(mag_stats.pop('missing_files'))
    stats.update(mag_stats)
    return actions, stats


def write_manifest(path, rows, links, stats, table_path, filters):
    """in : output path, the set's rows, planned actions, stats, provenance
       out: None; writes the manifest and a params block beside it

    The manifest lists every staged file and the absolute path it points at,
    so an analysis can be audited without the source runs being reachable."""
    with open(path, 'w') as fh:
        fh.write('# strain table: %s\n' % os.path.abspath(table_path))
        fh.write('# mag_filters: %s\n'
                 % (', '.join('%s=%s' % (k, v) for k, v in sorted(filters.items()))
                    or 'none'))
        fh.write('# samples: %d, read files: %d\n'
                 % (stats['samples'], stats['read_files']))
        fh.write('# MAGs: %d considered, %d staged, %d filtered out\n'
                 % (stats.get('mags_considered', 0), stats.get('mags_kept', 0),
                    stats.get('mags_filtered_out', 0)))
        fh.write('# rows contributing MAGs: %d of %d\n'
                 % (stats.get('rows_with_mags', 0), stats['samples']))
        fh.write('Staged_Path\tSource_Path\tHow\n')
        for dest, source, how in links:
            fh.write('%s\t%s\t%s\n' % (dest, source, how))
