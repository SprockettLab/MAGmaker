# Output

---

## Directory layout

```
output/
├── qc/
│   ├── fastqc_pre_trim/ fastqc_post_trim/ fastqc_post_host/   per-(sample,run,read) FastQC reports
│   ├── fastp/                            fastp JSON + HTML reports (single-end reports under fastp/se/)
│   ├── host_filter/nonhost/              host-filtered FASTQ files (input to everything downstream)
│   ├── host_filter/host_genome_counts.tsv   host reads per member genome (see below), with _params.txt
│   ├── host_filter_ont/                  long reads: nonhost/{sample}.ont.fastq.gz, host/ (BAM, IDs), {sample}.counts.tsv
│   └── multiqc/multiqc.html             combined QC report
│
├── assemble/
│   ├── megahit/{sample}.contigs.fasta      MEGAHIT assemblies
│   ├── metaspades/{sample}.contigs.fasta   metaSPAdes assemblies
│   ├── flye/, myloasm/                     long-read assemblies (Platform ont samples): {sample}.draft.fasta,
│   │                                       .polished.fasta, .contigs.fasta (lambda removed), .contig_info.tsv,
│   │                                       .polish_changes.tsv, .control_strand.tsv
│   ├── metaspades_hybrid/                  hybrid assemblies (metaSPAdes --nanopore): {sample}.draft.fasta,
│   │                                       .polished.fasta, .contigs.fasta (lambda removed),
│   │                                       .polish_changes.tsv, .control_strand.tsv
│   ├── {assembler}/quast/{sample}/         QUAST report, for every assembly (short-read, long-read, hybrid)
│   ├── assembly_stats.tsv                  one row per assembly: sample, assembler, quast_status
│   │                                       ("ok", or why QUAST has no report), then QUAST's statistics
│   └── multiqc_assemble/multiqc.html       assembly QC report (QUAST stats)
│
├── prototype_selection/
│   ├── sourmash_plot/                   pairwise MinHash similarity heatmap
│   └── prototype_selection/
│       └── selected_prototypes.yaml    representative sample IDs (input to binning config)
│
├── config/
│   └── auto_binning.txt               auto-generated binning config (from generate_binning_config)
│
├── profile/                            (read-level profiling, optional)
│   ├── metaphlan/
│   │   ├── profiles/{sample}.txt        per-sample MetaPhlAn 4 profiles
│   │   └── merged_abundance_table.txt   merged taxonomy table (all samples)
│   ├── kraken2/{sample}.report.txt      Kraken2 reports (+ Bracken redistributions)
│   └── krona/{sample}.report.html       Krona interactive plots
│
├── mapping/{mapper}/sorted_bams/        (binning pipeline) sorted, indexed BAMs — differential coverage
│
├── binning/{binner}/{mapper}/{sample}/  (binning pipeline) per-binner draft bins
│
├── selected_bins/{mapper}/             (binning pipeline)
│   ├── DAS_Tool_Fastas/{sample}/   or   Binette_Fastas/{sample}/   consolidated MAGs per sample
│   └── {binner}/scaffolds2bin/{sample}_scaffolds2bin.tsv           per-binner contig→bin tables
│
├── virus/                              (binning pipeline, virus_all target; default)
│   ├── genomad/{assembler}/{sample}/   viral + plasmid contig classification
│   ├── {predictor}/{assembler}/{sample}/   VIBRANT, Cenote-Taker3, VirSorter2 (switched on)
│   ├── checkv/{assembler}/{sample}/    CheckV quality for geNomad's viral contigs
│   ├── checkv_{predictor}/.../          CheckV for each other predictor's calls
│   ├── vrhyme/{assembler}/{sample}/    vRhyme inputs, prep_params.txt and results
│   ├── virus_name_mapping.tsv          per predictor: how names mapped to source contigs
│   ├── vrhyme_summary.tsv              one row per vMAG
│   ├── vrhyme_membership.tsv           one row per contig, naming its vMAG
│   └── virus_summary.tsv               merged per-sample viral + plasmid table
│
├── isescan/                            (binning pipeline, isescan_all; off by default)
│   ├── {assembler}/{sample}/is.tsv     ISEScan's table per assembly (+ run/, params.txt)
│   └── isescan_summary.tsv             every IS copy, labelled with sample and MAG
│
└── mag_qc/                             (binning pipeline)
    ├── checkm2/{mapper}/{sample}/      CheckM2 quality reports
    ├── gunc/{mapper}/{sample}/         GUNC chimera detection results
    ├── gtdbtk/{mapper}/{sample}/       GTDB-Tk output (.identify.done / .align.done / .done sentinels)
    ├── cmseq/{mapper}/{sample}/        CMSeq strain-heterogeneity per MAG
    ├── mag_summary.tsv                 combined MAG table — editable
    └── renamed_mags/                   final MAG FASTAs with user-defined names; contigs renamed
                                        <MAG_ID>__<original name>, listed in contig_map.tsv
```

Only one of `DAS_Tool_Fastas/` and `Binette_Fastas/` is produced per run,
chosen by `params.consolidation.tool` or by `--binette` / `--das-tool`.
Everything under `mag_qc/` reads whichever one the run selected, so
`mag_summary.tsv` describes that tool's MAGs. Running an arm both ways
leaves both directories in place, which is how the two are compared.

For Binette, `Winning_Binner` in `mag_summary.tsv` can name more than one
binner (`metabat2+concoct`). Binette builds candidate bins from the
intersection, difference and union of overlapping input bins, so a selected
bin is not always one that a single binner produced.

---

## MAG summary table

After `make_mag_summary` completes, `output/mag_qc/mag_summary.tsv` contains one row per MAG. MAGs are sorted by GTDB-tk taxonomy (domain → species) before numbering, so sequential IDs (`MAG_0001`, `MAG_0002`, …) group related organisms together regardless of which sample they came from. Empty taxonomy fields are written as `NA`.

| Column | Description |
|---|---|
| `MAG_ID` | Global sequential ID (`MAG_0001` … `MAG_N`), sorted by taxonomy |
| `New_Name` | Proposed FASTA filename — **edit this column to rename MAGs** |
| `Original_Name` | Bin name from the consolidation tool |
| `Original_Path` | Path to source FASTA |
| `Sample_ID` | Sample the MAG was assembled from |
| `Assembler` | Assembler that produced the contigs (megahit / metaspades) |
| `Winning_Binner` | Which binner produced the selected bin (metabat2 / maxbin2 / concoct / semibin2); for Binette this can be a combination like `metabat2+concoct`, or `binette` for a bin it constructed |
| `Domain` … `Species` | GTDB-tk taxonomy in separate columns; `NA` if unclassified |
| `GTDB_Classification` | Full GTDB-tk classification string |
| `MSA_Percent` | Share of the concatenated marker alignment this genome fills with residues rather than gaps, from GTDB-tk. What determines how well a genome can be placed in a phylogeny, and not the same as completeness: a genome can recover most markers as fragments and still fill little of the alignment. `NA` if GTDB-tk did not place it |
| `GTDBTk_Warnings` | GTDB-tk's own caveats about the placement, `NA` if none |
| `Strain_Heterogeneity` | Percentage of evaluated positions carrying more than one allele, from CMSeq, when the sample's own reads are mapped back to its own MAGs. Detects a MAG that is a clean consensus of several co-resident strains of one species, which CheckM2 and GUNC cannot see. `NA` when CMSeq did not run or the MAG had too few covered positions |
| `SH_Positions_Evaluated` | Positions covered at least 10x with base quality above 30. Fewer than 100 reports `NA` for the rate, following Pasolli 2019 and Sanders 2023 |
| `Completeness` | CheckM2 completeness (%) |
| `Contamination` | CheckM2 contamination (%) |
| `Quality_Score` | Completeness − 5 × Contamination |
| `MIMAG_Quality` | MIMAG quality tier: `HQ` (≥90% complete, <5% contamination), `MQ` (≥50%, <10%), `LQ` (all else) |
| `rRNA_5S`, `rRNA_16S`, `rRNA_23S` | rRNA genes found by barrnap with at least `params.rrna_trna.min_fraction` (default 0.5) of the gene's expected length aligned, the same rule for all three genes (larger count of its bacterial and archaeal models) |
| `tRNA_Amino_Acids` | Standard amino acids (of 20) with at least one tRNA, from tRNAscan-SE |
| `MIMAG_Quality_Full` | MIMAG tier with every criterion: `HQ` also needs 5S, 16S and 23S rRNA and tRNAs for at least 18 amino acids; otherwise as `MIMAG_Quality` |
| `GUNC_Clade_Separation_Score` | GUNC chimera score |
| `GUNC_Pass` | Whether the bin passes GUNC QC |
| `Total_Length_BP` | Total genome size (bp) |
| `Num_Contigs` | Number of contigs in the bin |
| `Largest_Contig` | Length of the longest contig (bp) |
| `GC_Percent` | GC content (%) |
| `N50` | Assembly N50 (bp) |
| `Circular_Contigs` | Contigs in the MAG its long-read assembler called circular; `NA` for short-read assemblies, whose assemblers do not report circularity |
| `Closed` | `TRUE` when the MAG is one contig called circular (a closed genome); `FALSE` otherwise; `NA` for short-read assemblies |
| `Coding_Density` | Fraction of genome that is coding sequence (from CheckM2) |
| `Total_Coding_Sequences` | Number of predicted coding sequences (from CheckM2) |
| `Notes` | `NA` for a MAG; on a `NONE` row, why that sample produced none |

### Samples that produced no MAGs

A sample can finish the pipeline without yielding a MAG, either because
every binner declined it or because nothing survived consolidation. These
appear after the numbered MAGs as rows with `MAG_ID` = `NONE`, carrying the
sample in `Sample_ID` and the reason in `Notes`:

```
NONE  NONE  ...  C59_R_TP4  ...  no binner produced bins; declined by: concoct, maxbin2, metabat2, semibin2
```

Without these rows such a sample is simply absent from the table, which is
indistinguishable from one that was never run. `rename_mags` skips them, so
they do not affect `renamed_mags/`. Filter them out with
`MAG_ID != "NONE"` before any per-MAG analysis.

The most common cause is an assembly too fragmented to bin. SemiBin2 needs a
contig of at least 4000 bp to form must-link pairs, and MetaBAT2, MaxBin2
and CONCOCT have their own minimum-length and marker-gene requirements.

---

## Host genome counts

`output/qc/host_filter/host_genome_counts.tsv`: one row per sample per member genome of the host reference.
A BoarderCollie host can join several genomes, for example a macaque and the *Plasmodium* it was infected with.
`host_filter` removes reads that hit any of them; this table says how many came from each.
It is made from the host BAM `host_filter` keeps, so nothing is mapped again, and every record is read.
`host_genome_counts_params.txt` beside it records the host, reference, `members.tsv` and its md5, and `min_mapq`.

| Column | Meaning |
|---|---|
| `Sample`, `Layout` | sample, and `PE` or `SE` |
| `Unit` | `pairs` (PE) or `reads` (SE): the unit of every count in the row |
| `Member` | a member of the host reference (a genome accession, or a mitochondrion added to one) |
| `Genome` | the genome the member belongs to: itself, or for an added mitochondrion its genome |
| `Input` | pairs or reads given to bowtie2, from its summary in the host_filter log |
| `Removed` | pairs bowtie2 aligned concordantly (PE), or reads it aligned (SE), credited to the member holding mate 1: exactly what host_filter removed |
| `Removed_Fraction` | `Removed / Input` |
| `Min_MAPQ` | the MAPQ cutoff used for `Removed_Confident` (`params.host_genome_counts.min_mapq`, default 10) |
| `Removed_Confident` | removed units whose MAPQ (the lower mate's, for pairs) is at least `Min_MAPQ`. bowtie2 gives MAPQ 0 or 1 to a read that fits two places equally well, including one in each genome |
| `Mates_Aligned_Not_Removed` | PE only: aligned mates whose pair did not align concordantly. These stayed in the nonhost reads, so they reached assembly |

A member with no reads still has a row, with zeros.
Per sample, the `Removed` total must equal bowtie2's own summary, and the BAM's sequence names must equal the reference's; either mismatch fails the job.
With a host FASTA not made by BoarderCollie (`host_filter.boardercollie: false`) there is one member, named after the FASTA.
Long reads (`Platform ont`) are not in this table; their counts are in `host_filter_ont/{sample}.counts.tsv`.

---

## Viral summary table

`output/virus/virus_summary.tsv` (from the `virus_all` target) has one row per
call per predictor, with that predictor's own CheckV quality joined on for the
viral rows. `Predictor` names the tool and `Source_Contig` the contig in the
assembly it came from, so nothing downstream parses a tool-specific name.
Five provirus columns carry the provenance rather than one boolean. See
[Viral / plasmid track](viral.md) for the per-tool name-mapping rules, the
provirus columns and the vRhyme tables.

| Column | Description |
|---|---|
| `Sample_ID`, `Assembler` | which assembly the contig came from |
| `Element_Type` | `virus` or `plasmid` |
| `Seq_Name` | contig id |
| `Length_BP`, `Topology`, `N_Genes`, `N_Hallmarks` | geNomad contig stats |
| `Assembler_Circular` | the long-read assembler's own circular call for `Source_Contig` (`yes`, `no`, or myloasm's `possibly`), from `<sample>.contig_info.tsv`; blank for MEGAHIT and metaSPAdes. Flye and myloasm trim the overlap of a closed contig, so `Topology` (DTR/ITR) and CheckV `Complete` miss most of their circles; this column does not |
| `Score`, `FDR` | geNomad virus/plasmid score and false-discovery rate |
| `Taxonomy` | geNomad viral taxonomy (virus rows) |
| `Conjugation_Genes`, `AMR_Genes` | geNomad plasmid annotations (plasmid rows) |
| `checkv_quality`, `miuvig_quality` | CheckV quality tier / MIUViG tier (virus rows) |
| `checkv_completeness`, `checkv_contamination` | CheckV estimates (virus rows) |
| `provirus`, `warnings` | CheckV flags (virus rows) |

CheckV does not score plasmids, so those columns are blank on plasmid rows.
See [Viral / plasmid track](viral.md).

---

## MAG renaming workflow

The default `New_Name` values follow the pattern `MAG_0001__Genus_species` using the most resolved available GTDB-tk taxonomy rank. To use custom names:

1. Open `output/mag_qc/mag_summary.tsv` in a spreadsheet editor or text editor
2. Edit the `New_Name` column as desired
3. Save the file
4. Re-run the rename step — Snakemake detects the table is newer than the output and re-runs automatically:

```bash
# Local
snakemake --snakefile Snakefile-bin --cores 4 --use-conda rename_mags \
  --config binning=output/config/auto_binning.txt

# demon
snakemake --snakefile Snakefile-bin --profile resources/profiles/demon rename_mags \
  --config binning=output/config/auto_binning.txt
```

The `rename_mags` rule clears `renamed_mags/` before copying so stale files from previous runs don't accumulate.

In the copies, every contig is renamed `<MAG_ID>__<original name>` (e.g. `MAG_0001__k141_123`). Assemblers reuse contig names in every sample, so without this two MAGs could share contig names, which breaks pooling MAGs into one reference (a dRep catalog, or read mapping against it). `MAG_ID` is used rather than `New_Name` because it is unique and does not change when `New_Name` is edited. `renamed_mags/contig_map.tsv` lists each new name with its original name and source FASTA; the MAG FASTAs under `selected_bins/` are not changed.

---

## Logs

- **Rule-level logs** (tool stdout/stderr): `output/logs/{rule}/{sample}.log`
- **SLURM job logs** (cluster submission details): `.snakemake/slurm_logs/{rule}/`

---

← [Documentation home](index.md)

## GTDB-Tk stages

`run_gtdbtk` runs `classify_wf` by default. Two flags shorten it:

| flag | stages run | taxonomy columns | `MSA_Percent` | memory reserved |
|---|---|---|---|---|
| *(none)* | identify, align, classify | populated | populated | 128-320 GB |
| `--skip-gtdbtk-classify` | identify, align | NA | populated | 32-64 GB |
| `--skip-gtdbtk` | none | NA | NA | rule does not run |

Nearly all of GTDB-Tk's cost is `classify`, which runs pplacer. GTDB-Tk's
documentation puts the bacterial requirement at about 140 GB and attributes
it there. `identify` and `align` do not run pplacer, so skipping classify
changes which nodes the rule can be scheduled on rather than merely
trimming its runtime.

`MSA_Percent` survives that, which is the point of the flag. GTDB-Tk defines
it as "the percentage of the MSA spanned by the genome (i.e. percentage of
columns with an amino acid)", and `align` writes that alignment as
`gtdbtk.<domain>.user_msa.fasta.gz`. `make_mag_summary` counts non-gap
columns there, so the value is GTDB-Tk's own number rather than an
approximation of it. An analysis that filters genomes on how much of the
marker alignment they fill, but takes taxonomy from elsewhere, never needs
`classify` at all.

The align-only path passes `--min_perc_aa 0`. GTDB-Tk's default of 10 drops
genomes below that threshold into `filtered.tsv` instead of reporting a low
value for them, and a genome absent from the output is not the same as one
measured at 4%.

### Adding classification later

The three stages are three rules, each with its own sentinel
(`.identify.done`, `.align.done`, `.done`). Re-running without
`--skip-gtdbtk-classify` therefore runs **classify only**: identify and
align are already done and Snakemake sees them as up to date. Nothing is
recomputed and nothing needs deleting.

Runs made before the split have `classify_wf`'s output but none of the
per-stage sentinels. Both upstream rules detect complete output and reuse
it rather than recomputing, and stamp the sentinel with that output's own
mtime, so a finished arm is not re-classified just because the sentinels
are new.

One consequence worth knowing: with `min_perc_aa_no_classify: 0`, an
align-only run followed later by classify will place genomes that a plain
`classify_wf` run would have filtered at the default floor of 10. GTDB-Tk
flags those in its warnings, which `mag_summary.tsv` carries as
`GTDBTk_Warnings`.
