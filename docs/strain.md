# Strain track

An opt-in stage for cross-run strain analysis.
It gathers the reads and MAGs of one or more finished MAGmaker runs into a single directory per analysis set, ready for dereplication, mapping and per-position profiling.

## Why it is a separate entry point

Dereplicating MAGs and mapping every sample to the result is a cross-sample analysis choice, not part of per-sample genome recovery.
MAGmaker already keeps such choices out of the per-sample pipeline; the scope note in `resources/snakefiles/virus.smk` makes the same point about vOTU dereplication and dRep.

It is also not something to run on every arm.
A strain analysis may draw on several runs at once, and which runs belong together is a decision per analysis.
So the track lives in its own entry point, `Snakefile-strain`, with no default target.
Nothing in `Snakefile`, `Snakefile-bin` or `run_magmaker.sh` can reach it, which `resources/test/test_strain_stage.py` checks.

## Why staging by symlink

Every path inside a MAGmaker run is relative to that run's directory, and a set may span runs on different filesystems.
Linking the chosen inputs into one directory lets downstream rules use relative paths again, and costs no disk.
The manifest records the absolute source of every link, so a set can be audited later even if a source run has moved.

## The strain table

Tab-separated, with a header.
One row per sample.

| Column | Meaning |
|---|---|
| `Set` | analysis set name. Rows sharing a `Set` are staged, and later dereplicated and mapped, together. One table can hold several sets |
| `Sample` | unique label for this sample within the set. Becomes the staged read name, the BAM name, and AlleleFlux's `sample_id` |
| `Run` | short label for the source run. Keeps MAG names unique when a set draws on more than one run: a staged MAG is named `<Run>__<MAG_ID>.fa` |
| `Run_Dir` | absolute path to the MAGmaker run directory |
| `Run_Sample` | the sample's name inside `Run_Dir` |
| `Platform` | `illumina` (paired), `illumina_se` (single-end) or `ont`. Selects the host-filtered read location and which files are required |
| `MAG_Assembler` | the assembler whose MAGs this sample contributes, matched against that run's `mag_summary.tsv`. Empty means the sample contributes reads only |
| `Subject` | subject (animal) identifier. AlleleFlux `subjectID` |
| `Group` | group label. AlleleFlux `group` |
| `Time` | timepoint. AlleleFlux `time`. Leave empty for a single-timepoint set |
| `Replicate` | AlleleFlux `replicate` |

`Sample` is deliberately separate from `Run_Sample`.
The same animal and timepoint can appear in two runs under different names, and a set needs one label per sample that does not change when the source run does.

`Platform` says which read files are expected rather than letting the stage infer it from what is on disk.
Inferring single-end from a missing R2 would stage a paired sample as single-end whenever its R2 was lost or had not finished copying, and the analysis would then run on half the reads with nothing to show it.

Example:

```
Set	Sample	Run	Run_Dir	Run_Sample	Platform	MAG_Assembler	Subject	Group	Time	Replicate
vervet_bfrag	infant_d7	sprockett_mh	/scratch/.../MAGmaker_runs/WF18_Sprockett_2026	v2980_Infant_Day7	illumina	megahit	v2980	infant	Day7	1
vervet_bfrag	infant_d90	sprockett_mh	/scratch/.../MAGmaker_runs/WF18_Sprockett_2026	v2980_Infant_Day90	illumina	megahit	v2980	infant	Day90	1
vervet_bfrag	infant_lr	sprockett_mh	/scratch/.../MAGmaker_runs/WF18_Sprockett_2026	v2980	ont	flye	v2980	infant	Day7	1
```

## Which MAGs a row contributes

MAGs come from each run's `output/mag_qc/mag_summary.tsv`, matched on its `Sample_ID` and `Assembler` columns, and located by its `Original_Path`.
Reading the summary rather than listing a bin directory means the quality columns used to filter and the files staged come from the same record.

Quality filters are config settings, not table columns, so one set cannot end up with different thresholds on different rows:

```yaml
strain:
  table: /abs/path/strain.tsv
  outdir: output/strain
  mag_filters:
    min_completeness: 50
    max_contamination: 10
    mimag_quality: 'HQ,MQ'
    gunc_pass: true
```

An empty `mag_filters` takes every MAG of the matched sample and assembler.
A MAG whose `Completeness` or `Contamination` cannot be read as a number fails the filter rather than being kept, and is counted as filtered out.

## Running it

```bash
snakemake --snakefile Snakefile-strain stage_strain_all \
    --configfile resources/config/config.yaml \
    --config strain='{"table": "/abs/path/strain.tsv"}' \
    --cores 4
```

Targets go before `--configfile` and `--config`: both take any number of values and will otherwise swallow the target name.

To stage one set, name its manifest:

```bash
snakemake --snakefile Snakefile-strain output/strain/<Set>/manifest.tsv ...
```

## What it writes

```
output/strain/<Set>/
  reads/<Sample>.R1.fastq.gz     symlink
  reads/<Sample>.R2.fastq.gz     symlink, paired rows only
  reads/<Sample>.ont.fastq.gz    symlink, ont rows
  mags/<Run>__<MAG_ID>.fa        symlink, one per selected MAG
  manifest.tsv                   every staged path and its absolute source
  .staged
output/logs/strain/stage_strain_set/<Set>.log
```

The manifest header records the table used, the filters applied, the sample and read-file counts, and how many MAGs were considered, staged and filtered out.

## Validation

The stage refuses to finish if any source file is missing, and names every one in its log rather than stopping at the first.
A set staged from a half-finished run is the failure this prevents: a missing read file would otherwise surface much later as a sample with no coverage.

The table itself is rejected, naming the line, for a missing column, a blank required value, an unknown `Platform`, a relative `Run_Dir`, a repeated `Set`/`Sample` pair, a sample and assembler absent from the run's `mag_summary.tsv`, a run with no `mag_summary.tsv`, or two runs sharing a `Run` label that would stage two different MAGs under one name.

## Dereplication

```bash
snakemake --snakefile Snakefile-strain dereplicate_strain_all \
    --configfile resources/config/config.yaml \
    --config strain='{"table": "/abs/path/strain.tsv"}' \
    --cores 16
```

A mapping reference holding several near-identical genomes splits a sample's reads between them, so every copy looks thinly covered and none is callable.
Note that this is the opposite of the rule for a co-diversification scan, where collapsing genomes destroys the signal being measured.
A mapping reference is a different object from a set of observations, so dereplicating one is a deliberate choice rather than an oversight.

`strain_genome_info` writes dRep's `--genomeInfo` CSV (`genome`, `completeness`, `contamination`, with `genome` as the staged file name) from the same `mag_summary.tsv` records that chose which MAGs to stage.
Supplying it is what keeps dRep from running CheckM: those numbers are CheckM2's, measured in the run that produced each MAG.
One record therefore decides both which MAGs are staged and which genome wins its cluster, since dRep scores genomes by completeness and contamination.
A MAG whose completeness or contamination is not a number is an error, not a default, because a silent 0 or 100 would quietly change which genome represents a species.

`dereplicate_strain_set` then runs `dRep dereplicate`:

| Setting | Flag | Default here | Note |
|---|---|---|---|
| `primary_ani` | `-pa` | 0.9 | dRep's default; mash prefilter |
| `secondary_ani` | `-sa` | 0.95 | species-level representatives, as in dRep's own documented pre-inStrain workflow. Raise toward 0.98–0.99 to keep strains apart, which makes read stealing between them the problem instead |
| `s_algorithm` | `--S_algorithm` | `fastANI` | dRep's default is `ANImf` (nucmer); fastANI is chosen because a set can hold thousands of MAGs. Use `ANImf` for a small set |
| `cov_thresh` | `-nc` | 0.1 | dRep's default |
| `min_length` | `-l` | 50000 | dRep's default; drops shorter genomes |
| `completeness` | `-comp` | **0** | dRep's own filter, off |
| `contamination` | `-con` | **100** | dRep's own filter, off |
| `extra` | | empty | passed through verbatim |

**dRep's own quality filters are off on purpose.** Its defaults (`-comp 75`, `-con 25`) would apply a second, different threshold in a second place, after `mag_filters` already chose what to stage, and a MAG could disappear between staging and the reference with nothing saying which filter dropped it.
Quality is decided once, by `mag_filters`.

Outputs, per set:

```
output/strain/<Set>/genomeInfo.csv
output/strain/<Set>/derep_params.txt          parameters, both counts, dRep version
output/strain/<Set>/derep/dereplicated_genomes/
output/strain/<Set>/derep/data_tables/Cdb.csv  cluster membership
output/strain/<Set>/derep/data_tables/Wdb.csv  cluster representatives
```

The work directory is removed before each attempt: dRep will not reuse one from a failed run, so a retry would otherwise fail on the leftover state.

A set where `mag_filters` leave no MAGs fails rather than dereplicating nothing.

## Staleness

The strain table path and `mag_filters` are declared as rule `params`, so changing either re-stages the set and rebuilds the reference.
Read from a global instead, they would be invisible to Snakemake and a set staged under one set of filters would silently be reused under another.

`reads/` and `mags/` are emptied before linking, so what is staged is exactly what the current table and filters select.
Only symlinks are ever removed; anything else found there stops the stage and is named, so a mistaken `outdir` cannot delete real data.

## Not here yet

Mapping and the per-position profiles build on the dereplicated reference and are not implemented.
The intended shape, for reference:

- build one combined FASTA from `derep/dereplicated_genomes/` with headers `<MAG_ID>.fa_<contig_ID>`, a Prodigal nucleotide file and a contig-to-MAG TSV, which is AlleleFlux's input format, and derive inStrain's scaffold-to-bin file from the same mapping
- map each sample in `reads/` to the reference, keeping sorted, indexed BAMs; the per-sample pipeline's own BAMs are `temp()` and do not survive
- run `inStrain profile` and AlleleFlux's profile step

Only AlleleFlux's profile step is wanted, not its full workflow: its per-position A/C/G/T counts distinguish a position identical to the reference from one with no coverage, which an inStrain SNV table does not.

Only AlleleFlux's profile step is wanted, not its full workflow: its per-position A/C/G/T counts distinguish a position identical to the reference from one with no coverage, which an inStrain SNV table does not.
