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

## Why staging, and why reads are linked but MAGs are copied

Every path inside a MAGmaker run is relative to that run's directory, and a set may span runs on different filesystems.
Gathering the chosen inputs into one directory lets downstream rules use relative paths again.
The manifest records the absolute source of every entry and whether it was linked or copied, so a set can be audited later even if a source run has moved.

**Reads are symlinked.** A read file is streamed once, sequentially, by the aligner, so a symlink costs nothing, and the reads are the hundreds of gigabytes not worth duplicating.

**MAG FASTAs are copied.** dRep reads them repeatedly and concurrently for its all-pairs comparisons, and doing that through symlinks that resolve onto network storage has silently stalled dRep in practice: CPU time stays flat while the wall clock climbs, so it looks like a running job doing almost no work.
Materializing the genomes locally removes it.
MAG FASTAs are a few GB, so the copy is cheap.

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
| `Platform` | `illumina` (paired), `illumina_se` (single-end), `ont`, or `none`. Selects the host-filtered read location and which files are required. `none` contributes MAGs and no reads |
| `MAG_Assembler` | the assembler whose MAGs this sample contributes, matched against that run's `mag_summary.tsv`. A comma-separated list takes several; `*` takes every assembler the run has for that sample. Empty means the sample contributes reads only |
| `Subject` | subject (animal) identifier. AlleleFlux `subjectID` |
| `Group` | group label. AlleleFlux `group` |
| `Time` | timepoint. AlleleFlux `time`. Leave empty for a single-timepoint set |
| `Replicate` | AlleleFlux `replicate` |

`Sample` is deliberately separate from `Run_Sample`.
The same animal and timepoint can appear in two runs under different names, and a set needs one label per sample that does not change when the source run does.

`Platform` says which read files are expected rather than letting the stage infer it from what is on disk.
Inferring single-end from a missing R2 would stage a paired sample as single-end whenever its R2 was lost or had not finished copying, and the analysis would then run on half the reads with nothing to show it.

### A library assembled by several arms

The same sequencing library is usually assembled by more than one arm, and all of those MAGs belong in the reference, because each assembler recovers genomes the others miss.
The reads, though, must be mapped **once**.
A library mapped twice would put pairs in `inStrain compare` that are the same library against itself: every genome at popANI around 100%, sitting in the comparison table looking exactly like perfect transmission.

So each library gets one read-bearing row, and every other run holding it gets a `Platform: none` row that contributes that run's MAGs and no reads.
`MAG_Assembler: *` takes every assembler a run has for that sample, so a long-read sample's megahit, flye, myloasm and hybrid MAGs come from one row rather than four.

```
Set	Sample	Run	Run_Dir	Run_Sample	Platform	MAG_Assembler	Subject	Group	Time	Replicate
all	lib1	arm_a	/abs/path/<runA>	v2980_Infant_Day7	illumina	*	v2980	infant	Day7	1
all	lib1__arm_b	arm_b	/abs/path/<runB>	v2980_Infant_Day7	none	*	v2980	infant	Day7	1
```

A `none` row with no `MAG_Assembler` contributes nothing and is rejected.
A named assembler the run does not have is rejected too, listing what the run does have, rather than silently contributing nothing.

Example:

```
Set	Sample	Run	Run_Dir	Run_Sample	Platform	MAG_Assembler	Subject	Group	Time	Replicate
vervet_bfrag	infant_d7	sprockett_mh	/abs/path/MAGmaker_runs/<run>	v2980_Infant_Day7	illumina	megahit	v2980	infant	Day7	1
vervet_bfrag	infant_d90	sprockett_mh	/abs/path/MAGmaker_runs/<run>	v2980_Infant_Day90	illumina	megahit	v2980	infant	Day90	1
vervet_bfrag	infant_lr	sprockett_mh	/abs/path/MAGmaker_runs/<run>	v2980	ont	flye	v2980	infant	Day7	1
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
    mimag_quality: 'HQ,MQ'
    gunc_pass: true
    taxonomy:
      Genus: ['<GenusA>', '<GenusB>']
```

An empty `mag_filters` takes every MAG of the matched sample and assembler.
A MAG whose `Completeness` or `Contamination` cannot be read as a number fails the filter rather than being kept, and is counted as filtered out.
An unknown key is rejected, so a typo like `min_complete` stops the run instead of quietly filtering nothing.

### `mimag_quality` is shorthand, not a third test

MAGmaker's `MIMAG_Quality` column is derived from completeness and contamination alone (`make_mag_summary.py`): `HQ` is completeness >= 90 with contamination < 5, `MQ` is >= 50 with < 10, everything else `LQ`.
So `mimag_quality` **sets** those two bounds rather than testing a separate column.

Several bands are an OR: `'HQ,MQ'` means HQ or MQ, which resolves to >= 50 and < 10.

| Config | Resolves to |
|---|---|
| `mimag_quality: 'HQ'` | completeness >= 90, contamination < 5 |
| `mimag_quality: 'MQ'` | >= 50, < 10 |
| `mimag_quality: 'HQ,MQ'` | >= 50, < 10 |

**Setting `mimag_quality` together with `min_completeness` or `max_contamination` is an error, not a merge.**
They are the same two numbers, so a config carrying both states them twice and invites the halves to drift apart, and whichever lost would do so silently.

`LQ` is rejected: it is the leftover region (completeness < 50 **or** contamination >= 10), which is not expressible as a single pair of bounds, and a MAG in it is not a usable mapping reference anyway.

### `taxonomy`, off by default

Maps a `mag_summary.tsv` rank to the names to keep.
Ranks: `Domain`, `Phylum`, `Class`, `Order`, `Family`, `Genus`, `Species`.
A GTDB rank prefix (`g__<Name>`) and a bare name both work, and matching ignores case.

- Names within a rank are an **OR**.
- Ranks are an **AND**.
- A MAG with no classification at a filtered rank is **dropped**, not kept by default.

Scoping a set to one clade is what makes a small, fast reference possible instead of mapping every sample against every MAG in a cohort.

### Using an existing conda env

`strain.envs` optionally names conda env **prefixes** to use instead of this repo's own env files.
An empty value means the repo's conda env, as every other rule uses.

```yaml
strain:
  envs:
    drep: /path/to/envs/drep
```

Point a tool here when a known-good install already exists elsewhere.
dRep's dependencies do not all resolve to a working combination, and a multi-hour job is a poor place to find that out.
The prefix is prepended to `PATH` inside the rule, so it wins over the conda env, and `derep_params.txt` records which env and which `dRep` binary ran.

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
  mags/<Run>__<MAG_ID>.fa        copy, one per selected MAG
  manifest.tsv                   every staged path, its source, and link/copy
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

`reads/` and `mags/` are emptied first, so what is staged is exactly what the current table and filters select.
Only what this stage creates is removed: symlinks, and the `.fa` copies it wrote into `mags/`.
Anything else found there stops the stage and is named, so a mistaken `outdir` cannot delete data that is not ours.

## MegaMAG, mapping and inStrain

```bash
snakemake --snakefile Snakefile-strain strain_all \
    --configfile resources/config/config.yaml \
    --config strain='{"table": "/abs/path/strain.tsv"}' \
    --cores 16
```

`strain_all` runs the whole chain for every set: stage, dereplicate, build the MegaMAG, map, profile, compare.

### MegaMAG

`build_megamag` concatenates `derep/dereplicated_genomes/` into one reference and writes the scaffold-to-bin file in the same pass.

**Every contig header is rewritten to `<genome file name>_<contig name>`**, giving the `<MAG_ID>.fa_<contig_ID>` form.
It cannot be kept as it was: assembler contig names such as MEGAHIT's `k141_75164` are unique only within one sample's own assembly, so concatenating genomes from different samples yields duplicate names, which makes a duplicate SAM header and fails every mapping job identically.
That has been a real, hit failure before, so the rule checks for duplicate scaffolds and refuses rather than trusting the rewrite to have worked.

The `<MAG_ID>.fa_<contig_ID>` form is AlleleFlux's required layout and is harmless to inStrain, which takes genome membership from the scaffold-to-bin file rather than from the names, so using it keeps an AlleleFlux profile possible later without remapping.

`megamag_report.txt` records the genome, scaffold and base counts.

### Index and mapping

`bowtie2_index_megamag` tracks a sentinel (`megamag.bowtie2_build.done`) rather than fixed `.bt2` files.
bowtie2-build writes small-index `.bt2` files below about 4 Gbp and large-index `.bt2l` files above it, and a cohort's MegaMAG can land either side; `bowtie2 -x` detects the layout at align time.
Same reasoning as the host index in `host_index_prebuilt.smk`.

`map_strain_sample` maps one sample and keeps a sorted, indexed BAM.
These BAMs are **not** `temp()`, unlike the per-sample pipeline's: inStrain reads them, and a second analysis of the same set should not have to remap.
They are the large output of this track.

It depends on the set's `.staged` sentinel rather than on the staged read files, because those are symlinks created as a side effect and not declared outputs; the staging rule refuses to finish while any source is missing, and the shell re-checks at run time since a set can be staged long before it is mapped.

**The strain track is short-read only.**
bowtie2 cannot align ONT reads, and popANI on reads with ONT's error rate would not mean what the threshold assumes.
An `ont` row is therefore excluded from mapping and named in the set's `compare_inputs.txt`; asking to map one directly fails and says to use that animal's `illumina` row instead.

### inStrain

`instrain_profile` runs one job per mapped sample with `--database_mode --skip_plot_generation`.
`--database_mode` is what makes per-genome information exist in the profile at all, which `compare` then needs.
Its output is a directory tracked by a sentinel: inStrain writes a tree whose file set depends on the data, so declaring the files would make a legitimately sparse profile look like a failed job.

**Compare is batched across genomes.**
popANI is computed per genome independently, so comparing a subset of genomes gives exactly the comparisons that subset would get from a whole-reference run: batching changes the scheduling, not the arithmetic.

One job over a whole MegaMAG does not scale.
On WF18_Vervet_All (2,291 species, 563,264 scaffolds, 191 samples), a single 32-core compare reached 32,626 of 563,264 scaffolds in 26.3 wall hours while averaging 5.5 of its 32 cores: 145.1 CPU hours, 17% CPU efficiency, 157.6 GB peak of 250 GB.
The scaffold phase alone extrapolated to about 14 days, against a 72-hour limit, and compare does not checkpoint.
It is bound on reading the profiles, not on CPU, so raising one process's core count buys almost nothing; separate processes each get their own I/O stream, which is the resource that is saturated.

`strain.instrain.compare_batches` sets how many jobs the genomes are split across, default 48.
`partition_compare_stb` splits the reference's scaffolds by scaffold count rather than genome count, because compare's work scales with scaffolds and MAG scaffold counts vary by orders of magnitude; a batched job is only as fast as its slowest batch.
A genome is never split across batches.
`compare_batches/manifest.tsv` records the genomes and scaffolds per batch and how far the largest batch sits from the mean.
A batch with no scaffolds, which happens when there are more batches than genomes, writes its marker and does no work.

**Each batch is given the WHOLE stb with `-s` and its own scaffold list with `-sc`.**
A subset stb does not work: inStrain's `find_relevant_scaffolds` checks every genome found in every input profile against the stb and raises `<genome> is in input <profile> but not the provided stb file!` the moment one is missing.
That killed all 96 batches of the first attempt on 2026-12-15, in argument parsing, before any work: every batch log was identical and 2,152 bytes.
So the stb describes the whole reference and the batch is expressed as the scaffold list.

`select_compare_profiles` chooses the usable profiles **once**, so every batch compares the same samples.
**inStrain compare fails outright the moment one input profile lacks genome-level information**, and a sample with essentially no coverage against the MegaMAG never produces that file.
So the usable profiles are selected at run time rather than assumed.

`compare_inputs.txt` accounts for every sample in the table, under one of three headings: compared, excluded as long-read, or excluded for having no genome-level profile info.
A sample missing from an analysis has to be visible in that analysis's own output, not merely absent.
If fewer than two profiles are usable the rule fails, since a pairwise comparison needs two.

`instrain_compare` then merges the batches into one set of tables under `compare/output/`, concatenating each table type with a single header.
Nothing is deduplicated: each batch holds a distinct set of genomes, so a row cannot appear twice.
`compare_merge.txt` reports the rows merged per table and names any batch that produced no output, so an empty batch is visible rather than silently absent.

Outputs, per set:

```
output/strain/<Set>/megamag/megamag.fna
output/strain/<Set>/megamag/megamag.stb
output/strain/<Set>/megamag/megamag_report.txt
output/strain/<Set>/mapping/<Sample>.sorted.bam{,.bai}
output/strain/<Set>/profiles/<Sample>/
output/strain/<Set>/compare_batches/batch_<N>.scaffolds
output/strain/<Set>/compare_batches/manifest.tsv
output/strain/<Set>/compare_batches/<N>/compare/
output/strain/<Set>/compare/output/
output/strain/<Set>/compare_inputs.txt
output/strain/<Set>/compare_profiles.txt
output/strain/<Set>/compare_merge.txt
```

The field convention for "same strain" is popANI >= 99.999%, applied to `compare`'s output; this track computes the comparison and does not threshold it.

### Settings

`strain.map.bowtie2_extra`, `strain.map.bowtie2_build_extra`, `strain.instrain.profile_extra` and `strain.instrain.compare_extra` are passed through verbatim.
`strain.instrain.compare_batches` sets the number of compare jobs, default 48.

Threads: `strain_bowtie2_build` 32, `strain_bowtie2` 16, `instrain_profile` 16, `instrain_compare_batch` 8.
Cores per compare batch are low on purpose: compare is I/O bound, so parallelism comes from running many batches rather than from widening one.
Memory and runtime escalate on retry from 64 GB/480 min (index), 32 GB/480 min (map), 256 GB/2880 min (profile) and 64 GB/1440 min (compare batch, ceiling 256 GB).

## Not here yet

An AlleleFlux profile step.
Its per-position A/C/G/T counts distinguish a position identical to the reference from one with no coverage, which an inStrain SNV table does not, and the MegaMAG already carries the header form it needs, so it can be added without remapping.

Only AlleleFlux's profile step is wanted, not its full workflow: its per-position A/C/G/T counts distinguish a position identical to the reference from one with no coverage, which an inStrain SNV table does not.
