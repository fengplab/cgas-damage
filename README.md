# cGAS binding under chemotherapy

Where does cytosolic Flag-cGAS bind the genome in cells treated with chemotherapeutics, and does that binding track
published maps of where DNA damage forms and is repaired? This repository is the DNA-damage arm of the cGAS
project: a fork of `fengplab/chipseq_crossrun` reduced to what this question uses, run as a Nextflow pipeline.

Genome: T2T-CHM13v2.0 (`GCA_009914755.4`; the BAMs were aligned to `GCF_009914755.1`, the same assembly under
RefSeq names, normalised through `hs1.chromAlias.txt`). External data: GSE82213 (Hu et al., PNAS 2016), hg19.

## What runs where

| | where | how |
| - | - | - |
| one-off setup (`setup/`) | cluster: login node, or `sbatch` where marked | `pixi run -e setup <task>` from the project directory on BeeGFS |
| the pipeline (`main.nf`) | cluster, Slurm | `sbatch run_slurm.sh <run name>` from the project directory on BeeGFS |
| tests | cloud session or any Linux machine | `pixi run -e test test`, `pixi run -e test test-pipeline` |

The project directory is this repository's clone on BeeGFS. Nextflow's work directory (`work_<run name>/`) and the
Singularity cache (`.singularity/`) live there. Final tables and figures are published to NFS
(`params.publish_dir`), with `mode: 'copy'`, so the laptop can open them.

## The pipeline

```
samplesheet ─► PREPARE_INPUTS ─► MAPPABILITY (GenMap, or a supplied bedGraph) ─► BIN_ANNOTATE ─┐
                     │                                                            BIN_SIGNAL ───┤ (one task per BAM)
                     ├─► DESIGN ─────────────────────────────────────────────────────────────────┤
                     │   TRACKS_TO_BINS (bigWigs × confident liftover map × blacklists) ─────────┴─► COMPARE_EXTERNAL
                     ├─► [MOTIF_DISCOVERY ─► MOTIF_SCAN]  (only with --run_motifs true) ──┐
                     └──────────────────────────────────────────────────────────────────────┴─► COMPARE_PEAKS
```

| Process | What it does | Code |
| - | - | - |
| PREPARE_INPUTS | contig alias table, canonical genome sizes, RepeatMasker / CenSat classes, exclude BED, peaks as BED5 | `bin/steps/01_prepare_inputs.sh` |
| GENMAP_INDEX, GENMAP_MAP | single-copy k-mer mappability (skipped when `qc.mappability_bedgraph` is set) | GenMap 1.3.0 |
| MAPPABILITY | per-base mappability track the models stratify on | `bin/steps/14_qc.sh` |
| DESIGN | which samples and covariate levels can be modelled | `bin/R/65_design.R` |
| BIN_ANNOTATE | per-bin class, satellite array, mappability, GC, N fraction | `bin/bin_table.py annotate` |
| BIN_SIGNAL | per-bin fragment coverage of one BAM (all reads, MAPQ ≥ `bins.unique_mapq`, two halves) | `bin/bin_table.py signal` |
| TRACKS_TO_BINS | each external track read on hg19 over confident tiles, carried to T2T bins; no confident tile → NA | `bin/tracks_to_bins.sh` |
| COMPARE_EXTERNAL | binding (log2 IP/input) regressed on each track within strata, per sample; pooled (REML) and shrunk | `bin/R/compare_external.R` |
| MOTIF_DISCOVERY, MOTIF_SCAN | optional: de novo motifs, families, per-peak sites | `bin/steps/02`–`05` |
| COMPARE_PEAKS | peak overlap between drugs, cell lines and time points; signal correlation; motif families per group when the motif steps ran | `bin/R/compare_peaks.R` |

Each process runs crossrun's own scripts against a per-task copy of the config (`bin/task_config.py`) that points at
the files Nextflow staged, so the analysis code is the code that produced the earlier results. Every process writes
`versions.yml`; the run collects them into `pipeline_info/software_versions.yml`.

## Inputs

| Parameter | What | Made by |
| - | - | - |
| `--config` | crossrun-style settings: genome, annotation, bin and model settings (default `conf/config_damage.yaml`) | you |
| `--samplesheet` | one row per IP: `sample_id`, covariates, `bam_file`, `control_bam`, `peaks_file` (explicit paths; each BAM needs a `<bam>.bai` no older than the BAM), and `bam_library` / `control_library` (see below) | `setup/make_samplesheet.sh` |
| `--bigwig_dir`, `--tracks` | the GSE82213 bigWigs and the track list (default `conf/tracks_damage.tsv`) | `setup/fetch_external.sh` |
| `--lift_confident_src`, `--lift_confident_t2t` | the confident per-tile hg19 → T2T map | `setup/liftover_confident.sh` |
| `--external_blacklists` | comma-separated T2T BEDs; a confident tile touching any blacklisted base is dropped, so bins left with no tile become NA (decision of 2026-12-09) | `setup/make_blacklist_*.sh` |
| `--publish_dir`, `--run_name` | NFS output directory; outputs go to `<publish_dir>/<run_name>/` | you |
| `--bin_size` | optional; default `bins.size`, else `chosen_size` from `bins.tuning_record` (the virus run's record, so both runs share one bin size) | |
| `--run_motifs`, `--skip_external`, `--skip_peaks`, `--peaks_signal`, `--comparisons` | switches | |

Cluster paths go in `conf/params_cluster.yaml`; nothing is hardcoded in the code.

**Libraries.** A library is one BAM file. nf-core writes each cell line's input BAM again, under the same file name,
in every run folder (one run per cell line × drug), and those copies differ: each run processed the input on its
own. They are therefore separate libraries, and every IP is compared with the input from its own run, the one MACS
called its peaks against. `setup/make_samplesheet.sh` names them: the file name without `.bam` and
`.mLb.clN.sorted`, with the run folder appended when several files share a name
(`MDAMB231FlagcGASinput_NA_NAh_Input_REP1__MDAMB231FlagcGAS_Cisplatin30uM_IP`), and lists each such group in its log.
The pipeline uses only these names; a sheet without them is refused.

## One-off setup steps (already run for this project)

The liftover map, the blacklists and the bigWigs exist on the cluster from earlier runs; point the pipeline at them.
These commands are here to rebuild them, or for a new external dataset. Each writes one log to
`logs/<step>_<YYYYmmdd-HHMMSS>.log` with its arguments, tool versions and outputs, and writes its output only when
it finished.

```bash
# cluster, login node, project directory on BeeGFS
pixi install -e setup
pixi run -e setup fetch-external --outdir <NFS>/external --build hg19            # dry run: lists what it would fetch
pixi run -e setup fetch-external --outdir <NFS>/external --build hg19 --go       # a few GB (login node by decision)
pixi run -e setup samplesheet --config conf/config_damage.yaml --out samplesheet_damage.tsv \
    --sheet sample_metadata.xlsx --results-root <nf-core results root>

# cluster, sbatch (more memory than a login node allows); mkdir -p logs first
sbatch setup/liftover_confident.sbatch --t2t-sizes <publish>/<run>/inputs/genome.sizes \
    --alias <publish>/<run>/inputs/chrom_alias.tsv --chain <NFS>/external/chains/hg19.hs1.rbest.chain.gz \
    --back-chain <NFS>/external/chains/hs1.hg19.rbest.chain.gz --src-sizes <NFS>/external/liftover/hg19.chrom.sizes \
    --tile 100 --outdir <project>/lift
sbatch setup/make_blacklist_reach.sbatch --chain <NFS>/external/chains/hs1.hg19.rbest.chain.gz \
    --sizes <publish>/<run>/inputs/genome.sizes --outdir <project>/blacklist

# cluster, login node (needs network for AnnotationHub)
pixi run -e setup export-exclusions <project>/blacklist/sets
pixi run -e setup blacklist-t2t --sizes <publish>/<run>/inputs/genome.sizes --outdir <project>/blacklist \
    --add excluderanges=<project>/blacklist/sets/T2T.excluderanges.bed --add gaps=<project>/blacklist/sets/T2T.UCSC.gap.bed \
    --add rdna=<rDNA model BED>
```

`genome.sizes` and `chrom_alias.tsv` come from the pipeline's PREPARE_INPUTS (published to `inputs/`), so the map
and the blacklists use the pipeline's canonical contig names; an older crossrun output directory works too
(`--crossrun DIR`). `T2T.UCSC.censat` is deliberately never a blacklist: it would remove the satellite compartment
this project studies. The rDNA model stays in the config's `exclude_bed`, as in the virus run, so both runs share a
bin set; the external-data blacklists act only on the external comparison.

## Running

```bash
# cluster, project directory on BeeGFS
mkdir -p logs
sbatch run_slurm.sh stub01 -stub-run        # first: wiring and Slurm headers, no real work
sbatch run_slurm.sh damage01                # the run
sbatch run_slurm.sh damage01_motifs --run_motifs true
```

`run_slurm.sh` loads the `nextflow` and `singularity` modules, refuses to start from NFS, and passes
`conf/params_cluster.yaml`. Every task carries `--partition`, `--ntasks`, `--cpus-per-task` and `--mem`, and no time
limit. Resource requests in `nextflow.config` are starting points: match them to what the same crossrun steps needed.

## Outputs (`<publish_dir>/<run_name>/`, NFS)

| Path | Contents |
| - | - |
| `tables/ext_level1.tsv`, `ext_level1_info.tsv` | per sample × read version × model × track: effect, SE, bins used |
| `tables/ext_overall.tsv`, `ext_before_after.tsv` | pooled effects (k, τ², I², BH q, shrunk estimate, lfsr); within-class vs class-ignored |
| `figures/ext01_effects`, `ext02_before_after` | the same, drawn |
| `tables/design_*.tsv` | samples included, estimable covariate levels, covariate associations |
| `external/` | `external_bins.tsv` (per bin, per track; NA where the map cannot reach), `tracks_summary.tsv`, `blacklist_summary.tsv` |
| `damage_peaks/` | overlap, group-specific peaks, UpSet regions, CenSat context, signal correlation / PCA, `motif_prevalence.tsv` with motifs |
| `motifs/` | with motifs: discovery summary, families, representatives, per-sample prevalence |
| `inputs/`, `qc/` | genome sizes, alias table, naming reports, peak counts; mappability per CenSat class |
| `pipeline_info/` | `software_versions.yml`, Nextflow report, timeline, trace |

The bin table and the per-library signal stay in the work directory on BeeGFS.

A result worth reporting (pre-registered): a non-zero effect on `dmg_cisplatin` that survives the within-class fit,
is much smaller on `dmg_cisplatin_vitro` and `undamaged`, and is not matched on the UV tracks.

## Before the first run

- **Pipeline `bin/` inside Singularity.** Processes call `bin/` scripts and `bin/steps/`, `bin/R/` through the `bin`
  directory Nextflow puts on `PATH`. Confirm on the first run that tasks find them (a failure says
  `task_config.py: command not found`).
- **Images.** `docs/containers.tsv` lists no published image yet; the run stops before any task until the two
  project images are built and recorded.

## Containers

| Name | Contents | Image |
| - | - | - |
| `cgas-damage-r` | Python 3.15.2, R 4.5.3 and packages, bedtools 2.31.1, samtools 1.25, UCSC bigWig tools 502 | not yet published |
| `cgas-damage-motifs` | MEME Suite 5.5.9, Python 3.15.0, R 4.5.2 and the same tools | not yet published |
| GenMap | `quay.io/biocontainers/genmap:1.3.0--h9948957_4` | biocontainers (tag UNVERIFIED) |

Details and the authoritative list: `docs/containers.md`, `docs/containers.tsv`.

## Tests

```bash
pixi install -e test
pixi run -e test test             # shellcheck, setup-script suites, unit tests, nextflow lint
pixi run -e test test-pipeline    # the whole pipeline on a synthetic fixture (local executor, no containers)
```

`tests/make_fixture.py` plants a track effect, NA regions, a blacklist, a contig the bigWigs lack, a duplicated
input BAM, drug-specific peaks and a motif; `tests/check_pipeline_outputs.py` checks each one.

## What this design cannot answer

- No untreated IP in MDA-MB-231, RCC4 or U937: this measures where cGAS sits under each drug, not what a drug changed.
- Only MDA-MB-231 and RCC4 carry all four drugs; cell line and drug are partly confounded.
- One replicate per condition: no differential-binding statistics; τ² mixes biology and noise.
- The external tracks are GM12878 / NHF1 at 200 µM for 1.5–3 h; the samples are other cell lines at 30 µM for
  18–48 h. Cisplatin damage is strongly sequence-driven (about 64% at GG), so read `dmg_cisplatin` with
  `dmg_cisplatin_vitro` and `undamaged`. hg19 has almost no satellite sequence, so the satellite compartment is
  largely outside the external comparison.
