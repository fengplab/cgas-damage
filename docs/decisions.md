# Decisions

Decisions about this workflow, who made them, and when. Scientific choices are the project owner's.

| Date | Decision | By |
| - | - | - |
| 2026-12-01 | Convert the DNA-damage arm to a Nextflow pipeline; the liftover map, blacklists, bigWig download and sample sheet stay one-off setup steps whose existing outputs are pipeline inputs | owner |
| 2026-12-01 | Delete the virus-report code (report, repeat/region figures, bin tuning, Level 1–3 motif models, extra plots) from this fork | owner |
| 2026-12-01 | Motif steps optional (`--run_motifs`); when they run, compare motif-family prevalence between sample groups in COMPARE_PEAKS. Motif sites are not added to the bin table (only the removed motif models used them) | owner |
| 2026-12-01 | Drop the bin-size drift check and the insert-size / array-position / peak-shape QC; bin size from `--bin_size`, `bins.size`, or the virus run's tuning record | owner (default accepted) |
| 2026-12-01 | Trusted published containers (biocontainers) for single tools; one custom image for Python/R steps unless the newest versions conflict. MEME 5.5.9 conflicts with the newest R/Python, so the motif steps have a second image | owner |
| 2026-12-01 | The 1 GB login-node download guideline does not apply to the bigWig download | owner |
| 2026-12-01 | `conf/config_damage.yaml` (the config used on the cluster) is the default configuration | owner |
| 2026-12-09 | External blacklists act on the external comparison only, by dropping every confident tile that touches a blacklisted base (bins left with no tile become NA). Not chosen: dropping bins by overlap fraction, or putting the blacklist in `exclude_bed` (deletes the satellite compartment from every result) | owner (proposed default accepted) |
| 2026-12-14 | Each IP is compared with the input BAM from its own nf-core run. The same-named input copies in different run folders are different libraries (their read counts differ: `samtools idxstats` checksums of the four MDA-MB-231 copies all differ) and are kept apart, with the run folder in their library name. (crossrun had used one copy per cell line for every IP.) | owner |
| 2026-12-14 | A BAM index older than its BAM stops the sample-sheet step and the pipeline launch (region reads through a stale index can be silently wrong) | Claude (silent-error check) |
| 2026-12-09 | Keep `bins.unique_mapq: 255` for the `uniq` read version. Noted for the record: bowtie2 writes MAPQ 0–42, so on bowtie2 BAMs this keeps only reads with MAPQ ≥ 255 | owner |
