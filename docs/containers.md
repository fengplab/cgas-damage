# Containers

Every pipeline process runs in a Singularity image pinned to an exact tag. Images are pulled automatically on
first use and kept in the project's Singularity cache (`.singularity/images/` in the launch directory), so each
image is downloaded once per project directory. Running the pipeline needs no account with any container service.

## Images used by the pipeline

| Process | Image |
|-|-|
| GENMAP_INDEX, GENMAP_MAP | `quay.io/biocontainers/genmap:1.3.0--h9948957_4` (UNVERIFIED: tag not yet confirmed to resolve) |
| PREPARE_INPUTS, MAPPABILITY, DESIGN, BIN_ANNOTATE, BIN_SIGNAL, TRACKS_TO_BINS, COMPARE_EXTERNAL, COMPARE_PEAKS | `cgas-damage-r` |
| MOTIF_DISCOVERY, MOTIF_SCAN (only with `--run_motifs true`) | `cgas-damage-motifs` |

Tools used on their own run from trusted published images (biocontainers). The two project images exist because
those processes run Python and R scripts that need specific package combinations together with command-line tools.
MEME Suite has its own image because its newest release cannot share an environment with the newest R and Python.

## Images published for this pipeline

Images made for this pipeline are public ORAS artifacts on Docker Hub, one repository per image, pulled as
`oras://docker.io/bradlem9/<name>:<tag>`. Pulling them needs a Singularity version that supports `oras://` URIs.

[`containers.tsv`](containers.tsv) is the authoritative list. The pipeline reads it when a run starts
(`params.containers_tsv`) and gives each process the image recorded under its name; a run stops before any task
if a needed name is missing.

| Name | Contents | Used by | Image |
|-|-|-|-|
| `cgas-damage-r` | Python 3.15.2, R 4.5.3 (data.table, ggplot2, fixest, metafor, ashr, pheatmap, UpSetR), bedtools 2.31.1, samtools 1.25, UCSC bigWig tools 502 (`pixi.lock`, environment `pipeline`) | see above | not yet published |
| `cgas-damage-motifs` | MEME Suite 5.5.9, Python 3.15.0, R 4.5.2 and the `cgas-damage-r` tools (`pixi.lock`, environment `motifs`) | MOTIF_DISCOVERY, MOTIF_SCAN | not yet published |

The recipe each image was built from is in `.singularity/recipes/<name>.def`.

## Pull limits

Docker Hub limits pulls per 6 hours (100 per IP address without an account, 200 with a free account). Because
images are cached per project directory, a pipeline run normally pulls each image only once.
