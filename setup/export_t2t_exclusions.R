#!/usr/bin/env Rscript
## Export the T2T-CHM13v2.0 exclusion sets from the excluderanges AnnotationHub package as BED files,
## for make_blacklist_t2t_problem.sh.
##
##   pixi run -e setup export-exclusions <outdir>
##
## One-off setup step (cluster, login node; needs network). Logged by setup/run_logged.sh to
## <project dir>/logs/export_t2t_exclusions_<YYYYmmdd-HHMMSS>.log.
##
## Needs AnnotationHub and rtracklayer, and network access to the AnnotationHub server; run it on a node
## that can reach the internet. The first call downloads and caches the hub index, which takes a minute.
##
## Written:
##   T2T.excluderanges.bed   AH107304, 3565 regions -- Boyle-Lab/Blacklist software applied to T2T:
##                           high-signal and low-mappability regions. The T2T analogue of the ENCODE
##                           blacklist, and the main reason this file exists.
##   T2T.UCSC.gap.bed        AH107352, 5 regions -- assembly gaps (runs of N).
##   T2T.Lareau.numt.bed     AH107342, 817 regions -- regions of high homology to mtDNA. Optional: add
##                           it only if nuclear-mitochondrial homology matters for your assay.
##
## DELIBERATELY NOT EXPORTED: T2T.UCSC.censat (AH107351, peri/centromeric satellite). It is in the same
## package and it is the right call for many projects, but excluding satellite here would delete the
## compartment this project is about. If you ever want it, add it by hand and say so in the methods.
##
## Contig naming: these objects use UCSC chr-style names. crossrun normalises its own annotation to the
## same convention, so they should line up; make_blacklist_t2t_problem.sh checks and fails if they do not.
args <- commandArgs(TRUE)
if (length(args) < 1) stop("usage: Rscript export_t2t_exclusions.R <outdir>")
outdir <- args[1]
tmpdir <- paste0(sub("/$", "", outdir), ".tmp.", Sys.getpid())
unlink(tmpdir, recursive = TRUE)
dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)

for (p in c("AnnotationHub", "rtracklayer")) {
  if (!requireNamespace(p, quietly = TRUE))
    stop(p, " is not installed. Install it with BiocManager::install(\"", p, "\")")
}
suppressPackageStartupMessages({ library(AnnotationHub); library(rtracklayer) })

ah <- AnnotationHub()
want <- c(T2T.excluderanges = "AH107304",
          T2T.UCSC.gap      = "AH107352",
          T2T.Lareau.numt   = "AH107342")

for (nm in names(want)) {
  id <- want[[nm]]
  gr <- tryCatch(ah[[id]], error = function(e) {
    stop("could not fetch ", nm, " (", id, "): ", conditionMessage(e),
         "\nCheck the id with: query(AnnotationHub(), c(\"excluderanges\", \"T2T\"))")
  })
  f <- file.path(tmpdir, paste0(nm, ".bed"))
  export(gr, f, format = "BED")
  n <- length(gr); bp <- sum(as.numeric(width(gr)))
  if (n == 0) stop(nm, " (", id, ") has no regions")
  cat(sprintf("%-22s %s  %6d regions  %12.0f bp  -> %s\n", nm, id, n, bp, file.path(outdir, basename(f))))
}
## every set exported: move the files into place (outputs only on success)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (f in list.files(tmpdir, full.names = TRUE)) if (!file.rename(f, file.path(outdir, basename(f)))) stop("could not move ", f)
unlink(tmpdir, recursive = TRUE)
cat("AnnotationHub snapshot: ", snapshotDate(ah), "\n", sep = "")
cat("\nAdd them with, for example:\n")
cat("  --add excluderanges=", file.path(outdir, "T2T.excluderanges.bed"), " \\\n", sep = "")
cat("  --add gaps=", file.path(outdir, "T2T.UCSC.gap.bed"), "\n", sep = "")
cat("NUMT regions are optional; censat is deliberately absent (see the header of this script).\n")
