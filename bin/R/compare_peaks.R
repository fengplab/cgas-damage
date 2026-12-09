## Compare cGAS IP peaks between groups of damage samples: overlap, group-specific peaks, CenSat context, signal.
##
##   compare_peaks.R config_damage.yaml   (pipeline process COMPARE_PEAKS) [--comparisons file.tsv] [--min-overlap 0.2] [--top-n auto|N|0]
##                                [--min-mapq 0] [--pseudocount 0.01] [--threads N] [--no-signal] [--motif-dir DIR]
##
## Comparisons (built from work/samples.tsv unless --comparisons is given; written to comparisons_used.tsv in the
## same format, so that file can be edited and passed back):
##   drugs within cell line   one group per drug, all its time points pooled      (cell lines with >= 2 drugs)
##   cell lines within drug   one group per cell line, all its time points pooled (drugs with >= 2 cell lines)
##   time within series       one group per time point, inside one cell line x drug (series with >= 2 time points)
## Format: comparison <TAB> level <TAB> group <TAB> samples (comma-separated sample_ids). A sample may be in only one
## group of a comparison.
##
## Peaks: work/peaks/<sample>.bed5 from crossrun step 1 (canonical contig names, BED 0-based half-open), one unique
## interval per peak (MACS may list one interval several times, once per summit; the highest signal is kept).
## A group's peaks = its samples' peaks merged. Each comparison is done twice:
##   all    every peak
##   topN   each sample's N strongest peaks by MACS signal value (fold enrichment); N = the smallest peak count of the
##          samples in that comparison (--top-n auto), a fixed N, or off (--top-n 0). Overlap depends heavily on how
##          many peaks a sample has; the topN set takes that out.
##
## Overlap rule (--min-overlap, default 0.2, also damage_peaks.min_overlap in the config): a peak of group A is
## "found in" group B when B's peaks cover at least that fraction of the A peak's own length. Per ordered pair this
## gives the share of A's peaks found in B; bp Jaccard is reported beside it. A peak is specific to its group when
## the other groups' peaks together cover less than that fraction of it.
## UpSet unit: the comparison's peaks merged into regions; a group is present in a region when its peaks cover at
## least --min-overlap of the region.
##
## Signal (skipped with --no-signal): per-base read depth summed over every merged peak region of the samples in
## any comparison, from `samtools bedcov -Q <min-mapq>` (samtools' default filter: no unmapped, secondary, QC-fail
## or duplicate records), per million reads counted with `samtools view -c -F 0xF04 -q <min-mapq>`. Binding per
## region = log2((IP + pc) / (input + pc)) against the sample's own input (control_bam). Per comparison: Spearman
## correlation between samples over the comparison's regions, and PCA (3 or more samples) or a scatter (2 samples).
##
## Motif sites (only when the optional motif steps ran: --motif-dir, default work/scan, holds <sample>.peaks.sites.bed.gz
## from step 05): for every comparison, peak set and group, the share of the group's merged peak regions that contain at
## least one site (site midpoint) of each motif family, using the sites found in the group's OWN samples' scan windows
## (whole peak or summit +/- flank, motifs.seq_mode). Split as in the UpSet: all of the group's regions, regions only
## this group has, regions shared with some other groups, regions every group has. Descriptive, like the rest.
##
## There is one replicate per condition, so nothing here tests whether binding differs: these are descriptions of
## overlap and similarity, not differential binding.
##
## Output: <outdir>/damage_peaks/ (written to damage_peaks.tmp and moved into place only when everything succeeded)
##   comparisons_used.tsv, overlap_pairs.tsv, groups.tsv, upset_regions.tsv.gz, censat_composition.tsv,
##   specific/<comparison>__<set>__<group>.bed, signal_regions.tsv.gz, signal_correlation.tsv, signal_pca.tsv,
##   run_info.tsv, figures/<comparison>_{overlap,upset_all,upset_topN,censat,signal_cor,signal_pca|signal_scatter}.{png,pdf}
##   with motif sites: motif_prevalence.tsv, figures/<comparison>_motifs.{png,pdf}
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "utils.R"))
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
a <- commandArgs(TRUE); cfg <- args_config()
opt <- function(k, d = NULL) { i <- match(k, a); if (is.na(i) || i == length(a)) d else a[i + 1] }
dp <- cfg$damage_peaks %||% list()
min_ov <- as.numeric(opt("--min-overlap", dp$min_overlap %||% 0.2))
top_n <- as.character(opt("--top-n", dp$top_n %||% "auto"))
min_mapq <- as.integer(opt("--min-mapq", dp$min_mapq %||% 0))
pc <- as.numeric(opt("--pseudocount", dp$pseudocount %||% 0.01))
threads <- as.integer(opt("--threads", cfg$threads %||% 4))
cmp_file <- opt("--comparisons")
do_signal <- !("--no-signal" %in% a)
motif_dir <- opt("--motif-dir", file.path(cfg$work, "scan"))
SAMTOOLS <- Sys.getenv("SAMTOOLS", unset = "samtools")
if (!is.finite(min_ov) || min_ov <= 0 || min_ov > 1) stop("--min-overlap must be above 0 and at most 1")
if (!(top_n == "auto" || grepl("^[0-9]+$", top_n))) stop("--top-n must be auto, 0 (off) or a whole number")
if (!is.finite(pc) || pc <= 0) stop("--pseudocount must be above 0")
safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

FINAL <- file.path(cfg$outdir, "damage_peaks"); OUT <- paste0(FINAL, ".tmp")
unlink(OUT, recursive = TRUE); dir.create(file.path(OUT, "figures"), recursive = TRUE); dir.create(file.path(OUT, "specific"))
wtsv <- function(d, name) { f <- file.path(OUT, name); fwrite(d, f, sep = "\t", na = "NA", quote = FALSE); msg("wrote ", name, " (", nrow(d), " rows)") }
splot <- function(p, name, w, h) for (ext in c("png", "pdf")) {
  f <- file.path(OUT, "figures", paste0(name, ".", ext))
  if (ext == "png") ggsave(f, p, width = w, height = h, dpi = 150, bg = "white") else ggsave(f, p, width = w, height = h, device = cairo_pdf_or_pdf())
}

## ------------------------------------------------------------------------------------------------ intervals
## all intervals: BED, 0-based half-open
reduce_iv <- function(d) {                       # merge overlapping or touching intervals
  if (!nrow(d)) return(data.table(chrom = character(), start = integer(), end = integer()))
  d <- d[order(chrom, start)]
  d[, grp := cumsum(c(1L, as.integer(start[-1] > cummax(end)[-.N]))), by = chrom]
  d[, .(start = min(start), end = max(end)), by = .(chrom, grp)][, grp := NULL][]
}
covered <- function(q, ref) {                    # bp of each q interval covered by ref (ref must be merged)
  if (!nrow(q)) return(numeric())
  if (!nrow(ref)) return(numeric(nrow(q)))
  q <- copy(q)[, qid := .I]; r <- copy(ref)
  setkey(r, chrom, start, end)
  q2 <- q[, .(chrom, start, end = end - 1L, qid)]; r2 <- r[, .(chrom, start, end = end - 1L)]   # closed for foverlaps
  setkey(r2, chrom, start, end)
  o <- foverlaps(q2, r2, nomatch = NULL)
  if (!nrow(o)) return(numeric(nrow(q)))
  bp <- o[, .(bp = sum(pmin(i.end, end) - pmax(i.start, start) + 1)), by = qid]
  out <- numeric(nrow(q)); out[bp$qid] <- bp$bp; out
}
width <- function(d) d$end - d$start

## ------------------------------------------------------------------------------------------------ samples and peaks
S <- samples_dt(cfg)
for (k in c("sample_id", "cell_type", "drug")) if (!k %in% names(S)) stop("work/samples.tsv has no column ", k)
if (!"hours" %in% names(S)) S[, hours := NA_real_]
pk <- rbindlist(lapply(S$sample_id, function(s) {
  f <- file.path(cfg$work, "peaks", paste0(s, ".bed5"))
  if (!file.exists(f) || file.info(f)$size == 0) return(NULL)
  d <- fread(f, header = FALSE, col.names = c("chrom", "start", "end", "name", "summit"), colClasses = list(character = 1, integer = 2:3))
  i <- file.path(cfg$work, "peaks", paste0(s, ".info.tsv"))
  sig <- if (file.exists(i)) fread(i, header = TRUE) else NULL
  if (!is.null(sig) && nrow(sig) && all(c("chrom", "start", "end", "signal_value") %in% names(sig))) {
    sig <- sig[, .(signal = suppressWarnings(max(as.numeric(signal_value), na.rm = TRUE))), by = .(chrom, start, end)]
    d <- merge(d, sig, by = c("chrom", "start", "end"), all.x = TRUE)
  } else d[, signal := NA_real_]
  d <- d[, .(signal = suppressWarnings(max(signal, na.rm = TRUE))), by = .(chrom, start, end)]
  d[!is.finite(signal), signal := NA_real_]
  d[, sample_id := s]
}))
if (!nrow(pk)) stop("no peaks in work/peaks/*.bed5: run crossrun step 1 first")
np <- pk[, .N, by = sample_id]
msg(sprintf("peaks: %d of %d samples have peaks (%s unique intervals in all)", nrow(np), nrow(S), format(nrow(pk), big.mark = ",")))
nos <- setdiff(S$sample_id, np$sample_id); if (length(nos)) msg("samples with no peak file, left out of every comparison: ", paste(nos, collapse = ", "))

## ------------------------------------------------------------------------------------------------ comparisons
if (!is.null(cmp_file)) {
  CMP <- fread(cmp_file, sep = "\t", colClasses = "character")
  if (!all(c("comparison", "level", "group", "samples") %in% names(CMP))) stop(cmp_file, ": needs columns comparison, level, group, samples")
  msg("comparisons from ", cmp_file)
} else {
  rows <- list()
  add <- function(cmp, lev, grp, ids) rows[[length(rows) + 1L]] <<- data.table(comparison = cmp, level = lev, group = grp, samples = paste(ids, collapse = ","))
  P <- S[sample_id %in% np$sample_id]
  for (cl in sort(unique(P$cell_type))) { x <- P[cell_type == cl]; if (uniqueN(x$drug) >= 2)
    for (d in sort(unique(x$drug))) add(paste0(safe(cl), "__drugs"), "drugs within cell line", d, x[drug == d, sample_id]) }
  for (d in sort(unique(P$drug))) { x <- P[drug == d]; if (uniqueN(x$cell_type) >= 2)
    for (cl in sort(unique(x$cell_type))) add(paste0(safe(d), "__cell_lines"), "cell lines within drug", cl, x[cell_type == cl, sample_id]) }
  for (cl in sort(unique(P$cell_type))) for (d in sort(unique(P[cell_type == cl, drug]))) {
    x <- P[cell_type == cl & drug == d]; h <- sort(unique(as.numeric(x$hours)))
    if (length(h) >= 2) for (hh in h) add(paste0(safe(cl), "_", safe(d), "__time"), "time within series", paste0(hh, " h"), x[as.numeric(hours) == hh, sample_id])
  }
  CMP <- rbindlist(rows)
  if (!nrow(CMP)) stop("no comparison can be built: need a cell line with >= 2 drugs, a drug with >= 2 cell lines, or a series with >= 2 time points")
  msg(sprintf("comparisons built from work/samples.tsv: %d (%s)", uniqueN(CMP$comparison),
              paste(CMP[, uniqueN(comparison), by = level][, paste(V1, level)], collapse = ", ")))
}
mem <- CMP[, .(sample_id = trimws(strsplit(samples, ",")[[1]])), by = .(comparison, level, group)]
bad <- setdiff(mem$sample_id, np$sample_id)
if (length(bad)) stop("samples in the comparisons with no peaks (or not in work/samples.tsv): ", paste(unique(bad), collapse = ", "))
dup <- mem[, .N, by = .(comparison, sample_id)][N > 1]
if (nrow(dup)) stop("a sample is in two groups of one comparison: ", paste(dup$comparison, dup$sample_id, collapse = "; "))
one <- mem[, uniqueN(group), by = comparison][V1 < 2]
if (nrow(one)) stop("comparisons with fewer than two groups: ", paste(one$comparison, collapse = ", "))
wtsv(CMP, "comparisons_used.tsv")

## CenSat class of a region, by its midpoint
cs <- rd(file.path(cfg$work, "annot", "censat.class.bed"), header = FALSE, col.names = c("chrom", "start", "end", "label"))
censat_of <- function(r) {
  if (is.null(cs) || !nrow(r)) return(rep("Outside CenSat regions", nrow(r)))
  m <- r[, .(chrom, start = (start + end) %/% 2L)][, end := start + 1L][, id := .I]
  lab <- rep(NA_character_, nrow(r))
  c2 <- cs[, .(chrom, start, end = end - 1L, label)]; setkey(c2, chrom, start, end)
  o <- foverlaps(m[, .(chrom, start, end = start, id)], c2, nomatch = NULL)
  if (nrow(o)) { o <- o[, .(label = label[1]), by = id]; lab[o$id] <- o$label }
  ifelse(is.na(lab), "Outside CenSat regions", pretty_censat(lab))
}

## ------------------------------------------------------------------------------------------------ motif sites (optional)
## genomic sites from step 05: chrom start end family_id peak_id strand (BED, 0-based half-open, canonical names); the
## site position is its midpoint
MS <- NULL
site_files <- if (dir.exists(motif_dir)) Sys.glob(file.path(motif_dir, "*.peaks.sites.bed.gz")) else character()
if (length(site_files)) {
  MS <- rbindlist(lapply(unique(mem$sample_id), function(s) {
    f <- file.path(motif_dir, paste0(s, ".peaks.sites.bed.gz"))
    if (!file.exists(f) || file.info(f)$size == 0) return(NULL)
    d <- fread(cmd = paste("gzip -dc", shQuote(f)), header = FALSE, sep = "\t", col.names = c("chrom", "start", "end", "family_id", "peak_id", "strand"),
               colClasses = list(character = c(1, 4, 5, 6), integer = 2:3))
    d[, .(chrom, pos = (start + end) %/% 2L, family_id, sample_id = s)]
  }))
  noscan <- setdiff(unique(mem$sample_id), unique(MS$sample_id))
  if (length(noscan)) stop("motif sites missing for ", paste(noscan, collapse = ", "), " in ", motif_dir,
                           " (every compared sample must have been scanned, or none)")
  msg(sprintf("motif sites: %s sites of %d families in %d samples (%s)", format(nrow(MS), big.mark = ","),
              uniqueN(MS$family_id), uniqueN(MS$sample_id), motif_dir))
} else msg("no motif sites in ", motif_dir, ": motif comparison skipped (the motif steps did not run)")
motif_rows <- list()
sites_in <- function(sm, R) {                    # region index (row of R) of each site, by midpoint; closed intervals
  if (!nrow(sm) || !nrow(R)) return(data.table(region = integer(), family_id = character()))
  r <- R[, .(chrom, start, end = end - 1L, region = .I)]; setkey(r, chrom, start, end)
  o <- foverlaps(sm[, .(chrom, start = pos, end = pos, family_id)], r, nomatch = NULL)
  unique(o[, .(region, family_id)])
}

## ------------------------------------------------------------------------------------------------ overlap
pairs <- list(); grps <- list(); ups <- list(); comp <- list()
for (cmpn in unique(mem$comparison)) {
  M <- mem[comparison == cmpn]; lev <- M$level[1]; G <- unique(M$group)
  nps <- np[sample_id %in% M$sample_id]
  N <- if (top_n == "auto") min(nps$N) else as.integer(top_n)
  sets <- c("all", if (N > 0) "topN")
  for (set in sets) {
    sp <- pk[sample_id %in% M$sample_id]
    if (set == "topN") { sp <- sp[order(sample_id, -signal, chrom, start)][, head(.SD, N), by = sample_id]
      nsig <- pk[sample_id %in% M$sample_id & is.na(signal), .N]
      if (nsig) msg(cmpn, ": ", nsig, " peaks without a MACS signal value rank last in the topN set") }
    gp <- lapply(setNames(G, G), function(g) reduce_iv(sp[sample_id %in% M[group == g, sample_id], .(chrom, start, end)]))
    for (g in G) {
      others <- reduce_iv(rbindlist(gp[setdiff(G, g)]))
      fo <- covered(gp[[g]], others) / width(gp[[g]])
      all_o <- Reduce(`&`, lapply(setdiff(G, g), function(h) covered(gp[[g]], gp[[h]]) / width(gp[[g]]) >= min_ov))
      spec <- gp[[g]][fo < min_ov]
      fwrite(spec, file.path(OUT, "specific", paste0(safe(cmpn), "__", set, "__", safe(g), ".bed")), sep = "\t", col.names = FALSE)
      grps[[length(grps) + 1L]] <- data.table(comparison = cmpn, level = lev, peak_set = set, top_n = if (set == "topN") N else NA_integer_,
        group = g, n_samples = M[group == g, .N], samples = paste(M[group == g, sample_id], collapse = ","),
        n_peaks = nrow(gp[[g]]), bp = sum(width(gp[[g]])), n_specific = nrow(spec), n_found_in_every_other_group = sum(all_o))
      for (h in setdiff(G, g)) {
        f <- covered(gp[[g]], gp[[h]]) / width(gp[[g]])
        ib <- sum(covered(gp[[g]], gp[[h]]))
        pairs[[length(pairs) + 1L]] <- data.table(comparison = cmpn, level = lev, peak_set = set, group_a = g, group_b = h,
          n_peaks_a = nrow(gp[[g]]), n_peaks_b = nrow(gp[[h]]), n_a_found_in_b = sum(f >= min_ov), frac_a_found_in_b = mean(f >= min_ov),
          bp_a = sum(width(gp[[g]])), bp_b = sum(width(gp[[h]])), bp_intersect = ib,
          jaccard_bp = ib / (sum(width(gp[[g]])) + sum(width(gp[[h]])) - ib), min_overlap = min_ov)
      }
    }
    ## UpSet regions: the comparison's peaks merged; a group is present when it covers >= min_overlap of the region
    R <- reduce_iv(rbindlist(gp))
    pres <- sapply(G, function(g) covered(R, gp[[g]]) / width(R) >= min_ov)
    if (is.null(dim(pres))) pres <- matrix(pres, nrow = 1, dimnames = list(NULL, G))
    R[, groups := apply(pres, 1, function(z) paste(G[z], collapse = "+"))]
    R[, n_groups := rowSums(pres)]
    R[, censat_class := censat_of(R)]
    n0 <- R[n_groups == 0, .N]
    if (n0) msg(sprintf("%s (%s): %d of %d merged regions are covered below %.0f%% by every group (chained peaks); kept in the table, left out of the UpSet",
                        cmpn, set, n0, nrow(R), 100 * min_ov))
    ups[[length(ups) + 1L]] <- cbind(data.table(comparison = cmpn, peak_set = set), R)
    if (requireNamespace("UpSetR", quietly = TRUE) && sum(R$n_groups > 0) > 0) {
      lst <- lapply(setNames(G, G), function(g) which(pres[, g]))
      lst <- lst[lengths(lst) > 0]
      if (length(lst) >= 2) save_pheatmap(function() print(UpSetR::upset(UpSetR::fromList(lst), nsets = length(lst), nintersects = 30,
          order.by = "freq", mainbar.y.label = "Merged peak regions", sets.x.label = "Regions per group", main.bar.color = "#2a78d6")),
          list(figures = file.path(OUT, "figures")), paste0(safe(cmpn), "_upset_", set), width = 9, height = 5.5)
    }
    ## CenSat class of specific / partly shared / shared-by-all regions, per group
    for (g in G) {
      z <- R[pres[, g]]
      if (!nrow(z)) next
      z[, category := fifelse(n_groups == 1, "only this group", fifelse(n_groups == length(G), "every group", "some other groups"))]
      comp[[length(comp) + 1L]] <- z[, .N, by = .(category, censat_class)][, `:=`(comparison = cmpn, peak_set = set, group = g)]
    }
    ## motif families in the group's regions, from the group's own samples' sites
    if (!is.null(MS)) {
      fams <- sort(unique(MS$family_id))
      for (g in G) {
        idx <- which(pres[, g])
        if (!length(idx)) next
        hit <- sites_in(MS[sample_id %in% M[group == g, sample_id]], R)[region %in% idx]
        cat_of <- fifelse(R$n_groups[idx] == 1, "only this group", fifelse(R$n_groups[idx] == length(G), "every group", "some other groups"))
        cats <- c(list(`all of the group's regions` = idx), split(idx, cat_of))
        for (cn in names(cats)) {
          ri <- cats[[cn]]
          h <- hit[region %in% ri, .(n_with_site = uniqueN(region)), by = family_id]
          d <- data.table(family_id = fams)[h, n_with_site := i.n_with_site, on = "family_id"][is.na(n_with_site), n_with_site := 0L]
          motif_rows[[length(motif_rows) + 1L]] <- d[, `:=`(comparison = cmpn, peak_set = set, group = g, category = cn,
                                                            n_regions = length(ri), pct = 100 * n_with_site / length(ri))]
        }
      }
    }
  }
}
PAIRS <- rbindlist(pairs); GRPS <- rbindlist(grps); UPS <- rbindlist(ups); COMP <- rbindlist(comp)
COMP[, pct := 100 * N / sum(N), by = .(comparison, peak_set, group, category)]
setcolorder(COMP, c("comparison", "peak_set", "group", "category", "censat_class", "N", "pct"))
wtsv(PAIRS, "overlap_pairs.tsv"); wtsv(GRPS, "groups.tsv"); wtsv(COMP, "censat_composition.tsv")
if (length(motif_rows)) {
  MOT <- rbindlist(motif_rows)
  setcolorder(MOT, c("comparison", "peak_set", "group", "category", "family_id", "n_regions", "n_with_site", "pct"))
  wtsv(MOT, "motif_prevalence.tsv")
  for (cmpn in unique(MOT$comparison)) {
    z <- MOT[comparison == cmpn & peak_set == "all" & category == "all of the group's regions"]
    if (!nrow(z)) next
    top <- z[, max(pct), by = family_id][order(-V1)][seq_len(min(40, .N)), family_id]     # at most 40 families drawn
    z <- z[family_id %in% top][, family_id := factor(family_id, rev(top))]
    p <- ggplot(z, aes(group, family_id, fill = pct)) + geom_tile(colour = "white") +
      geom_text(aes(label = sprintf("%.0f", pct)), size = 2.4) +
      scale_fill_gradient(low = "#f1f6fb", high = "#2a78d6", limits = c(0, NA), name = "% of the group's\npeak regions\nwith a site") +
      labs(x = NULL, y = "Motif family", title = paste(cmpn, "- motif families in each group's peaks"),
           subtitle = "All peaks; sites from each group's own scan windows; up to 40 families with the highest share") +
      theme_x(9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")
    splot(p, paste0(safe(cmpn), "_motifs"), 3.5 + 1.1 * uniqueN(z$group), 2 + 0.2 * uniqueN(z$family_id))
  }
}
fwrite(UPS, file.path(OUT, "upset_regions.tsv.gz"), sep = "\t", quote = FALSE); msg("wrote upset_regions.tsv.gz (", nrow(UPS), " rows)")

for (cmpn in unique(PAIRS$comparison)) {
  d <- PAIRS[comparison == cmpn]
  d[, lab := sprintf("%.0f%%\n(J %.2f)", 100 * frac_a_found_in_b, jaccard_bp)]
  d[, peak_set := factor(peak_set, c("all", "topN"), c("all peaks", sprintf("top %s per sample", GRPS[comparison == cmpn & peak_set == "topN", top_n[1]])))]
  p <- ggplot(d, aes(group_b, group_a, fill = 100 * frac_a_found_in_b)) + geom_tile(colour = "white") +
    geom_text(aes(label = lab), size = 2.6) + facet_wrap(~peak_set) +
    scale_fill_gradient(low = "#f1f6fb", high = "#2a78d6", limits = c(0, 100), name = "% of row's\npeaks found") +
    labs(x = "found in (group B)", y = "peaks of (group A)", title = cmpn,
         subtitle = sprintf("A peak counts as found when B's peaks cover >= %.0f%% of it; J = bp Jaccard", 100 * min_ov)) +
    theme_x(9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")
  n <- uniqueN(d$group_a); splot(p, paste0(safe(cmpn), "_overlap"), 3 + 2.2 * n * uniqueN(d$peak_set), 2 + 0.55 * n)
  z <- COMP[comparison == cmpn & peak_set == "all"]
  if (nrow(z)) {
    top <- z[, sum(N), by = censat_class][order(-V1)][seq_len(min(8, .N)), censat_class]
    z[!censat_class %in% top, censat_class := "other CenSat classes"]
    z <- z[, .(pct = sum(pct)), by = .(group, category, censat_class)]
    z[, category := factor(category, c("only this group", "some other groups", "every group"))]
    p <- ggplot(z, aes(category, pct, fill = censat_class)) + geom_col(width = 0.75) + facet_wrap(~group, nrow = 1) +
      labs(x = NULL, y = "Merged peak regions (%)", fill = "CenSat class (region midpoint)", title = paste(cmpn, "- where shared and group-specific peaks sit")) +
      theme_x(9) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "right")
    splot(p, paste0(safe(cmpn), "_censat"), 3 + 2.4 * uniqueN(z$group), 4.5)
  }
}

## ------------------------------------------------------------------------------------------------ signal
if (do_signal) {
  for (k in c("bam_file", "control_bam")) if (!k %in% names(S)) stop("work/samples.tsv has no column ", k, " (needed for the signal comparison; --no-signal skips it)")
  use <- unique(mem$sample_id)
  libs <- unique(rbind(S[sample_id %in% use, .(lib = sample_id, bam = bam_file, type = "IP")],
                       S[sample_id %in% use & nzchar(control_bam), .(lib = control_bam, bam = control_bam, type = "input")]))
  miss <- libs[!file.exists(bam)]
  if (nrow(miss)) stop("BAM files not found: ", paste(miss$bam, collapse = ", "))
  noin <- S[sample_id %in% use & !nzchar(control_bam), sample_id]
  if (length(noin)) msg("WARNING: no control_bam for ", paste(noin, collapse = ", "), ": their binding is NA")
  SR <- reduce_iv(pk[sample_id %in% use, .(chrom, start, end)])
  msg(sprintf("signal: %s merged peak regions x %d libraries (%d IP, %d input)", format(nrow(SR), big.mark = ","), nrow(libs),
              libs[type == "IP", .N], libs[type == "input", .N]))
  al <- rd(file.path(cfg$work, "annot", "chrom_alias.tsv"), header = FALSE, col.names = c("from", "to"))
  sh <- function(args) { r <- system2(SAMTOOLS, args, stdout = TRUE, stderr = TRUE); st <- attr(r, "status")
    if (!is.null(st) && st != 0) stop("samtools ", paste(args, collapse = " "), " failed: ", paste(head(r, 5), collapse = " ")); r }
  sv <- sh("--version")[1]
  one_lib <- function(i) {
    b <- libs$bam[i]
    hd <- grep("^@SQ", sh(c("view", "-H", shQuote(b))), value = TRUE)
    sn <- sub(".*\tSN:([^\t]+).*", "\\1", hd)
    canon <- if (!is.null(al)) ifelse(sn %in% al$from, al$to[match(sn, al$from)], sn) else sn
    nm <- setNames(sn, canon)[!duplicated(canon)]
    mc <- setdiff(unique(SR$chrom), names(nm))
    if (length(mc)) stop(b, ": no contig for ", paste(head(mc, 5), collapse = ", "), " (contig names must agree; checked via work/annot/chrom_alias.tsv)")
    bed <- tempfile(fileext = ".bed")
    fwrite(SR[, .(nm[chrom], start, end)], bed, sep = "\t", col.names = FALSE)     # BED, 0-based half-open, BAM's names
    o <- sh(c("bedcov", "-Q", min_mapq, bed, shQuote(b)))
    unlink(bed)
    sums <- as.numeric(vapply(strsplit(o, "\t"), function(z) z[length(z)], ""))
    if (length(sums) != nrow(SR)) stop(b, ": samtools bedcov returned ", length(sums), " rows for ", nrow(SR), " regions")
    reads <- as.numeric(sh(c("view", "-c", "-F", "0xF04", "-q", min_mapq, shQuote(b)))[1])
    if (!is.finite(reads) || reads <= 0) stop(b, ": no reads pass samtools view -c -F 0xF04 -q ", min_mapq)
    list(sums = sums, reads = reads)
  }
  res <- parallel::mclapply(seq_len(nrow(libs)), one_lib, mc.cores = max(1L, min(threads, nrow(libs))))
  err <- vapply(res, inherits, TRUE, "try-error"); if (any(err)) stop(as.character(res[[which(err)[1]]]))
  W <- width(SR)
  dep <- sapply(res, function(r) r$sums / W / (r$reads / 1e6)); if (is.null(dim(dep))) dep <- matrix(dep, nrow = 1)
  colnames(dep) <- libs$lib
  for (i in seq_len(nrow(libs))) msg(sprintf("  %s %s: %s counted reads", libs$type[i], basename(libs$bam[i]), format(res[[i]]$reads, big.mark = ",")))
  ipS <- S[sample_id %in% use]
  lr <- sapply(ipS$sample_id, function(s) { cb <- ipS[sample_id == s, control_bam]
    if (!nzchar(cb)) return(rep(NA_real_, nrow(SR))); log2((dep[, s] + pc) / (dep[, cb] + pc)) })
  if (is.null(dim(lr))) lr <- matrix(lr, nrow = 1, dimnames = list(NULL, ipS$sample_id))
  SIG <- cbind(SR, as.data.table(lr))
  fwrite(SIG, file.path(OUT, "signal_regions.tsv.gz"), sep = "\t", quote = FALSE)
  msg("wrote signal_regions.tsv.gz (", nrow(SIG), " regions; one log2 IP/input column per sample)")
  cors <- list(); pcs <- list()
  for (cmpn in unique(mem$comparison)) {
    M <- mem[comparison == cmpn]
    Rg <- reduce_iv(pk[sample_id %in% M$sample_id, .(chrom, start, end)])
    keep <- covered(SR, Rg) > 0
    X <- lr[keep, M$sample_id, drop = FALSE]
    X <- X[rowSums(is.finite(X)) == ncol(X), , drop = FALSE]
    if (nrow(X) < 10) { msg(cmpn, ": fewer than 10 regions with binding in every sample; signal comparison skipped"); next }
    cm <- cor(X, method = "spearman")
    cc <- as.data.table(as.table(cm)); setnames(cc, c("sample_a", "sample_b", "spearman_rho"))
    cors[[length(cors) + 1L]] <- cc[, `:=`(comparison = cmpn, n_regions = nrow(X))]
    ann <- data.frame(group = M$group, row.names = M$sample_id)
    save_pheatmap(function() pheatmap::pheatmap(cm, annotation_col = ann, annotation_row = ann, display_numbers = TRUE, number_format = "%.2f",
        fontsize = 7, color = colorRampPalette(c("white", "#2a78d6", "#0c447c"))(50),
        main = sprintf("%s: Spearman rho of log2 IP/input over %s peak regions", cmpn, format(nrow(X), big.mark = ","))),
      list(figures = file.path(OUT, "figures")), paste0(safe(cmpn), "_signal_cor"), width = 4 + 0.45 * ncol(cm), height = 3 + 0.4 * ncol(cm))
    if (ncol(X) >= 3) {
      pr <- prcomp(t(X), center = TRUE, scale. = FALSE)
      ve <- 100 * pr$sdev^2 / sum(pr$sdev^2)
      pd <- data.table(sample_id = rownames(pr$x), PC1 = pr$x[, 1], PC2 = pr$x[, 2])[M, on = "sample_id"]
      pd <- merge(pd, S[, .(sample_id, hours)], by = "sample_id")
      pcs[[length(pcs) + 1L]] <- pd[, .(comparison = cmpn, sample_id, group, PC1, PC2, pc1_pct = ve[1], pc2_pct = ve[2], n_regions = nrow(X))]
      p <- ggplot(pd, aes(PC1, PC2, colour = group)) + geom_point(size = 2.5) +
        geom_text(aes(label = paste0(hours, " h")), vjust = -0.9, size = 2.6, show.legend = FALSE) +
        labs(x = sprintf("PC1 (%.0f%%)", ve[1]), y = sprintf("PC2 (%.0f%%)", ve[2]), colour = NULL,
             title = paste(cmpn, "- PCA of log2 IP/input"), subtitle = sprintf("%s peak regions; centred, not scaled", format(nrow(X), big.mark = ","))) +
        theme_x(9) + theme(legend.position = "right")
      splot(p, paste0(safe(cmpn), "_signal_pca"), 6, 4.5)
    } else {
      d <- data.table(x = X[, 1], y = X[, 2])
      p <- ggplot(d, aes(x, y)) + geom_bin2d(bins = 60) + geom_abline(colour = "#e34948", linewidth = 0.4) +
        scale_fill_gradient(low = "#e6f1fb", high = "#0c447c", trans = "log10", name = "Regions") +
        labs(x = sprintf("%s (%s)", colnames(X)[1], M[sample_id == colnames(X)[1], group]), y = sprintf("%s (%s)", colnames(X)[2], M[sample_id == colnames(X)[2], group]),
             title = paste(cmpn, "- log2 IP/input per peak region"), subtitle = sprintf("Spearman rho %.2f over %s regions; red: y = x", cm[1, 2], format(nrow(X), big.mark = ","))) +
        theme_x(9) + theme(legend.position = "right")
      splot(p, paste0(safe(cmpn), "_signal_scatter"), 5.5, 4.5)
    }
  }
  if (length(cors)) wtsv(rbindlist(cors)[, .(comparison, sample_a, sample_b, spearman_rho, n_regions)], "signal_correlation.tsv")
  if (length(pcs)) wtsv(rbindlist(pcs), "signal_pca.tsv")
} else sv <- "not used (--no-signal)"

wtsv(data.table(setting = c("min_overlap", "top_n", "min_mapq", "pseudocount", "signal", "samtools", "comparisons", "crossrun_outdir", "motif_sites"),
                value = c(min_ov, top_n, min_mapq, pc, do_signal, sv, cmp_file %||% "built from work/samples.tsv", cfg$outdir,
                          if (is.null(MS)) "not used (motif steps did not run)" else motif_dir)), "run_info.tsv")
unlink(FINAL, recursive = TRUE)
if (!file.rename(OUT, FINAL)) stop("could not move ", OUT, " to ", FINAL)
msg("done: ", FINAL)
