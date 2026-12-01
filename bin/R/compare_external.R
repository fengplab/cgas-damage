## cGAS binding against an external damage or repair track, within strata.
##
##   compare_external.R config.yaml   (pipeline process COMPARE_EXTERNAL) --external external_bins.tsv [--tracks a,b] [--out-prefix ext]
##
## For every modelled sample and read version, binding (log2 IP/input per bin) is regressed on each
## external track, comparing only bins of the same repeat class, GC and mappability, with standard
## errors clustered by satellite array or genomic block -- the same Level 1 fit the motif models use,
## with the track in place of a motif count. The per-sample effects are then pooled across samples
## (metafor, REML) and shrunk (ashr), as in Levels 2-3.
##
## Bins without confident liftover data are dropped, not set to zero. The count that survives is
## reported per sample, because in satellite DNA it will be small.
##
## Two models per track, the same before-and-after pair the motif models use:
##   within_class   strata = repeat class x GC x mappability -- bins compared inside their class
##   ignoring_class strata = GC x mappability only
## A track whose effect collapses between the two is tracking repeat context, not damage.
##
## Outputs (tables/ and figures/ of the crossrun outdir):
##   <prefix>_level1.tsv      one row per sample x arm x model x track
##   <prefix>_overall.tsv     pooled and shrunk effects
##   <prefix>_before_after.tsv
##   figures <prefix>01_effects, <prefix>02_before_after
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
for (f in c("utils.R", "bin_io.R", "models_lib.R")) source(file.path(here, f))
a <- commandArgs(TRUE); cfg <- args_config()
num4 <- function(x) { for (c in names(x)) if (is.double(x[[c]])) set(x, j = c, value = signif(x[[c]], 4)); x }
opt <- function(k, d = NULL) { i <- match(k, a); if (is.na(i) || i == length(a)) d else a[i + 1] }
ext_file <- opt("--external") %||% stop("--external <external_bins.tsv> is required")
prefix <- opt("--out-prefix", "ext")
want <- opt("--tracks"); want <- if (is.null(want)) NULL else strsplit(want, ",")[[1]]
s <- bm_settings(cfg); need_pkgs(c("fixest", "metafor", "ashr"))
suppressPackageStartupMessages({ library(ggplot2) })
fixest::setFixest_nthreads(s$threads); fixest::setFixest_notes(FALSE)
set.seed(s$seed)

B <- bin_dir(cfg); P <- model_libraries(cfg, B)
A <- load_model_annot(cfg, B, s)
E <- fread(ext_file)
if (!all(c("chrom", "bin") %in% names(E))) stop(ext_file, ": needs chrom and bin columns")
tracks <- setdiff(names(E), c("chrom", "bin", "confident_frac"))
if (!is.null(want)) {
  miss <- setdiff(want, tracks); if (length(miss)) stop("--tracks not in ", ext_file, ": ", paste(miss, collapse = ", "))
  tracks <- want
}
if (!length(tracks)) stop(ext_file, " holds no track column")
msg("external tracks: ", paste(tracks, collapse = ", "))

## bins line up by chrom + bin index; a mismatch here is a different bin size, not something to paper over
A[, row := .I]
if (anyDuplicated(E, by = c("chrom", "bin"))) stop(ext_file, ": duplicated chrom/bin rows")
matched <- nrow(merge(A[, .(chrom, bin)], E[, .(chrom, bin)], by = c("chrom", "bin")))
if (matched < 0.5 * nrow(E) || matched < 0.5 * nrow(A))
  stop(ext_file, " does not line up with the bin table: only ", matched, " of its ", nrow(E),
       " rows match one of the ", nrow(A), " bins. It must be built at the same bin size (",
       bin_manifest(B)$bin_size[1], " bp) and with the same contig names.")
M <- merge(A[, .(chrom, bin, row)], E, by = c("chrom", "bin"), all.x = TRUE, sort = FALSE)
setorder(M, row)
stopifnot(nrow(M) == nrow(A))
for (tr in tracks) set(M, j = tr, value = suppressWarnings(as.numeric(M[[tr]])))
have_ext <- Reduce(`&`, lapply(tracks, function(tr) is.finite(M[[tr]])))
msg(sprintf("%d of %d bins carry confident data for every track (%.1f%%)",
            sum(have_ext), nrow(M), 100 * sum(have_ext) / nrow(M)))
if (sum(have_ext) < s$min_bins_per_class) stop("only ", sum(have_ext), " bins have confident external data; ",
                                               "nothing can be fitted. Check the liftover summary.")

fit_one <- function(dd, fe, model, cls, sid, arm, tr) {
  out <- data.table(sample_id = sid, arm = arm, model = model, class = cls, track = tr, estimate = NA_real_,
                    se = NA_real_, t = NA_real_, p = NA_real_, n_bins = nrow(dd), n_clusters = uniqueN(dd$cluster),
                    se_type = NA_character_, status = "not estimable: no variation in the track")
  if (!is.finite(stats::var(dd$x)) || stats::var(dd$x) == 0) return(out)
  ncl <- uniqueN(dd$cluster)
  vc <- if (ncl >= s$min_clusters) ~cluster else "hetero"
  fit <- tryCatch(fixest::feols(stats::as.formula(paste("y ~ x |", fe)), data = dd, vcov = vc, lean = TRUE, warn = FALSE),
                  error = function(e) { msg("WARNING: ", sid, " ", arm, " ", model, " ", tr, ": ", conditionMessage(e)); NULL })
  if (is.null(fit)) { out[, status := "fit failed"]; return(out) }
  ct <- fixest::coeftable(fit)
  if (!"x" %in% rownames(ct)) { out[, status := "not estimable: collinear with the strata"]; return(out) }
  out[, `:=`(estimate = ct["x", 1], se = ct["x", 2], t = ct["x", 3], p = ct["x", 4],
             se_type = if (is.character(vc)) paste0("heteroskedasticity-robust (fewer than ", s$min_clusters, " clusters)")
                       else "clustered by array / block",
             status = "estimated")]
  out
}

L1 <- list(); info <- list()
for (i in seq_len(nrow(P))) {
  sid <- P$sample_id[i]
  for (arm in s$arms) {
    b <- sample_binding(P[i], arm, s)
    if (is.null(b)) { msg("WARNING: ", sid, " ", arm, ": no reads in this read version; skipped"); next }
    keep <- A$keep_seq & b$input_ok & is.finite(b$y) & have_ext
    info[[length(info) + 1]] <- data.table(sample_id = sid, arm = arm, bins_total = nrow(A),
                                           bins_pass_usual = sum(A$keep_seq & b$input_ok & is.finite(b$y)),
                                           bins_with_external = sum(have_ext), bins_used = sum(keep))
    if (sum(keep) < s$min_bins_per_class) {
      msg("WARNING: ", sid, " ", arm, ": only ", sum(keep), " usable bins; skipped"); next }
    d0 <- data.table(y = b$y[keep], class = A$class_name[keep], cluster = A$cluster[keep],
                     stratum = strata_cols(A$gc[keep], A$mappability[keep], s))
    d0[, cls_stratum := paste(class, stratum)]
    for (tr in tracks) {
      d <- copy(d0)[, x := M[[tr]][keep]]
      L1[[length(L1) + 1]] <- fit_one(d, "cls_stratum", "within_class", "ALL", sid, arm, tr)
      L1[[length(L1) + 1]] <- fit_one(d, "stratum", "ignoring_class", "ALL", sid, arm, tr)
    }
    msg(sid, " ", arm, ": ", sum(keep), " bins, ", length(tracks), " track(s)")
  }
}
if (!length(L1)) stop("no sample could be fitted; see the warnings above")
co <- rbindlist(L1); wt(co, cfg, paste0(prefix, "_level1"))
wt(rbindlist(info), cfg, paste0(prefix, "_level1_info"))

## ------------------------------------------------------------------ pool and shrink
pool <- function(dd) {
  dd <- dd[status == "estimated" & is.finite(estimate) & is.finite(se) & se > 0]
  if (nrow(dd) < 2) return(data.table(k = nrow(dd), estimate = if (nrow(dd)) dd$estimate else NA_real_,
                                      se = if (nrow(dd)) dd$se else NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                                      p = NA_real_, tau2 = NA_real_, I2 = NA_real_, method = "too few samples"))
  m <- tryCatch(metafor::rma(yi = dd$estimate, sei = dd$se, method = if (nrow(dd) >= 3) "REML" else "FE"),
                error = function(e) NULL)
  if (is.null(m)) return(data.table(k = nrow(dd), estimate = NA_real_, se = NA_real_, ci_low = NA_real_,
                                    ci_high = NA_real_, p = NA_real_, tau2 = NA_real_, I2 = NA_real_, method = "failed"))
  data.table(k = nrow(dd), estimate = as.numeric(m$beta), se = m$se, ci_low = m$ci.lb, ci_high = m$ci.ub,
             p = m$pval, tau2 = m$tau2, I2 = m$I2, method = if (nrow(dd) >= 3) "REML" else "FE")
}
OV <- co[, pool(.SD), by = .(arm, model, track)]
OV[, q := p.adjust(p, "BH"), by = .(arm, model)]
ok <- OV[is.finite(estimate) & is.finite(se) & se > 0]
if (nrow(ok) >= 2) {
  sh <- tryCatch(ashr::ash(ok$estimate, ok$se, mixcompdist = "normal"), error = function(e) NULL)
  if (!is.null(sh)) {
    ok[, `:=`(shrunk = ashr::get_pm(sh), shrunk_sd = ashr::get_psd(sh), lfsr = ashr::get_lfsr(sh))]
    OV <- merge(OV, ok[, .(arm, model, track, shrunk, shrunk_sd, lfsr)], by = c("arm", "model", "track"), all.x = TRUE)
  }
}
wt(num4(copy(OV)), cfg, paste0(prefix, "_overall"))

BA <- dcast(OV, arm + track ~ model, value.var = c("estimate", "se"))
if (all(c("estimate_within_class", "estimate_ignoring_class") %in% names(BA))) {
  BA[, difference := estimate_ignoring_class - estimate_within_class]
  BA[, share_explained_by_repeat_context :=
       fifelse(abs(estimate_ignoring_class) > 2 * se_ignoring_class,
               1 - estimate_within_class / estimate_ignoring_class, NA_real_)]
  wt(num4(copy(BA)), cfg, paste0(prefix, "_before_after"))
}

## ------------------------------------------------------------------ figures
pd <- OV[is.finite(estimate)]
if (nrow(pd)) {
  pd[, lab := paste(track, model, sep = " / ")]
  p1 <- ggplot(pd, aes(estimate, lab, colour = arm)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, orientation = "y", position = position_dodge(0.4)) +
    geom_point(size = 2, position = position_dodge(0.4)) +
    labs(x = "Change in binding per unit of the external track (95% interval)", y = NULL,
         title = "cGAS binding against external damage and repair tracks") + theme_x(9)
  save_plot(p1, cfg, paste0(prefix, "01_effects"), max(7, 4 + text_in(pd$lab, 9)), max(3, 1.2 + 0.35 * nrow(pd)))
  fig_note(cfg, paste0(prefix, "01_effects"), sprintf("%d sample-level fits pooled; bins restricted to confident liftover.", nrow(co[status == "estimated"])))
}
if (exists("BA") && nrow(BA) && "estimate_within_class" %in% names(BA)) {
  bd <- melt(BA[, .(arm, track, `Repeat class ignored` = estimate_ignoring_class, `Within repeat class` = estimate_within_class)],
             id.vars = c("arm", "track"), variable.name = "model", value.name = "estimate")[is.finite(estimate)]
  if (nrow(bd)) {
    p2 <- ggplot(bd, aes(estimate, paste(track, arm), colour = model)) +
      geom_vline(xintercept = 0, colour = "grey60") + geom_point(size = 2.5) +
      scale_colour_manual(values = c("Repeat class ignored" = "#eb6834", "Within repeat class" = "#2a78d6"), name = NULL) +
      labs(x = "Change in binding per unit of the external track", y = NULL,
           title = "External-track effects before and after the repeat-class comparison") + theme_x(9)
    save_plot(p2, cfg, paste0(prefix, "02_before_after"), 7, max(3, 1.2 + 0.4 * nrow(bd)))
    fig_note(cfg, paste0(prefix, "02_before_after"), "A track whose effect collapses within class is tracking repeat context.")
  }
}
msg("done: ", nrow(co), " sample-level fits, ", nrow(OV), " pooled effects")
