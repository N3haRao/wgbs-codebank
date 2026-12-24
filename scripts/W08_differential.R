#!/usr/bin/env Rscript
# =============================================================================
# W08_differential.R  --  differential methylation between two groups (DSS)
# =============================================================================
# CpG level: DSS (Feng et al. 2014; Wu et al. 2015) models read counts at each CpG with a beta-binomial (dispersion
# shrunk across sites), smooths levels over neighbouring CpGs (WGBS has few reads per site), and tests case vs
# control with a Wald test. DMRs = runs of CpGs with p < dmr_p_threshold, |difference| >= dmr_delta, at least
# dmr_min_cpg CpGs and dmr_min_length bp (callDMR). Positive difference = more methylated in the case group.
# Non-CpG (gene bodies): reads of CA (or CH) summed per gene body and sample, tested the same way without smoothing:
# genes whose gene-body mCA differs between the groups (FDR < gene_ch_fdr, |difference| >= gene_ch_delta).
# Each DMR is annotated with the genes it overlaps (promoter or body) and the nearest gene.
# Outputs: dmrs.csv, dmls_significant.csv.gz, genes_ch_test.csv, figures/dmr_summary.png, figures/dmr_<n>.png,
#          figures/genes_ch_volcano.png, differential_summary.json
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
suppressPackageStartupMessages({ library(ggplot2); library(DSS); library(bsseq) })
STEP <- "W08_differential"
S <- step_start(STEP, "WGBS step W08: differential methylation (DSS).")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (!isTRUE(params$do_differential)) {
  write_json_file(list(ran = FALSE, reason = "two groups with at least 2 samples each are needed (control and case)"), file.path(out, "differential_summary.json"))
  log_info("W08 skipped: no comparison"); quit(save = "no")
}
set.seed(as.integer(params$seed))
fig <- step_dir(out, "figures")
samples <- read_samples(run_dir)
ctl <- params$control; cs <- params$case
use <- samples[samples$group %in% c(ctl, cs), ]
g1 <- use$sample_id[use$group == cs]; g2 <- use$sample_id[use$group == ctl]
w5 <- file.path(run_dir, "W05_levels_qc")
genes <- if (file.exists(file.path(w5, "genes.csv"))) data.table::fread(file.path(w5, "genes.csv")) else NULL

# ---- CpG sites -> BSseq -------------------------------------------------------------------
cg <- data.table::rbindlist(lapply(use$sample_id, function(s) { d <- readRDS(file.path(w5, "cg", paste0(s, ".rds"))); d$sample_id <- s; d }))
M <- data.table::dcast(cg, chr + pos ~ sample_id, value.var = "mc", fill = 0)
Cv <- data.table::dcast(cg, chr + pos ~ sample_id, value.var = "cov", fill = 0)
rm(cg); invisible(gc())
covm <- as.matrix(Cv[, use$sample_id, with = FALSE])
# a site must be covered in at least half the samples of each group
keep <- rowSums(covm[, g1, drop = FALSE] > 0) >= ceiling(length(g1) / 2) & rowSums(covm[, g2, drop = FALSE] > 0) >= ceiling(length(g2) / 2)
M <- M[keep]; Cv <- Cv[keep]
data.table::setorder(M, chr, pos); data.table::setorder(Cv, chr, pos)
log_info(sprintf("%s CpG sites covered in at least half the samples of each group", format(nrow(M), big.mark = ",")))
bs <- BSseq(chr = M$chr, pos = M$pos, M = as.matrix(M[, use$sample_id, with = FALSE]), Cov = as.matrix(Cv[, use$sample_id, with = FALSE]),
            sampleNames = use$sample_id)
invisible(utils::capture.output(dml <- DMLtest(bs, group1 = g1, group2 = g2, smoothing = isTRUE(params$dml_smoothing),
                                               smoothing.span = as.numeric(params$smoothing_span))))   # (no progress bars in the log)
dmls <- callDML(dml, delta = as.numeric(params$dmr_delta), p.threshold = 0.001)
dmrs <- callDMR(dml, delta = as.numeric(params$dmr_delta), p.threshold = as.numeric(params$dmr_p_threshold), minlen = as.integer(params$dmr_min_length),
                minCG = as.integer(params$dmr_min_cpg), dis.merge = as.integer(params$dmr_merge_distance), pct.sig = 0.5)
dmrs <- if (is.null(dmrs) || !NROW(dmrs)) data.frame(chr = character(0), start = integer(0), end = integer(0), length = integer(0), nCG = integer(0),
                                                     meanMethy1 = numeric(0), meanMethy2 = numeric(0), diff.Methy = numeric(0), areaStat = numeric(0)) else as.data.frame(dmrs)
names(dmrs)[names(dmrs) == "meanMethy1"] <- paste0("mean_", cs); names(dmrs)[names(dmrs) == "meanMethy2"] <- paste0("mean_", ctl)
names(dmrs)[names(dmrs) == "diff.Methy"] <- "difference"
dmrs$direction <- ifelse(dmrs$difference > 0, paste("higher in", cs), paste("lower in", cs))
# genes
if (!is.null(genes) && nrow(dmrs)) {
  gr_d <- GenomicRanges::GRanges(dmrs$chr, IRanges::IRanges(dmrs$start, dmrs$end))
  gr_g <- GenomicRanges::GRanges(genes$chr, IRanges::IRanges(genes$start, genes$end))
  tss <- ifelse(genes$strand == "+", genes$start, genes$end)
  gr_p <- GenomicRanges::GRanges(genes$chr, IRanges::IRanges(pmax(1, tss - params$promoter_bp), tss + params$promoter_bp))
  lab <- function(gr) { h <- GenomicRanges::findOverlaps(gr_d, gr); out <- rep("", length(gr_d))
    if (length(h)) { t <- tapply(genes$gene_name[S4Vectors::subjectHits(h)], S4Vectors::queryHits(h), function(z) paste(unique(z), collapse = ";")); out[as.integer(names(t))] <- t }
    out }
  dmrs$promoter_of <- lab(gr_p); dmrs$in_gene_body <- lab(gr_g)
  nr <- GenomicRanges::distanceToNearest(gr_d, gr_g)
  dmrs$nearest_gene <- ""; dmrs$distance_to_gene <- NA_integer_
  dmrs$nearest_gene[S4Vectors::queryHits(nr)] <- genes$gene_name[S4Vectors::subjectHits(nr)]
  dmrs$distance_to_gene[S4Vectors::queryHits(nr)] <- S4Vectors::mcols(nr)$distance
}
dmrs <- dmrs[order(-abs(dmrs$areaStat)), , drop = FALSE]
write_table(dmrs, file.path(out, "dmrs.csv"))
data.table::fwrite(as.data.frame(dmls), file.path(out, "dmls_significant.csv.gz"))
log_info(sprintf("%d DMRs (%d higher in %s, %d lower); %d single CpGs (DMLs)", nrow(dmrs), sum(dmrs$difference > 0), cs, sum(dmrs$difference < 0), NROW(dmls)))

grp_cols <- group_palette(unique(samples$group), params)
if (nrow(dmrs)) {
  dd <- data.frame(direction = dmrs$direction, difference = 100 * dmrs$difference, length = dmrs$length)
  p <- ggplot(dd, aes(difference, fill = direction)) + geom_histogram(bins = 40) + scale_fill_manual(values = setNames(c("#D55E00", "#0072B2"), c(paste("higher in", cs), paste("lower in", cs))), name = NULL) +
    labs(x = sprintf("Difference in mCG (%s minus %s, percentage points)", cs, ctl), y = "DMRs", title = sprintf("%d differentially methylated regions", nrow(dmrs)),
         subtitle = sprintf("%d higher and %d lower in %s; median length %d bp", sum(dmrs$difference > 0), sum(dmrs$difference < 0), cs, as.integer(median(dmrs$length)))) + theme_codebank(11)
  save_plot(p, file.path(fig, "dmr_summary.png"), 7, 4.2, data = dd)
  # the strongest DMRs, CpG by CpG with 1 kb either side
  lev <- getCoverage(bs, type = "M") / pmax(getCoverage(bs, type = "Cov"), 1)
  lev[getCoverage(bs, type = "Cov") == 0] <- NA
  for (k in seq_len(min(as.integer(params$n_top_dmrs), nrow(dmrs)))) {
    r <- dmrs[k, ]
    sel <- which(as.character(seqnames(bs)) == r$chr & start(bs) >= r$start - 1000 & start(bs) <= r$end + 1000)
    if (length(sel) < 3) next
    d <- data.table::rbindlist(lapply(use$sample_id, function(s) data.table::data.table(pos = start(bs)[sel], level = lev[sel, s], sample_id = s,
                                                                                    group = use$group[use$sample_id == s])))
    lab <- if (!is.null(r$nearest_gene) && nzchar(r$nearest_gene)) paste0(" near ", r$nearest_gene) else ""
    p <- ggplot(d[!is.na(d$level)], aes(pos, 100 * level, colour = group)) +
      annotate("rect", xmin = r$start, xmax = r$end, ymin = -Inf, ymax = Inf, fill = "grey92") +
      geom_point(size = 1, alpha = 0.6) + geom_smooth(aes(group = group), method = "loess", span = 0.5, se = FALSE, linewidth = 0.9, formula = y ~ x) +
      scale_colour_manual(values = grp_cols, name = NULL) + coord_cartesian(ylim = c(0, 100)) +
      labs(x = sprintf("%s position (bp)", r$chr), y = "mCG (%)", title = sprintf("DMR %d: %s:%s-%s%s", k, r$chr, format(r$start, big.mark = ","), format(r$end, big.mark = ","), lab),
           subtitle = sprintf("%d CpGs, %d bp; difference %+.0f percentage points (shaded: the DMR)", r$nCG, r$length, 100 * r$difference)) + theme_codebank(10)
    save_plot(p, file.path(fig, sprintf("dmr_%02d.png", k)), 7, 3.8, data = d)
  }
}

# ---- gene-body non-CpG methylation ----------------------------------------------------------------
gch <- data.frame()
ctxg <- params$gene_ch_context %||% "CA"
if (isTRUE(params$gene_ch_test) && !is.null(genes)) {
  reg <- data.table::rbindlist(lapply(use$sample_id, function(s) { p <- file.path(w5, "regions", paste0(s, ".csv.gz"))
    if (!file.exists(p)) return(NULL); d <- data.table::fread(p); d$sample_id <- s; d }))
  if (nrow(reg) && !ctxg %in% reg$group && "CH" %in% reg$group) ctxg <- "CH"
  b <- if (ctxg == "CH") reg[startsWith(reg$region, "body:") & reg$group %in% c("CA", "CT", "CC", "CH")] else reg[startsWith(reg$region, "body:") & reg$group == ctxg]
  b <- b[, .(mc = sum(mc), cov = sum(cov)), by = .(region, sample_id)]
  if (nrow(b)) {
    b$gene_id <- sub("^body:", "", b$region)
    Mg <- data.table::dcast(b, gene_id ~ sample_id, value.var = "mc", fill = 0)
    Cg <- data.table::dcast(b, gene_id ~ sample_id, value.var = "cov", fill = 0)
    okg <- apply(as.matrix(Cg[, use$sample_id, with = FALSE]), 1, min) >= as.numeric(params$gene_ch_min_coverage)
    Mg <- Mg[okg]; Cg <- Cg[okg]
    gi <- genes[match(Mg$gene_id, genes$gene_id)]
    if (nrow(Mg) >= 60) {   # DSS's progress bar fails below ~50 sites
      # each gene as one "site" (its midpoint) so DSS's beta-binomial test can be used without smoothing
      mid <- as.integer((gi$start + gi$end) / 2)
      gpos <- mid + ave(seq_along(mid), gi$chr, mid, FUN = seq_along) - 1L      # unique positions
      bsg <- BSseq(chr = gi$chr, pos = gpos, M = as.matrix(Mg[, use$sample_id, with = FALSE]),
                   Cov = as.matrix(Cg[, use$sample_id, with = FALSE]), sampleNames = use$sample_id)
      invisible(utils::capture.output(t <- DMLtest(bsg, group1 = g1, group2 = g2, smoothing = FALSE)))
      t <- as.data.frame(t)
      key <- paste(gi$chr, gpos)
      t <- t[match(key, paste(t$chr, t$pos)), ]
      gch <- data.frame(gene_id = gi$gene_id, gene_name = gi$gene_name, chr = gi$chr, start = gi$start, end = gi$end,
                        length_kb = round((gi$end - gi$start + 1) / 1000, 1), mean_case = t$mu1, mean_control = t$mu2, difference = t$diff,
                        p = t$pval, fdr = t$fdr)
      names(gch)[names(gch) == "mean_case"] <- paste0("m", ctxg, "_", cs); names(gch)[names(gch) == "mean_control"] <- paste0("m", ctxg, "_", ctl)
      gch$significant <- !is.na(gch$fdr) & gch$fdr < as.numeric(params$gene_ch_fdr) & abs(gch$difference) >= as.numeric(params$gene_ch_delta)
      gch <- gch[order(gch$p), ]
      p <- ggplot(gch, aes(100 * difference, -log10(pmax(p, 1e-300)), colour = significant)) + geom_point(size = 1.2, alpha = 0.7) +
        scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = "#D55E00"), labels = c("not significant", "significant"), name = NULL) +
        geom_text(data = head(gch[gch$significant, ], 10), aes(label = gene_name), size = 2.9, vjust = -0.7, show.legend = FALSE, check_overlap = TRUE) +
        labs(x = sprintf("Difference in gene-body m%s (%s minus %s, percentage points)", ctxg, cs, ctl), y = expression(-log[10]~italic(P)),
             title = sprintf("Gene-body m%s: %d of %d genes differ", ctxg, sum(gch$significant), nrow(gch)),
             subtitle = sprintf("FDR < %s and |difference| >= %s points", params$gene_ch_fdr, 100 * as.numeric(params$gene_ch_delta))) + theme_codebank(11)
      save_plot(p, file.path(fig, "genes_ch_volcano.png"), 7, 4.8)
    }
  }
}
write_table(gch, file.path(out, "genes_ch_test.csv"))
write_json_file(list(ran = TRUE, comparison = sprintf("%s vs %s", cs, ctl), case = cs, control = ctl, n_case = length(g1), n_control = length(g2),
                     cpg_sites_tested = nrow(M), n_dmrs = nrow(dmrs), n_dmrs_hyper = sum(dmrs$difference > 0), n_dmrs_hypo = sum(dmrs$difference < 0),
                     n_dmls = NROW(dmls), rule = sprintf("DSS callDMR: p < %s, |difference| >= %s, >= %s CpGs, >= %s bp", params$dmr_p_threshold, params$dmr_delta, params$dmr_min_cpg, params$dmr_min_length),
                     gene_ch_context = ctxg, n_genes_ch_tested = nrow(gch), n_genes_ch = if (nrow(gch)) sum(gch$significant) else 0,
                     n_genes_ch_higher = if (nrow(gch)) sum(gch$significant & gch$difference > 0) else 0,
                     top_dmrs = head(lapply(seq_len(nrow(dmrs)), function(i) list(region = sprintf("%s:%d-%d", dmrs$chr[i], dmrs$start[i], dmrs$end[i]),
                                                                                   difference = round(dmrs$difference[i], 3), gene = dmrs$nearest_gene[i] %||% "")), 10),
                     top_genes_ch = if (!nrow(gch)) list() else head(lapply(which(gch$significant), function(i) list(gene = gch$gene_name[i], difference = round(gch$difference[i], 4), fdr = signif(gch$fdr[i], 3))), 10)),
                file.path(out, "differential_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("control", "case", "dml_smoothing", "smoothing_span", "dmr_delta", "dmr_p_threshold", "dmr_min_length",
                                                         "dmr_min_cpg", "dmr_merge_distance", "gene_ch_test", "gene_ch_context", "gene_ch_min_coverage", "gene_ch_fdr", "gene_ch_delta")],
                      packages = c("DSS", "bsseq", "ggplot2"), outputs = list.files(out, full.names = TRUE, recursive = TRUE))
log_info("W08 finished")
