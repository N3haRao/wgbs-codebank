#!/usr/bin/env Rscript
# =============================================================================
# W06_regions_profiles.R  --  methylation across genes: profiles (line plots), gene bodies, promoters
# =============================================================================
# From the region sums of W05 (every cytosine's reads added to the regions it falls in):
#   * profiles: methylation level along a meta-gene (flank_bp upstream, the gene body scaled to body_bins, flank_bp
#     downstream; on each gene's own strand), per sample and per group, for CG and for CA (or CH): the classic
#     line plots (mCG dips at the TSS, rises over gene bodies; mCA accumulates over neuronal gene bodies)
#   * gene table: gene-body mCG and mCA, promoter mCG, per sample, with group means
#   * the distribution of gene-body levels per group
# Level of a region = methylated reads / all reads over its cytosines (summed over all genes for profiles).
# Outputs: profiles.csv, genes_levels.csv, figures/profile_CG.png, figures/profile_CA.png, figures/gene_body_levels.png
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
suppressPackageStartupMessages(library(ggplot2))
STEP <- "W06_regions_profiles"
S <- step_start(STEP, "WGBS step W06: profiles across genes.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
w5 <- file.path(run_dir, "W05_levels_qc")
if (!isTRUE(params$has_gtf) || !file.exists(file.path(w5, "genes.csv"))) {
  write_json_file(list(ran = FALSE, reason = "no gene annotation (gtf_file)"), file.path(out, "profiles_summary.json"))
  log_info("W06 skipped: no GTF"); quit(save = "no")
}
fig <- step_dir(out, "figures")
samples <- read_samples(run_dir)
genes <- read_table_file(file.path(w5, "genes.csv"))
reg <- data.table::rbindlist(lapply(samples$sample_id, function(s) {
  p <- file.path(w5, "regions", paste0(s, ".csv.gz"))
  if (!file.exists(p)) return(NULL)
  d <- data.table::fread(p); d$sample_id <- s; d
}))
reg$group_s <- samples$group[match(reg$sample_id, samples$sample_id)]
ch_groups <- intersect(c("CA", "CT", "CC", "CH"), unique(reg$group))
ch_main <- if ("CA" %in% ch_groups) "CA" else if ("CH" %in% ch_groups) "CH" else NA
grp_cols <- group_palette(unique(samples$group), params)
fb <- as.integer(params$flank_bins); bb <- as.integer(params$body_bins)

# ---- profiles ----------------------------------------------------------------------------
bins <- reg[startsWith(reg$region, "bin:")]
bins$bin <- as.integer(sub(".*:", "", bins$region))
prof <- bins[, .(mc = sum(mc), cov = sum(cov)), by = .(sample_id, group_s, group, bin)]
prof$level <- prof$mc / prof$cov
write_table(prof, file.path(out, "profiles.csv"))
breaks <- c(0.5, fb + 0.5, fb + bb + 0.5, 2 * fb + bb + 0.5)
labs <- c(sprintf("-%g kb", params$flank_bp / 1000), "TSS", "TES", sprintf("+%g kb", params$flank_bp / 1000))
draw <- function(ctx, title, sub) {
  d <- prof[prof$group == ctx]
  if (!nrow(d)) return(NULL)
  gm <- d[, .(level = mean(level)), by = .(group_s, bin)]
  p <- ggplot(d, aes(bin, 100 * level)) +
    annotate("rect", xmin = fb + 0.5, xmax = fb + bb + 0.5, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_line(aes(group = sample_id, colour = group_s), alpha = 0.35, linewidth = 0.5) +
    geom_line(data = gm, aes(colour = group_s), linewidth = 1.2) +
    scale_colour_manual(values = grp_cols, name = NULL) + scale_x_continuous(breaks = breaks, labels = labs) +
    labs(x = NULL, y = sprintf("m%s (%%)", ctx), title = title, subtitle = sub) + theme_codebank(11)
  save_plot(p, file.path(fig, paste0("profile_", ctx, ".png")), 7, 4.4, data = d)
  p
}
draw("CG", "CpG methylation across genes", sprintf("%d genes; thin lines: samples, thick: group means. Shaded: gene body (scaled).", nrow(genes)))
if (!is.na(ch_main)) draw(ch_main, sprintf("Non-CpG (m%s) methylation across genes", ch_main),
                          "Thin lines: samples, thick: group means. Shaded: gene body (scaled).")

# ---- genes ---------------------------------------------------------------------------------
lv <- function(prefix, ctx) {
  d <- reg[startsWith(reg$region, prefix) & reg$group == ctx]
  d$gene_id <- sub(paste0("^", prefix), "", d$region)
  w <- data.table::dcast(d, gene_id ~ sample_id, value.var = "mc", fun.aggregate = sum, fill = 0)
  v <- data.table::dcast(d, gene_id ~ sample_id, value.var = "cov", fun.aggregate = sum, fill = 0)
  m <- as.matrix(w[, -1]) / pmax(as.matrix(v[, -1]), 1)
  m[as.matrix(v[, -1]) == 0] <- NA
  list(level = data.table::data.table(gene_id = w$gene_id, m), cov = data.table::data.table(gene_id = v$gene_id, as.matrix(v[, -1])))
}
gl <- genes[, c("gene_id", "gene_name", "chr", "start", "end", "strand")]
gl$length_kb <- round((gl$end - gl$start + 1) / 1000, 1)
add <- function(tab, lab) {
  l <- tab$level; names(l)[-1] <- paste0(lab, ":", names(l)[-1])
  merge(gl, l, by = "gene_id", all.x = TRUE)
}
parts <- list(body_CG = lv("body:", "CG"), prom_CG = lv("prom:", "CG"))
if (!is.na(ch_main)) parts[[paste0("body_", ch_main)]] <- lv("body:", ch_main)
for (k in names(parts)) {
  l <- parts[[k]]$level
  for (g in unique(samples$group)) {
    ids <- intersect(samples$sample_id[samples$group == g], names(l))
    if (!length(ids)) next
    gl[[paste0(k, "_mean_", g)]] <- rowMeans(as.matrix(l[match(gl$gene_id, l$gene_id), ids, with = FALSE]), na.rm = TRUE)
  }
}
write_table(gl, file.path(out, "genes_levels.csv"))
for (k in names(parts)) data.table::fwrite(parts[[k]]$level, file.path(out, paste0("genes_", k, "_by_sample.csv")))
long <- data.table::rbindlist(lapply(names(parts)[names(parts) != "prom_CG"], function(k) {
  l <- parts[[k]]$level
  data.table::rbindlist(lapply(setdiff(names(l), "gene_id"), function(s) data.table::data.table(feature = sub("body_", "gene body m", k), sample_id = s,
    group = samples$group[match(s, samples$sample_id)], level = 100 * l[[s]])))
}))
p <- ggplot(long[!is.na(long$level)], aes(sample_id, level, fill = group)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
  facet_wrap(~feature, scales = "free_y") + scale_fill_manual(values = grp_cols, name = NULL) +
  labs(x = NULL, y = "Methylation (%)", title = "Gene-body methylation per sample", subtitle = "Each box: all genes of one sample") +
  theme_codebank(10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
save_plot(p, file.path(fig, "gene_body_levels.png"), 8, 4.4)
summ <- list(ran = TRUE, genes = nrow(genes), non_cpg_context = ch_main,
             profile_means = lapply(split(prof, prof$group), function(d) lapply(split(d, d$group_s), function(x) round(mean(x$level), 5))))
write_json_file(summ, file.path(out, "profiles_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("flank_bp", "flank_bins", "body_bins", "promoter_bp")], packages = "ggplot2",
                      outputs = list.files(out, full.names = TRUE, recursive = TRUE))
log_info("W06 finished")
