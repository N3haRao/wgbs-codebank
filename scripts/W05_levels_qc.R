#!/usr/bin/env Rscript
# =============================================================================
# W05_levels_qc.R  --  methylation levels in every context, coverage and conversion, per sample
# =============================================================================
# One pass over each sample's calls (R/calls.R):
#   * global methylation level per context = methylated reads / all reads over those cytosines (weighted mean):
#     mCG, and non-CpG split by the next base: mCA (CAA, CAC, CAG, CAT; high in neurons), mCT, mCC
#     (with only CG / CHG / CHH labels and no genome: mCHG and mCHH instead); and every trinucleotide context
#   * bisulfite conversion from the unmethylated lambda spike-in (a contig named L / lambda), if sequenced
#   * CpG coverage: CpGs covered, mean reads per CpG, share with at least min_coverage_site reads
#   * the CpG sites (strands merged) and region sums (genes, promoters, profile bins) for the next steps
# Outputs: samples_qc.csv, context_levels.csv (every trinucleotide), cg/<sample>.rds, regions/<sample>.csv.gz,
#          genes.csv (when a GTF is given), figures/global_levels.png, figures/trinucleotide_levels.png,
#          figures/cpg_coverage.png, levels_summary.json
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "R", "calls.R"))
suppressPackageStartupMessages(library(ggplot2))
STEP <- "W05_levels_qc"
S <- step_start(STEP, "WGBS step W05: levels, coverage and conversion.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
fig <- step_dir(out, "figures"); cgdir <- step_dir(out, "cg"); rgdir <- step_dir(out, "regions")
samples <- read_samples(run_dir)
calls <- if (params$input_kind == "fastq") read_table_file(file.path(run_dir, "W04_call_methylation", "calls.csv")) else samples[, c("sample_id", "calls")]
calls$sample_id <- as.character(calls$sample_id)
fasta <- resolve_path(params$genome_fasta)
genome <- if (!is.null(fasta) && file.exists(fasta)) GenomeCache(fasta) else NULL   # for chromosome names only; workers load their own
chroms <- as_list_param(params$chromosomes)
genes <- NULL; regions <- NULL
gtf <- resolve_path(params$gtf_file)
if (isTRUE(params$has_gtf)) {
  genes <- genes_from_gtf(gtf, as_list_param(params$gene_biotypes), as.integer(params$min_gene_length))
  if (length(chroms)) genes <- genes[genes$chr %in% chroms]
  regions <- build_regions(genes, as.integer(params$flank_bp), as.integer(params$flank_bins), as.integer(params$body_bins), as.integer(params$promoter_bp))
  write_table(genes, file.path(out, "genes.csv"))
  log_info(sprintf("%d genes (%s, >= %d bp): %d regions (gene bodies, promoters, profile bins)", nrow(genes),
                   paste(as_list_param(params$gene_biotypes), collapse = ", "), params$min_gene_length, nrow(regions)))
}
ref_names <- unique(c(if (!is.null(genes)) genes$chr, if (!is.null(genome)) genome$index_short))

# each sample is read once (in parallel: threads), its CpG sites and region sums saved, its levels returned
read_one <- function(i) {
  s <- calls$sample_id[i]
  fmt <- (params$formats %||% list())[[s]] %||% params$calls_format
  log_info("reading ", s, " (", basename(calls$calls[i]), ")")
  g <- if (!is.null(fasta) && file.exists(fasta)) GenomeCache(fasta) else NULL   # one genome cache per worker
  r <- read_sample_calls(calls$calls[i], fmt, g, regions, ref_names, chroms, as.numeric(params$chunk_lines))
  saveRDS(r$cg, file.path(cgdir, paste0(s, ".rds")))
  if (!is.null(r$regions)) data.table::fwrite(r$regions, file.path(rgdir, paste0(s, ".csv.gz")))
  ct <- r$contexts; ct$sample_id <- s
  lev <- function(sel) { k <- sel(ct$context); if (!any(k)) NA_real_ else sum(ct$mc[k]) / sum(ct$cov[k]) }
  tri <- any(nchar(ct$context) == 3 & !ct$context %in% c("CHG", "CHH"))
  cg <- r$cg
  row <- data.frame(sample_id = s, group = samples$group[match(s, samples$sample_id)], format = r$format,
                    contexts = if (tri) "trinucleotide" else "CG/CHG/CHH",
                    cpgs_covered = nrow(cg), cpg_mean_coverage = if (nrow(cg)) mean(cg$cov) else NA,
                    pct_cpgs_min_coverage = if (nrow(cg)) 100 * mean(cg$cov >= params$min_coverage_site) else NA,
                    mCG = lev(function(x) substr(x, 1, 2) == "CG"),
                    mCA = if (tri) lev(function(x) x %in% CA_CONTEXTS) else NA,
                    mCT = if (tri) lev(function(x) nchar(x) == 3 & substr(x, 1, 2) == "CT") else NA,
                    mCC = if (tri) lev(function(x) nchar(x) == 3 & substr(x, 1, 2) == "CC") else NA,
                    mCHG = lev(function(x) x == "CHG" | grepl("^C[ACT]G$", x)), mCHH = lev(function(x) x == "CHH" | grepl("^C[ACT][ACT]$", x)),
                    spike_in_reads = r$spike_in[["cov"]],
                    conversion = if (r$spike_in[["cov"]] > 0) 1 - r$spike_in[["mc"]] / r$spike_in[["cov"]] else NA)
  log_info(sprintf("  %s: mCG %.1f%%, mCA %s, %s CpGs covered", s, 100 * row$mCG, if (is.na(row$mCA)) "n/a" else sprintf("%.2f%%", 100 * row$mCA),
                   format(nrow(cg), big.mark = ",")))
  list(qc = row, ctx = ct, contexts_missing = r$contexts_missing, offset = r$offset)
}
nthreads <- max(1L, min(as.integer(params$threads %||% 1), nrow(calls)))
res <- if (nthreads > 1) parallel::mclapply(seq_len(nrow(calls)), read_one, mc.cores = nthreads, mc.preschedule = FALSE) else lapply(seq_len(nrow(calls)), read_one)
bad <- vapply(res, function(x) inherits(x, "try-error") || is.null(x$qc), logical(1))
if (any(bad)) fail("Reading failed for ", paste(calls$sample_id[bad], collapse = ", "), ": ", paste(unique(vapply(res[bad], function(x) as.character(x)[1], "")), collapse = " | "))
qc <- lapply(res, `[[`, "qc"); names(qc) <- calls$sample_id
ctx_all <- lapply(res, `[[`, "ctx")
notes <- list()
if (any(vapply(res, `[[`, TRUE, "contexts_missing"))) notes$contexts <- "Some call files have no trinucleotide context and no genome FASTA was given: mCA, mCT and mCC are not separated (mCHG / mCHH instead)."
if (any(vapply(res, function(x) x$offset > 0, TRUE))) notes$offset <- "Positions in the call files were 0-based (as in Lister lab allc files) and were shifted to 1-based."
qc <- do.call(rbind, qc)
qc$low_conversion <- !is.na(qc$conversion) & qc$conversion < as.numeric(params$min_conversion)
med <- median(qc$cpgs_covered)
qc$low_coverage <- qc$cpgs_covered < med / 3
write_table(qc, file.path(out, "samples_qc.csv"))
ctx <- data.table::rbindlist(ctx_all)
ctx$level <- ctx$mc / ctx$cov
write_table(ctx, file.path(out, "context_levels.csv"))

# ---- Figures ----------------------------------------------------------------------------
grp_cols <- group_palette(unique(samples$group), params)
tri <- any(qc$contexts == "trinucleotide")
show <- if (tri) c("mCG", "mCA", "mCT", "mCC") else c("mCG", "mCHG", "mCHH")
show <- show[vapply(show, function(k) any(!is.na(qc[[k]])), TRUE)]      # e.g. CpG-only .cov files: mCG alone
long <- data.table::rbindlist(lapply(show, function(k) data.frame(sample_id = qc$sample_id, group = qc$group, context = k, level = 100 * qc[[k]])))
long$context <- factor(long$context, levels = show)
p <- ggplot(long, aes(group, level, colour = group)) + geom_point(size = 2.6, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, colour = "grey30", linewidth = 0.3) +
  facet_wrap(~context, scales = "free_y", nrow = 1) + scale_colour_manual(values = grp_cols, guide = "none") +
  labs(x = NULL, y = "Methylation (%)", title = "Global methylation by sequence context",
       subtitle = "Each point is a sample (methylated reads / all reads over those cytosines); bar = group mean. Note the different scales.") +
  theme_codebank(11) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p, file.path(fig, "global_levels.png"), 2.4 * length(show) + 1, 4.2, data = long)
if (tri && any(nchar(ctx$context) == 3 & substr(ctx$context, 1, 2) != "CG")) {
  t3 <- ctx[nchar(ctx$context) == 3 & !grepl("N", ctx$context)]
  t3$sample_id <- factor(t3$sample_id, levels = qc$sample_id[order(qc$group, qc$sample_id)])
  t3$family <- ifelse(substr(t3$context, 1, 2) == "CG", "CG", substr(t3$context, 1, 2))
  p <- ggplot(t3[t3$family != "CG"], aes(context, sample_id, fill = 100 * level)) + geom_tile(colour = "white") +
    scale_fill_gradient(low = "#F7FBFF", high = "#08306B", name = "% methylated") + facet_grid(~family, scales = "free_x", space = "free_x") +
    labs(x = "Non-CpG context (C, then the next two bases)", y = NULL, title = "Non-CpG methylation by trinucleotide context",
         subtitle = "Neurons methylate mostly CA (especially CAC); other cell types very little") +
    theme_codebank(10) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  save_plot(p, file.path(fig, "trinucleotide_levels.png"), 9, 0.35 * nrow(qc) + 2.2, data = t3)
}
covs <- data.table::rbindlist(lapply(qc$sample_id, function(s) { cg <- readRDS(file.path(cgdir, paste0(s, ".rds")))
  data.table::data.table(sample_id = s, group = qc$group[qc$sample_id == s], cov = pmin(cg$cov, 60)) }))
p <- ggplot(covs, aes(cov, colour = sample_id)) + geom_freqpoly(binwidth = 1) + geom_vline(xintercept = params$min_coverage_site, linetype = 2) +
  labs(x = "Reads per CpG (capped at 60)", y = "CpGs", colour = NULL, title = "Coverage of CpG sites",
       subtitle = sprintf("Dashed: min_coverage_site (%s); CpGs below it are not used for PCA and DMRs", params$min_coverage_site)) + theme_codebank(10)
save_plot(p, file.path(fig, "cpg_coverage.png"), 7, 4.2)

gm <- lapply(split(qc, qc$group), function(d) lapply(setNames(show, show), function(k) round(mean(d[[k]], na.rm = TRUE), 5)))
write_json_file(list(samples = nrow(qc), contexts = if (tri) "trinucleotide" else "CG/CHG/CHH", shown = show, group_means = gm,
                     low_conversion = as.list(qc$sample_id[qc$low_conversion]), low_coverage = as.list(qc$sample_id[qc$low_coverage]),
                     genes = if (!is.null(genes)) nrow(genes) else 0, notes = notes),
                file.path(out, "levels_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("min_coverage_site", "min_conversion", "chromosomes", "gene_biotypes", "flank_bp", "flank_bins", "body_bins", "promoter_bp")],
                      packages = c("ggplot2", "GenomicRanges", "rtracklayer", "Biostrings"), outputs = list.files(out, full.names = TRUE), notes = notes)
log_info("W05 finished")
