#!/usr/bin/env Rscript
# =============================================================================
# W07_samples.R  --  how the samples relate: PCA and correlation on CpG methylation
# =============================================================================
# CpG sites with at least min_coverage_site reads in every sample; their methylation levels (0-1); the 10,000 most
# variable sites for the PCA; Pearson correlation of all shared sites. Samples of one group should sit together; a
# sample far from its group may be mislabelled, of poor quality, or of a different cell mix.
# Outputs: cpg_matrix_info.json, pca.csv, pca_variance.csv, sample_correlation.csv, figures/pca.png, figures/correlation.png
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
suppressPackageStartupMessages(library(ggplot2))
STEP <- "W07_samples"
S <- step_start(STEP, "WGBS step W07: sample structure.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
fig <- step_dir(out, "figures")
samples <- read_samples(run_dir)
minc <- as.integer(params$min_coverage_site)
m <- NULL
for (s in samples$sample_id) {
  cg <- readRDS(file.path(run_dir, "W05_levels_qc", "cg", paste0(s, ".rds")))
  cg <- cg[cg$cov >= minc, .(chr, pos, l = mc / cov)]
  data.table::setnames(cg, "l", s)
  m <- if (is.null(m)) cg else merge(m, cg, by = c("chr", "pos"))
}
n_sites <- nrow(m)
log_info(sprintf("%s CpG sites with >= %d reads in all %d samples", format(n_sites, big.mark = ","), minc, nrow(samples)))
if (n_sites < 100) {
  write_json_file(list(ran = FALSE, reason = sprintf("only %d CpG sites are covered in every sample", n_sites)), file.path(out, "samples_summary.json"))
  log_warn("too few shared CpG sites for PCA"); quit(save = "no")
}
X <- as.matrix(m[, samples$sample_id, with = FALSE])
v <- apply(X, 1, var)
top <- order(-v)[seq_len(min(10000, nrow(X)))]
pc <- prcomp(t(X[top, , drop = FALSE]), scale. = FALSE)
ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
sc <- data.frame(sample_id = rownames(pc$x), pc$x[, 1:min(5, ncol(pc$x)), drop = FALSE])
sc$group <- samples$group[match(sc$sample_id, samples$sample_id)]
write_table(sc, file.path(out, "pca.csv"))
write_table(data.frame(pc = seq_along(ve), pct_variance = round(ve, 2)), file.path(out, "pca_variance.csv"))
grp_cols <- group_palette(unique(samples$group), params)
p <- ggplot(sc, aes(PC1, if ("PC2" %in% names(sc)) PC2 else 0, colour = group)) + geom_point(size = 3.2) +
  geom_text(aes(label = sample_id), size = 3, vjust = -1, show.legend = FALSE) + scale_colour_manual(values = grp_cols, name = NULL) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2] %||% 0), title = "Samples by CpG methylation (PCA)",
       subtitle = sprintf("The %s most variable of %s CpGs covered in every sample", format(length(top), big.mark = ","), format(n_sites, big.mark = ","))) +
  theme_codebank(11)
save_plot(p, file.path(fig, "pca.png"), 6.5, 5, data = sc)
cc <- cor(X)
write_table(data.frame(sample_id = rownames(cc), round(cc, 4), check.names = FALSE), file.path(out, "sample_correlation.csv"))
ann <- data.frame(group = samples$group, row.names = samples$sample_id)
png(file.path(fig, "correlation.png"), width = 6.5, height = 5.5, units = "in", res = 200)
pheatmap::pheatmap(cc, annotation_col = ann, annotation_colors = list(group = grp_cols), display_numbers = nrow(cc) <= 12, number_format = "%.3f",
                   main = "Correlation of CpG methylation between samples", fontsize = 9)
dev.off()
pdf(file.path(fig, "correlation.pdf"), width = 6.5, height = 5.5)
pheatmap::pheatmap(cc, annotation_col = ann, annotation_colors = list(group = grp_cols), display_numbers = nrow(cc) <= 12, number_format = "%.3f",
                   main = "Correlation of CpG methylation between samples", fontsize = 9)
dev.off()
# a sample whose nearest neighbour (by correlation) is in another group
nn <- apply(cc - diag(nrow(cc)), 1, function(r) names(which.max(r)))
odd <- names(nn)[samples$group[match(nn, samples$sample_id)] != samples$group[match(names(nn), samples$sample_id)]]
write_json_file(list(ran = TRUE, shared_cpgs = n_sites, pca_sites = length(top), pc1_pct = round(ve[1], 1), pc2_pct = round(ve[2] %||% 0, 1),
                     closest_to_other_group = as.list(odd)), file.path(out, "samples_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("min_coverage_site")], packages = c("ggplot2", "pheatmap"), outputs = list.files(out, full.names = TRUE, recursive = TRUE))
log_info("W07 finished", if (length(odd)) paste0(": closest to another group: ", paste(odd, collapse = ", ")) else "")
