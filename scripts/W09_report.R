#!/usr/bin/env Rscript
# =============================================================================
# W09_report.R  --  plain-language summary, methods text and an index of figures
# =============================================================================
# Outputs: report.md, methods.md, figures_index.json (every figure with its legend)
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
STEP <- "W09_report"
S <- step_start(STEP, "WGBS step W09: report.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
J <- function(step, f) read_json_file(file.path(run_dir, step, f)) %||% list()
lv <- J("W05_levels_qc", "levels_summary.json"); pr <- J("W06_regions_profiles", "profiles_summary.json")
sm <- J("W07_samples", "samples_summary.json"); df <- J("W08_differential", "differential_summary.json")
al <- if (file.exists(file.path(run_dir, "W03_align", "alignment_summary.csv"))) read_table_file(file.path(run_dir, "W03_align", "alignment_summary.csv")) else NULL
qc <- read_table_file(file.path(run_dir, "W05_levels_qc", "samples_qc.csv"))
pct <- function(x, d = 1) ifelse(is.na(x), "n/a", sprintf(paste0("%.", d, "f%%"), 100 * x))
L <- c("# WGBS analysis", "", sprintf("%d samples: %s.", nrow(qc), paste(sprintf("%d %s", as.integer(table(qc$group)), names(table(qc$group))), collapse = ", ")), "")
L <- c(L, "## Global methylation", "", "| Sample | Group | mCG | mCA | mCT | mCC | CpGs covered | Mean reads per CpG | Conversion |", "|---|---|---|---|---|---|---|---|---|",
       sprintf("| %s | %s | %s | %s | %s | %s | %s | %.1f | %s |", qc$sample_id, qc$group, pct(qc$mCG), pct(qc$mCA, 2), pct(qc$mCT, 2), pct(qc$mCC, 2),
               format(qc$cpgs_covered, big.mark = ","), qc$cpg_mean_coverage, pct(qc$conversion, 2)), "")
if (!is.null(al)) L <- c(L, "## Alignment", "", sprintf("- %s: %s reads, %.1f%% aligned%s", al$sample_id, format(al$reads, big.mark = ","), al$mapping_efficiency_pct,
                                                     ifelse(is.na(al$pct_duplicates_removed), "", sprintf(", %.1f%% duplicates removed", al$pct_duplicates_removed))), "")
flags <- c(if (length(lv$low_conversion)) paste("bisulfite conversion below", params$min_conversion, ":", paste(unlist(lv$low_conversion), collapse = ", ")),
           if (length(lv$low_coverage)) paste("far fewer CpGs covered than the others:", paste(unlist(lv$low_coverage), collapse = ", ")),
           if (length(sm$closest_to_other_group)) paste("closest to a sample of another group (check the labels):", paste(unlist(sm$closest_to_other_group), collapse = ", ")),
           NULL)
L <- c(L, "## Quality", "", if (length(flags)) paste0("- ", flags) else "- No sample was flagged.", "",
       if (length(lv$notes)) c("Notes on the inputs:", "", paste0("- ", unlist(lv$notes)), ""))
if (isTRUE(df$ran)) {
  L <- c(L, sprintf("## %s", df$comparison), "",
         sprintf("- %d differentially methylated regions (CpG): %d higher and %d lower in %s (%s).", df$n_dmrs, df$n_dmrs_hyper, df$n_dmrs_hypo, df$case, df$rule),
         if (df$n_genes_ch_tested > 0) sprintf("- Gene-body m%s: %d of %d tested genes differ (%d higher in %s).", df$gene_ch_context, df$n_genes_ch, df$n_genes_ch_tested, df$n_genes_ch_higher, df$case),
         if (NROW(df$top_dmrs)) { t <- as.data.frame(df$top_dmrs)[seq_len(min(5, NROW(df$top_dmrs))), , drop = FALSE]
           paste0("- Strongest DMRs: ", paste(sprintf("%s (%+.0f points%s)", t$region, 100 * t$difference,
                                                      ifelse(nzchar(t$gene %||% ""), paste0(", near ", t$gene), "")), collapse = "; "), ".") },
         if (NROW(df$top_genes_ch)) { t <- as.data.frame(df$top_genes_ch)[seq_len(min(8, NROW(df$top_genes_ch))), , drop = FALSE]
           paste0("- Genes with the largest gene-body m", df$gene_ch_context, " differences: ", paste(sprintf("%s (%+.1f points)", t$gene, 100 * t$difference), collapse = ", "), ".") },
         "")
}
writeLines(L, file.path(out, "report.md"))

tri <- identical(lv$contexts, "trinucleotide")
M <- c("# Methods", "",
       sprintf("Whole-genome bisulfite sequencing data were analysed with the lab's WGBS code bank (version %s).", CODE_BANK_VERSION),
       if (!is.null(al)) sprintf("Reads were trimmed with Trim Galore (Phred quality %s, minimum length %s bp), aligned to the genome with Bismark (bowtie2)%s, and methylation was called in every context with the Bismark methylation extractor (overlapping read pairs counted once).",
                                 params$trim_quality, params$min_read_length, if (isTRUE(params$deduplicate)) " with PCR duplicates removed (deduplicate_bismark)" else ""),
       sprintf("Methylation levels were computed as methylated reads over all reads at the cytosines of a context (weighted mean), for CpG and for non-CpG contexts%s; both strands of a CpG were combined.",
               if (tri) " split by the following base (mCA: CAA, CAC, CAG, CAT; mCT; mCC)" else " (CHG and CHH)"),
       if (isTRUE(pr$ran)) sprintf("Profiles across genes used %d genes (%s), with %d bins over each gene body and %d bins over %s kb on each side, oriented by strand; promoters were TSS +- %s bp.",
                                   pr$genes, paste(as_list_param(params$gene_biotypes), collapse = ", "), params$body_bins, params$flank_bins, params$flank_bp / 1000, params$promoter_bp),
       if (isTRUE(sm$ran)) sprintf("Samples were compared by PCA of the %s most variable CpGs covered by at least %s reads in every sample.", format(sm$pca_sites, big.mark = ","), params$min_coverage_site),
       if (isTRUE(df$ran)) sprintf("Differential methylation between %s and %s was tested with DSS (%s; beta-binomial model with Wald test%s). DMRs were called with p < %s, an absolute difference of at least %s, at least %s CpGs and %s bp, merging regions closer than %s bp.%s",
                                   df$case, df$control, pkg_versions("DSS")$DSS %||% "", if (isTRUE(params$dml_smoothing)) sprintf(", smoothing over %s bp", params$smoothing_span) else "",
                                   params$dmr_p_threshold, params$dmr_delta, params$dmr_min_cpg, params$dmr_min_length, params$dmr_merge_distance,
                                   if (df$n_genes_ch_tested > 0) sprintf(" Gene-body m%s was compared per gene with the same model on reads summed over each gene body (no smoothing; genes with at least %s reads per sample; FDR < %s and an absolute difference of at least %s).",
                                                                         df$gene_ch_context, params$gene_ch_min_coverage, params$gene_ch_fdr, params$gene_ch_delta) else ""))
writeLines(M[nzchar(M)], file.path(out, "methods.md"))

figs <- list.files(run_dir, pattern = "\\.png$", recursive = TRUE)
legend_of <- function(f) {
  b <- basename(f)
  if (grepl("^dmr_[0-9]", b)) return("One DMR: CpG methylation of every sample (points) and group trends (lines); shaded: the DMR.")
  switch(b, global_levels.png = "Global methylation per sample in each sequence context (methylated / all reads).",
         trinucleotide_levels.png = "Non-CpG methylation by trinucleotide context, per sample.",
         cpg_coverage.png = "Reads per CpG site, per sample.", mbias.png = "M-bias: methylation along the read.",
         profile_CG.png = "CpG methylation across genes (upstream, scaled gene body, downstream), per sample and group.",
         profile_CA.png = "Non-CpG (mCA) methylation across genes, per sample and group.", profile_CH.png = "Non-CpG methylation across genes.",
         gene_body_levels.png = "Gene-body methylation of all genes, per sample.", pca.png = "PCA of CpG methylation.",
         correlation.png = "Correlation of CpG methylation between samples.", dmr_summary.png = "DMRs by difference and direction.",
         genes_ch_volcano.png = "Gene-body non-CpG methylation, difference against significance, per gene.", "")
}
write_json_file(lapply(figs, function(f) list(file = f, legend = legend_of(f))), file.path(out, "figures_index.json"))
write_step_provenance(run_dir, STEP, S$started, list(), outputs = list.files(out, full.names = TRUE))
log_info("W09 finished")
