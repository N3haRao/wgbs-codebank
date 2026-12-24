#!/usr/bin/env Rscript
# =============================================================================
# W04_call_methylation.R  --  methylation calls in every context (Bismark methylation extractor), FASTQ input only
# =============================================================================
# For every cytosine of the genome: reads showing it methylated and unmethylated, in every context (--CX), with the
# trinucleotide context (CAG, CGT, ...), so non-CpG methylation (mCA) can be measured. Overlapping read pairs are
# counted once. The M-bias table (methylation by position in the read) shows whether read ends need clipping (W02).
# Outputs: calls/<sample>.CX_report.txt.gz, calls.csv (paths for W05), mbias.csv, figures/mbias.png
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
suppressPackageStartupMessages(library(ggplot2))
STEP <- "W04_call_methylation"
S <- step_start(STEP, "WGBS step W04: methylation calls.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (params$input_kind != "fastq") { write_json_file(list(ran = FALSE, reason = "the samples start from methylation calls"), file.path(out, "calls_summary.json")); log_info("W04 skipped: calls input"); quit(save = "no") }
bams <- read_table_file(file.path(run_dir, "W03_align", "bams.csv"))
idx <- read_json_file(file.path(run_dir, "W03_align", "alignment_summary.json"))$genome
cdir <- step_dir(out, "calls"); fig <- step_dir(out, "figures")
calls <- list(); mb <- list()
for (i in seq_len(nrow(bams))) {
  s <- as.character(bams$sample_id[i])
  log_info("extracting methylation calls for ", s)
  code <- system2("bismark_methylation_extractor", c(if (isTRUE(params$paired_end)) c("-p", "--no_overlap") else "-s", "--comprehensive", "--gzip",
                                                     "--cytosine_report", "--CX", "--genome_folder", idx, "-o", cdir, bams$bam[i]),
                  stdout = file.path(cdir, paste0(s, "_extractor.log")), stderr = file.path(cdir, paste0(s, "_extractor.log")))
  if (code != 0) fail("bismark_methylation_extractor failed for ", s, ": see ", file.path(cdir, paste0(s, "_extractor.log")))
  cx <- list.files(cdir, pattern = paste0("^", s, ".*CX_report\\.txt(\\.gz)?$"), full.names = TRUE)
  if (!length(cx)) fail("No cytosine report for ", s)
  if (!grepl("\\.gz$", cx[1])) { system2("gzip", c("-f", cx[1])); cx[1] <- paste0(cx[1], ".gz") }
  calls[[s]] <- data.frame(sample_id = s, calls = cx[1])
  # M-bias: methylation by position in the read, per context and read
  mbf <- list.files(cdir, pattern = paste0("^", s, ".*M-bias\\.txt$"), full.names = TRUE)
  if (length(mbf)) {
    txt <- readLines(mbf[1], warn = FALSE); ctx <- NA; rd <- NA
    for (l in txt) {
      if (grepl("context", l) && grepl("^C", l)) { ctx <- sub(" context.*", "", l); rd <- if (grepl("R2", l)) "read 2" else "read 1"; next }
      f <- strsplit(l, "\t")[[1]]
      if (length(f) >= 5 && grepl("^[0-9]+$", f[1])) mb[[length(mb) + 1]] <- data.frame(sample_id = s, context = ctx, read = rd, position = as.integer(f[1]), pct_methylated = as.numeric(f[4]), coverage = as.numeric(f[5]))
    }
  }
}
write_table(do.call(rbind, calls), file.path(out, "calls.csv"))
if (length(mb)) {
  mb <- do.call(rbind, mb); write_table(mb, file.path(out, "mbias.csv"))
  p <- ggplot(mb[mb$coverage > 0, ], aes(position, pct_methylated, colour = sample_id)) + geom_line() + facet_grid(context ~ read, scales = "free_y") +
    labs(x = "Position in read (bp)", y = "% methylated", colour = NULL, title = "M-bias: methylation along the read",
         subtitle = "Flat lines are good; a rise or dip at the ends means those bases should be clipped (clip_r1 / clip_r2)") + theme_codebank(10)
  save_plot(p, file.path(fig, "mbias.png"), 8, 6, data = mb)
}
write_json_file(list(ran = TRUE, samples = nrow(bams)), file.path(out, "calls_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("paired_end")], packages = "ggplot2",
                      tools = list(bismark_methylation_extractor = tool_version("bismark_methylation_extractor")), outputs = list.files(out, full.names = TRUE))
log_info("W04 finished")
