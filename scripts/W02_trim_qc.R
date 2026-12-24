#!/usr/bin/env Rscript
# =============================================================================
# W02_trim_qc.R  --  adapter and quality trimming (Trim Galore), FASTQ input only
# =============================================================================
# Trim Galore removes adapters and low-quality read ends; for bisulfite reads it keeps the C->T information intact.
# clip_r1 / clip_r2 cut extra bases at the 5' ends when the M-bias plot (W04) shows a library-specific bias.
# Outputs: trimmed/<sample>_*.fq.gz, trimming_summary.csv (reads in, reads kept, % kept), trimmed.csv (paths for W03)
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
STEP <- "W02_trim_qc"
S <- step_start(STEP, "WGBS step W02: trimming.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (params$input_kind != "fastq") { write_json_file(list(ran = FALSE, reason = "the samples start from methylation calls"), file.path(out, "trim_summary.json")); log_info("W02 skipped: calls input"); quit(save = "no") }
samples <- read_samples(run_dir)
tdir <- step_dir(out, "trimmed")
rows <- list(); paths <- list()
for (i in seq_len(nrow(samples))) {
  s <- samples$sample_id[i]
  fq <- c(samples$fastq_1[i], if (isTRUE(params$paired_end)) samples$fastq_2[i])
  if (!isTRUE(params$trim)) { paths[[s]] <- list(sample_id = s, fq1 = fq[1], fq2 = fq[2] %||% NA); next }
  args <- c("--quality", params$trim_quality, "--length", params$min_read_length, "--gzip", "--basename", s, "-o", tdir,
            if (params$clip_r1 > 0) c("--clip_R1", params$clip_r1), if (isTRUE(params$paired_end) && params$clip_r2 > 0) c("--clip_R2", params$clip_r2),
            if (isTRUE(params$paired_end)) "--paired", fq)
  log_info("trimming ", s)
  code <- system2("trim_galore", args, stdout = file.path(tdir, paste0(s, "_trim.log")), stderr = file.path(tdir, paste0(s, "_trim.log")))
  if (code != 0) fail("Trim Galore failed for ", s, ": see ", file.path(tdir, paste0(s, "_trim.log")))
  out_fq <- if (isTRUE(params$paired_end)) file.path(tdir, paste0(s, c("_val_1.fq.gz", "_val_2.fq.gz"))) else file.path(tdir, paste0(s, "_trimmed.fq.gz"))
  paths[[s]] <- list(sample_id = s, fq1 = out_fq[1], fq2 = if (isTRUE(params$paired_end)) out_fq[2] else NA)
  rep <- list.files(tdir, pattern = paste0("^", basename(fq[1]), "_trimming_report.txt$"), full.names = TRUE)
  txt <- if (length(rep)) readLines(rep[1], warn = FALSE) else character(0)
  num <- function(pat) { l <- grep(pat, txt, value = TRUE); if (length(l)) as.numeric(gsub(",", "", sub(".*?:\\s*([0-9,]+).*", "\\1", l[1]))) else NA }
  tot <- num("Total reads processed"); short <- NA
  pe_log <- readLines(file.path(tdir, paste0(s, "_trim.log")), warn = FALSE)
  rm_line <- grep("removed because at least one read was shorter|Sequences removed because they became shorter", c(txt, pe_log), value = TRUE)
  if (length(rm_line)) short <- as.numeric(gsub(",", "", sub(".*:\\s*([0-9,]+).*", "\\1", rm_line[1])))
  rows[[s]] <- data.frame(sample_id = s, reads_in = tot, reads_removed_short = short, pct_kept = round(100 * (1 - short / tot), 2))
}
write_table(do.call(rbind, lapply(paths, as.data.frame)), file.path(out, "trimmed.csv"))
summ <- if (length(rows)) do.call(rbind, rows) else data.frame()
write_table(summ, file.path(out, "trimming_summary.csv"))
write_json_file(list(ran = TRUE, trimmed = isTRUE(params$trim), samples = nrow(samples)), file.path(out, "trim_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("trim", "trim_quality", "min_read_length", "clip_r1", "clip_r2")],
                      tools = list(trim_galore = tool_version("trim_galore")), outputs = list.files(out, full.names = TRUE))
log_info("W02 finished")
