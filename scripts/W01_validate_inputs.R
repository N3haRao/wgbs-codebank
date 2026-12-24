#!/usr/bin/env Rscript
# =============================================================================
# W01_validate_inputs.R  --  check the sample sheet and every input; decide what runs
# =============================================================================
# Outputs (in <run_dir>/W01_validate_inputs/):
#   validation_report.json / .md   every check (pass / warning / fail) in plain language
#   samples_validated.csv          the sample sheet with file paths resolved
#   resolved_params.yaml           input kind (fastq / calls), paired-end, groups, control and case, formats,
#                                  whether contexts come from the genome, whether differential methylation can run
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
source(file.path(REPO_ROOT, "R", "calls.R"))

STEP <- "W01_validate_inputs"
S <- step_start(STEP, "WGBS step W01: check the inputs.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
C <- make_checker(out, "WGBS input check")
check <- C$check
stop_here <- function(msg) { C$finish(); fail(msg) }

ss_path <- resolve_path(params$sample_sheet)
if (is.null(ss_path) || !file.exists(ss_path)) {
  check("sample_sheet", "fail", "No sample sheet: set sample_sheet to a table with one row per sample (sample_id, group, and fastq_1 / fastq_2 or calls).")
  stop_here("No sample sheet.")
}
ss <- read_table_file(ss_path)
names(ss) <- tolower(names(ss))
alias <- c(sample = "sample_id", id = "sample_id", condition = "group", r1 = "fastq_1", r2 = "fastq_2", fastq = "fastq_1",
           fastq1 = "fastq_1", fastq2 = "fastq_2", cx_report = "calls", allc = "calls", coverage = "calls", calls_file = "calls")
for (a in names(alias)) if (a %in% names(ss) && !alias[[a]] %in% names(ss)) names(ss)[names(ss) == a] <- alias[[a]]
if (!all(c("sample_id", "group") %in% names(ss))) {
  check("sample_sheet_columns", "fail", "The sample sheet needs the columns sample_id and group, and fastq_1 (+ fastq_2) or calls.")
  stop_here("Missing columns.")
}
ss$sample_id <- trimws(as.character(ss$sample_id)); ss$group <- trimws(as.character(ss$group))
dup <- unique(ss$sample_id[duplicated(ss$sample_id)])
if (length(dup)) { check("unique_ids", "fail", paste("Repeated sample_id:", paste(dup, collapse = ", "))); stop_here("Duplicate IDs.") }
if (any(!nzchar(ss$group) | is.na(ss$group))) { check("groups", "fail", "Every sample needs a group."); stop_here("Missing groups.") }
base <- dirname(params$original_inputs$sample_sheet %||% ss_path)
fix <- function(v) { v <- as.character(v); v[is.na(v) | trimws(v) == ""] <- NA; ifelse(is.na(v) | grepl("^/", v), v, file.path(base, v)) }
for (k in c("fastq_1", "fastq_2", "calls")) ss[[k]] <- if (k %in% names(ss)) fix(ss[[k]]) else NA_character_
has_fq <- !is.na(ss$fastq_1); has_calls <- !is.na(ss$calls)
if (all(has_fq) && !any(has_calls)) kind <- "fastq" else if (all(has_calls) && !any(has_fq)) kind <- "calls" else {
  check("input_kind", "fail", "Give every sample either FASTQ files (fastq_1, fastq_2) or a calls file, not a mix.")
  stop_here("Mixed inputs.")
}
files <- unlist(ss[, if (kind == "fastq") c("fastq_1", "fastq_2") else "calls"])
files <- files[!is.na(files)]
miss <- files[!file.exists(files)]
if (length(miss)) { check("files", "fail", sprintf("%d file(s) not found: %s.", length(miss), paste(basename(head(miss, 3)), collapse = ", "))); stop_here("Missing files.") }
check("samples", "pass", sprintf("%d samples (%s), starting from %s.", nrow(ss), paste(sprintf("%d %s", as.integer(table(ss$group)), names(table(ss$group))), collapse = ", "),
                                 if (kind == "fastq") "FASTQ files" else "methylation calls"))

fasta <- resolve_path(params$genome_fasta)
if (!is.null(fasta) && !file.exists(fasta)) { check("genome", "fail", paste("Genome FASTA not found:", params$genome_fasta)); stop_here("No genome.") }
paired <- NA; formats <- NULL; ctx_from_genome <- FALSE
if (kind == "fastq") {
  paired <- all(!is.na(ss$fastq_2))
  if (any(!is.na(ss$fastq_2)) && !paired) { check("paired", "fail", "Some samples have fastq_2 and some do not: all paired-end or all single-end."); stop_here("Mixed layout.") }
  idx <- resolve_path(params$bismark_index)
  if (is.null(fasta) && (is.null(idx) || !dir.exists(idx))) { check("genome", "fail", "Aligning FASTQ files needs genome_fasta (or a prepared bismark_index)."); stop_here("No genome.") }
  for (tool in c("bismark", "bowtie2", "samtools", if (isTRUE(params$trim)) "trim_galore")) {
    if (!nzchar(Sys.which(tool))) { check("tools", "fail", sprintf("%s is not installed: run install/install_wgbs.sh.", tool)); stop_here("Missing tool.") }
  }
  check("fastq", "pass", sprintf("%s FASTQ files; Bismark, bowtie2 and samtools found.", if (paired) "Paired-end" else "Single-end"))
} else {
  formats <- vapply(ss$calls, function(p) if (identical(params$calls_format, "auto")) detect_format(p) else params$calls_format, "")
  if (any(is.na(formats))) { check("calls_format", "fail", sprintf("Cannot tell the format of %s: set calls_format (bismark_cx, bismark_cov or allc).", paste(basename(ss$calls[is.na(formats)]), collapse = ", "))); stop_here("Unknown format.") }
  check("calls_format", "pass", paste("Call files:", paste(unique(formats), collapse = ", ")))
  if (any(formats == "bismark_cov") && is.null(fasta)) check("contexts", "warning", "Bismark .cov files have no strand or context: without genome_fasta only CpG methylation can be read reliably.")
  ctx_from_genome <- !is.null(fasta)
}
gtf <- resolve_path(params$gtf_file)
if (!is.null(gtf) && file.exists(gtf)) {
  check("gtf", "pass", "Gene annotation given: profiles across genes, promoter and gene-body levels, gene-level mCA and the genes near each DMR.")
} else if (!is_blank(params$gtf_file)) {
  check("gtf", "fail", paste("GTF not found:", params$gtf_file)); stop_here("No GTF.")
} else check("gtf", "warning", "No GTF: no profiles across genes, no gene-level results; global levels, sample structure and DMRs still run.")

groups <- unique(ss$group)
ctl <- params$control; cs <- params$case
if (is.null(ctl) || is.null(cs)) {
  if (length(groups) == 2) { ctl <- ctl %||% setdiff(groups, cs)[1]; cs <- cs %||% setdiff(groups, ctl)[1]
    check("comparison", "pass", sprintf("Two groups: %s compared with %s (set control / case to swap).", cs, ctl)) }
  else check("comparison", "warning", sprintf("%d groups (%s): set control and case to compare two of them; levels and profiles are made for all.", length(groups), paste(groups, collapse = ", ")))
} else if (!all(c(ctl, cs) %in% groups)) { check("comparison", "fail", sprintf("control / case must be groups of the sheet (%s).", paste(groups, collapse = ", "))); stop_here("Bad groups.") }
n_rep <- if (!is.null(ctl) && !is.null(cs)) min(sum(ss$group == ctl), sum(ss$group == cs)) else 0
do_diff <- n_rep >= 2
if (!is.null(ctl) && !is.null(cs) && !do_diff) {
  check("replicates", "warning", sprintf("Fewer than 2 samples in %s or %s: differential methylation needs replicates and is not run.", ctl, cs))
} else if (do_diff) check("replicates", "pass", sprintf("%d vs %d samples for differential methylation.", sum(ss$group == cs), sum(ss$group == ctl)))

write_table(ss, file.path(out, "samples_validated.csv"))
write_yaml_file(list(input_kind = kind, paired_end = paired, formats = if (!is.null(formats)) as.list(setNames(formats, ss$sample_id)) else NULL,
                     contexts_from_genome = ctx_from_genome, groups = as.list(groups), control = ctl, case = cs, do_differential = do_diff,
                     has_gtf = !is.null(gtf) && file.exists(gtf)),
                file.path(out, "resolved_params.yaml"), header = "Resolved by W01 from the inputs.")
overall <- C$finish()
if (C$failed()) fail("Input check failed.")
write_step_provenance(run_dir, STEP, S$started, params[c("sample_sheet", "genome_fasta", "gtf_file", "calls_format")], outputs = list.files(out, full.names = TRUE))
log_info("W01 finished: ", overall)
