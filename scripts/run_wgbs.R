#!/usr/bin/env Rscript
# =============================================================================
# run_wgbs.R  --  whole-genome bisulfite sequencing analysis, one run
# =============================================================================
# Built like the other modules' entry points:
#   1. creates a run folder  runs/<YYYYmmdd-HHMMSS>_<run_name>/
#   2. merges parameters (defaults < --config < --based_on run < flags) and saves params.yaml
#   3. copies the sample sheet into inputs/ (FASTQ and call files are large: they are read where they are)
#   4. runs W01-W09, each in its own R process with its own log (W02-W04 only for FASTQ input)
#   5. writes provenance.json and run_summary.json
#
# Usage
#   Rscript scripts/run_wgbs.R --sample_sheet samples.tsv --genome_fasta mm10.fa --gtf_file genes.gtf
#   Rscript scripts/run_wgbs.R --config wgbs.yaml
#   Rscript scripts/run_wgbs.R --based_on runs/<run> --steps 5-9 --set "dmr_delta=0.2"
# Exit code: 0 = critical steps passed, 1 = a critical step failed.
# =============================================================================

REPO_ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), ".."))
})
source(file.path(REPO_ROOT, "R", "utils.R"))
suppressPackageStartupMessages(library(optparse))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--config", type = "character", help = "Run config YAML (values that differ from config/default_params.yaml)"),
  make_option("--based_on", type = "character", help = "Start from the parameters of an earlier run folder (and reuse its W02-W04 results)"),
  make_option("--runs_dir", type = "character", help = "Where run folders are created (default: <repo>/runs)"),
  make_option("--run_name", type = "character", help = "Short label for the run folder name"),
  make_option("--steps", type = "character", default = "1-9", help = "Steps to run, e.g. 1-9 or 1,5-9 [default %default]"),
  make_option("--set", type = "character", help = "Overrides, e.g. \"dmr_delta=0.2;chromosomes=[chr19]\""),
  make_option("--sample_sheet", type = "character", help = "Sample sheet (sample_id, group, fastq_1 / fastq_2 or calls)"),
  make_option("--genome_fasta", type = "character", help = "Genome FASTA"),
  make_option("--gtf_file", type = "character", help = "GTF annotation of the same genome")
), description = "Whole-genome bisulfite sequencing: QC, Bismark, methylation levels in every context, profiles, DMRs."))

steps <- local({
  s <- gsub(" ", "", opt$steps)
  n <- unlist(lapply(strsplit(s, ",")[[1]], function(p) if (grepl("-", p)) { r <- as.integer(strsplit(p, "-")[[1]]); seq(r[1], r[2]) } else as.integer(p)))
  n <- sort(unique(n))
  if (any(is.na(n)) || any(n < 1 | n > length(WGBS_STEPS))) stop("--steps must use numbers 1 to ", length(WGBS_STEPS))
  n
})

# ---- Parameters -------------------------------------------------------------------
defaults <- load_defaults()
params <- defaults
if (!is.null(opt$based_on)) {
  base <- file.path(opt$based_on, "params.yaml")
  if (!file.exists(base)) stop("--based_on folder has no params.yaml: ", opt$based_on)
  params <- modifyList(params, yaml::read_yaml(base))
  params$based_on <- basename(normalizePath(opt$based_on))
}
if (!is.null(opt$config)) {
  cfg <- resolve_path(opt$config)
  if (!file.exists(cfg)) stop("Config file not found: ", opt$config)
  cfg_vals <- yaml::read_yaml(cfg) %||% list()
  # relative paths in a config are relative to the config file
  for (k in c("sample_sheet", "genome_fasta", "gtf_file", "bismark_index")) {
    v <- cfg_vals[[k]]
    if (!is_blank(v) && !grepl("^/", v) && file.exists(file.path(dirname(cfg), v))) cfg_vals[[k]] <- normalizePath(file.path(dirname(cfg), v))
  }
  params <- modifyList(params, cfg_vals)
}
cli <- opt[intersect(c("sample_sheet", "genome_fasta", "gtf_file", "run_name"), names(opt))]
params <- modifyList(params, c(cli[!vapply(cli, is.null, logical(1))], parse_set_string(opt$set)))
for (k in LIST_PARAMS) if (k %in% names(params)) params[[k]] <- as_list_param(params[[k]])
unknown <- setdiff(names(params), c(names(defaults), "based_on", "original_inputs"))
if (length(unknown)) log_warn("Unknown parameter(s) ignored (typo?): ", paste(unknown, collapse = ", "))

# ---- Run folder with copies of the small inputs -----------------------------------------
runs_dir <- opt$runs_dir %||% file.path(REPO_ROOT, "runs")
dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)
run_dir <- file.path(normalizePath(runs_dir), paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "_", make.names(params$run_name %||% "wgbs")))
while (dir.exists(run_dir)) { Sys.sleep(1); run_dir <- paste0(run_dir, "b") }
dir.create(file.path(run_dir, "inputs"), recursive = TRUE)
dir.create(file.path(run_dir, "logs"))
orig <- list()
for (k in c("sample_sheet")) {
  src <- resolve_path(params[[k]])
  if (!is.null(src) && file.exists(src) && !dir.exists(src)) {
    dest <- file.path(run_dir, "inputs", basename(src))
    file.copy(src, dest)
    orig[[k]] <- src
    params[[k]] <- normalizePath(dest)
  }
}
for (k in c("gtf_file", "genome_fasta", "bismark_index")) if (!is.null(params[[k]])) params[[k]] <- resolve_path(params[[k]])
# --based_on: the earlier run's results of the steps not rerun now (e.g. W01-W05 for --steps 6-9) are reused
if (!is.null(opt$based_on)) {
  for (i in setdiff(seq_along(WGBS_STEPS), steps)) {
    if (i > max(steps)) next
    st <- WGBS_STEPS[[i]]$name
    src <- file.path(opt$based_on, st)
    if (dir.exists(src)) file.symlink(normalizePath(src), file.path(run_dir, st))
  }
}
params$original_inputs <- params$original_inputs %||% orig
write_yaml_file(params, file.path(run_dir, "params.yaml"),
                header = c("Parameters requested for this WGBS run (defaults + config + overrides).",
                           "Step W01 fills in what it found: see W01_validate_inputs/resolved_params.yaml"))
log_info("New WGBS run: ", run_dir)

# ---- Steps --------------------------------------------------------------------------
rscript <- file.path(R.home("bin"), "Rscript")
records <- list()
overall <- "success"
for (i in steps) {
  st <- WGBS_STEPS[[i]]
  log_file <- file.path(run_dir, "logs", paste0(st$name, ".log"))
  log_info(sprintf("Step %d/%d: %s ...", i, length(WGBS_STEPS), st$name))
  t0 <- Sys.time()
  code <- system(paste(shQuote(rscript), shQuote(file.path(REPO_ROOT, "scripts", paste0(st$name, ".R"))), "--run_dir", shQuote(run_dir),
                       ">", shQuote(log_file), "2>&1"))
  secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  ok <- identical(as.integer(code), 0L)
  records[[st$name]] <- list(status = if (ok) "success" else "failed", exit_code = code, seconds = secs,
                             critical = st$critical, log = file.path("logs", basename(log_file)))
  if (ok) {
    log_info(sprintf("  done in %.1f s", secs))
  } else {
    log_msg(sprintf("  FAILED (exit code %s). Last lines of %s:", code, log_file), level = "ERROR")
    cat(paste0("    | ", tail(readLines(log_file, warn = FALSE), 15), "\n"), sep = "")
    if (st$critical) { overall <- "failed"; break }
    overall <- "success_with_errors"
  }
}

# ---- Provenance and summary ------------------------------------------------------------
git <- function(...) tryCatch(suppressWarnings(system2("git", c("-C", shQuote(REPO_ROOT), ...), stdout = TRUE, stderr = FALSE)),
                              error = function(e) character(0))
commit <- git("rev-parse", "HEAD")
all_pkgs <- list()
for (s in names(records)) {
  p <- read_json_file(file.path(run_dir, "provenance", paste0(s, ".json")))
  if (!is.null(p$packages)) all_pkgs <- modifyList(all_pkgs, as.list(p$packages))
}
resolved_path <- file.path(run_dir, "W01_validate_inputs", "resolved_params.yaml")
write_json_file(list(
  run_id = basename(run_dir), code_bank_name = "wgbs-codebank", status = overall, finished = timestamp_now(),
  code_bank = list(version = CODE_BANK_VERSION,
                   commit = if (length(commit) && is.null(attr(commit, "status"))) commit[1] else NULL),
  r_version = R.version.string, platform = R.version$platform, packages = all_pkgs,
  parameters_requested = yaml::read_yaml(file.path(run_dir, "params.yaml")),
  parameters_resolved = if (file.exists(resolved_path)) yaml::read_yaml(resolved_path) else NULL,
  input_md5 = md5_of(list.files(file.path(run_dir, "inputs"), full.names = TRUE)),
  steps = records,
  rerun_command = sprintf("Rscript scripts/run_wgbs.R --based_on runs/%s", basename(run_dir))
), file.path(run_dir, "provenance.json"))

val <- read_json_file(file.path(run_dir, "W01_validate_inputs", "validation_report.json"))
lev <- read_json_file(file.path(run_dir, "W05_levels_qc", "levels_summary.json"))
dif <- read_json_file(file.path(run_dir, "W08_differential", "differential_summary.json"))
warn <- if (!is.null(val) && length(val$checks)) {
  ch <- val$checks
  ch <- ch[ch$status %in% c("warning", "fail"), , drop = FALSE]
  if (NROW(ch)) as.list(paste0("[validation:", ch$id, "] ", ch$message)) else list()
} else list()
write_json_file(list(
  run_id = basename(run_dir), status = overall,
  steps = lapply(records, `[[`, "status"),
  samples = lev$samples, global_levels = lev$group_means, differential = dif[c("comparison", "n_dmrs", "n_dmrs_hyper", "n_dmrs_hypo", "n_genes_ch")],
  warnings = warn
), file.path(run_dir, "run_summary.json"))
log_info("WGBS run finished: ", overall, " -> ", run_dir)
quit(save = "no", status = if (overall == "failed") 1 else 0)
