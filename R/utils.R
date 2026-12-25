# =============================================================================
# R/utils.R  --  shared helpers for every script in the WGBS code bank
# =============================================================================
# Each step script sources this file first. Nothing here performs an analysis on its own; it holds the plumbing:
# logging and clean failures, parameters (defaults < config < --set < what W01 resolved), reading and writing
# tables / JSON / YAML, the run-folder layout, per-step provenance, checks lists and plot styling.
#
# Conventions (as in the lab's other code banks)
#   - Step scripts are run as:  Rscript scripts/<step>.R --run_dir <run folder>
#   - Each step writes into <run folder>/<step name>/ and <run folder>/provenance/<step name>.json
# =============================================================================

suppressPackageStartupMessages({
  library(yaml)
  library(jsonlite)
  library(data.table)
})
if (!exists("REPO_ROOT")) stop("Set REPO_ROOT before sourcing R/utils.R")

CODE_BANK_VERSION <- "0.1.2"

# The steps, in order. W02-W04 run only when the samples start from FASTQ files.
WGBS_STEPS <- list(
  list(name = "W01_validate_inputs", critical = TRUE),
  list(name = "W02_trim_qc",         critical = TRUE),
  list(name = "W03_align",           critical = TRUE),
  list(name = "W04_call_methylation", critical = TRUE),
  list(name = "W05_levels_qc",       critical = TRUE),
  list(name = "W06_regions_profiles", critical = FALSE),
  list(name = "W07_samples",         critical = FALSE),
  list(name = "W08_differential",    critical = FALSE),
  list(name = "W09_report",          critical = FALSE)
)
LIST_PARAMS <- c("contexts", "gene_biotypes", "covariates", "group_colours", "chromosomes")

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
is_blank <- function(x) is.null(x) || length(x) == 0 || (length(x) == 1 && (is.na(x) || identical(trimws(as.character(x)), "")))
timestamp_now <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")

log_msg <- function(..., level = "INFO") {
  cat(sprintf("[%s] %-5s %s\n", format(Sys.time(), "%H:%M:%S"), level, paste0(...)))
  flush.console()
}
log_info <- function(...) log_msg(..., level = "INFO")
log_warn <- function(...) log_msg(..., level = "WARN")
fail <- function(...) { log_msg(..., level = "ERROR"); quit(save = "no", status = 1) }

resolve_path <- function(path) {
  if (is_blank(path)) return(NULL)
  path <- path.expand(path)
  if (file.exists(path)) return(normalizePath(path))
  alt <- file.path(REPO_ROOT, path)
  if (file.exists(alt)) return(normalizePath(alt))
  path
}
step_dir <- function(run_dir, step) { d <- file.path(run_dir, step); dir.create(d, showWarnings = FALSE, recursive = TRUE); d }

read_table_file <- function(path) {
  df <- data.table::fread(path, data.table = FALSE, check.names = FALSE, strip.white = TRUE, showProgress = FALSE)
  names(df) <- trimws(names(df))
  df
}
write_table <- function(df, path) { data.table::fwrite(df, path); invisible(path) }
write_json_file <- function(x, path) { jsonlite::write_json(x, path, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA); invisible(path) }
read_json_file <- function(path) if (file.exists(path)) jsonlite::read_json(path, simplifyVector = TRUE) else NULL
write_yaml_file <- function(x, path, header = NULL) {
  txt <- yaml::as.yaml(x)
  if (!is.null(header)) txt <- paste0(paste0("# ", header, collapse = "\n"), "\n", txt)
  writeLines(txt, path); invisible(path)
}

# ---- Parameters ----------------------------------------------------------------------------
load_defaults <- function() yaml::read_yaml(file.path(REPO_ROOT, "config", "default_params.yaml"))
as_list_param <- function(x) {
  if (is.null(x)) return(character(0))
  if (is.character(x) && length(x) == 1 && grepl(",", x)) x <- trimws(strsplit(x, ",")[[1]])
  as.character(unlist(x))
}
parse_set_string <- function(s) {
  if (is_blank(s)) return(list())
  out <- list()
  for (part in strsplit(s, ";(?![^\\[]*\\])", perl = TRUE)[[1]]) {
    kv <- regmatches(part, regexpr("=", part), invert = TRUE)[[1]]
    if (length(kv) != 2) next
    out[[trimws(kv[1])]] <- yaml::yaml.load(trimws(kv[2]))
  }
  out
}

# Parameters of a run: defaults < <run_dir>/params.yaml < what W01 resolved
load_params <- function(run_dir, use_resolved = TRUE) {
  params <- load_defaults()
  p <- file.path(run_dir, "params.yaml")
  if (file.exists(p)) params <- modifyList(params, yaml::read_yaml(p) %||% list())
  r <- file.path(run_dir, "W01_validate_inputs", "resolved_params.yaml")
  if (use_resolved) {
    if (!file.exists(r)) fail("This step needs step W01 (input check) to have passed first.")
    params <- modifyList(params, yaml::read_yaml(r) %||% list())
  }
  for (k in LIST_PARAMS) if (k %in% names(params)) params[[k]] <- as_list_param(params[[k]])
  params$run_dir <- normalizePath(run_dir)
  params
}

step_start <- function(step, desc) {
  suppressPackageStartupMessages(library(optparse))
  opt <- parse_args(OptionParser(option_list = list(make_option("--run_dir", type = "character")), description = desc))
  if (is_blank(opt$run_dir)) fail("--run_dir is required.")
  params <- load_params(opt$run_dir, use_resolved = step != "W01_validate_inputs")
  list(params = params, run_dir = params$run_dir, out = step_dir(params$run_dir, step), started = Sys.time())
}

read_samples <- function(run_dir) {
  d <- read_table_file(file.path(run_dir, "W01_validate_inputs", "samples_validated.csv"))
  for (k in names(d)) if (is.character(d[[k]])) { v <- d[[k]]; v[!is.na(v) & trimws(v) == ""] <- NA; d[[k]] <- v }
  d$sample_id <- as.character(d$sample_id)
  d
}

# ---- Provenance ------------------------------------------------------------------------------
pkg_versions <- function(pkgs) {
  v <- vapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_, character(1))
  as.list(v[!is.na(v)])
}
digest_string <- function(x) {   # md5 of a string (via a temporary file: no extra package)
  f <- tempfile(); on.exit(unlink(f)); writeLines(x, f); unname(tools::md5sum(f))
}
md5_of <- function(paths) {
  paths <- paths[file.exists(paths)]
  if (!length(paths)) return(list())
  as.list(setNames(unname(tools::md5sum(paths)), basename(paths)))
}
tool_version <- function(cmd, args = "--version") {
  out <- tryCatch(suppressWarnings(system2(cmd, args, stdout = TRUE, stderr = TRUE)), error = function(e) character(0))
  hit <- grep("[0-9]+\\.[0-9]+", out, value = TRUE)
  if (length(hit)) trimws(hit[1]) else NA_character_
}
write_step_provenance <- function(run_dir, step, started, params_used, packages = character(0), tools = list(),
                                  outputs = character(0), notes = list()) {
  pdir <- file.path(run_dir, "provenance"); dir.create(pdir, showWarnings = FALSE, recursive = TRUE)
  write_json_file(list(step = step, code_bank_version = CODE_BANK_VERSION, started = format(started, "%Y-%m-%d %H:%M:%S %Z"),
                       finished = timestamp_now(), seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 1),
                       r_version = R.version.string, parameters = params_used,
                       packages = pkg_versions(unique(c("data.table", "jsonlite", "yaml", packages))), tools = tools,
                       outputs = as.list(basename(outputs)), notes = notes),
                  file.path(pdir, paste0(step, ".json")))
}

# A list of checks written as validation_report.json / .md
make_checker <- function(out_dir, title) {
  env <- new.env()
  env$checks <- list()
  env$check <- function(id, status, message) {
    env$checks[[length(env$checks) + 1]] <- list(id = id, status = status, message = message)
    (if (status == "pass") log_info else log_warn)(sprintf("[%s] %s: %s", status, id, message))
  }
  env$failed <- function() any(vapply(env$checks, function(c) c$status == "fail", logical(1)))
  env$finish <- function() {
    st <- vapply(env$checks, `[[`, "", "status")
    overall <- if (any(st == "fail")) "fail" else if (any(st == "warning")) "warning" else "pass"
    write_json_file(list(status = overall, n_fail = sum(st == "fail"), n_warning = sum(st == "warning"), checks = env$checks),
                    file.path(out_dir, "validation_report.json"))
    writeLines(c(paste0("# ", title), "", sprintf("Overall: **%s**", overall), "",
                 vapply(env$checks, function(c) sprintf("- **%s** (%s): %s", c$id, c$status, c$message), "")),
               file.path(out_dir, "validation_report.md"))
    overall
  }
  env
}

# ---- Plot style ------------------------------------------------------------------------------
GROUP_COLOURS <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#999999")
group_palette <- function(levels, params = NULL) {
  cols <- setNames(rep(GROUP_COLOURS, length.out = length(levels)), levels)
  for (e in as_list_param(params$group_colours)) {
    kv <- strsplit(e, "=")[[1]]
    if (length(kv) == 2 && kv[1] %in% levels) cols[kv[1]] <- kv[2]
  }
  cols
}
theme_codebank <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold"),
                   strip.background = ggplot2::element_rect(fill = "grey95", colour = NA), legend.key = ggplot2::element_blank())
}
# PNG (for viewing) and PDF (for papers), plus the table the figure was drawn from
save_plot <- function(plot, path, width = 7, height = 5, data = NULL) {
  ggplot2::ggsave(path, plot, width = width, height = height, dpi = 200)
  ggplot2::ggsave(sub("\\.png$", ".pdf", path), plot, width = width, height = height)
  if (!is.null(data)) data.table::fwrite(data, sub("\\.png$", "_data.csv", path))
  log_info("Saved plot: ", basename(path))
  invisible(path)
}
