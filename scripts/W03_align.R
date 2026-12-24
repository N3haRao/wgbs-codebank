#!/usr/bin/env Rscript
# =============================================================================
# W03_align.R  --  Bismark alignment and PCR-duplicate removal, FASTQ input only
# =============================================================================
# Bismark converts reads and genome in silico (C->T, G->A) and aligns with bowtie2, so methylated (unconverted)
# cytosines are not mismatches. The genome is prepared once (bismark_genome_preparation) and reused. Duplicates
# (the same fragment sequenced twice after PCR) are removed with deduplicate_bismark (deduplicate: false for RRBS).
# Outputs: bam/<sample>*.bam, alignment_summary.csv (reads, mapping efficiency, duplicates), bams.csv (paths for W04)
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "scripts/x"), "..")) })
source(file.path(REPO_ROOT, "R", "utils.R"))
STEP <- "W03_align"
S <- step_start(STEP, "WGBS step W03: Bismark alignment.")
params <- S$params; run_dir <- S$run_dir; out <- S$out
if (params$input_kind != "fastq") { write_json_file(list(ran = FALSE, reason = "the samples start from methylation calls"), file.path(out, "alignment_summary.json")); log_info("W03 skipped: calls input"); quit(save = "no") }
idx <- resolve_path(params$bismark_index)
if (is.null(idx) || !dir.exists(file.path(idx, "Bisulfite_Genome"))) {
  home <- Sys.getenv("COPILOT_HOME")
  idx <- if (nzchar(home)) file.path(home, "cache", "wgbs", sub("\\.(fa|fasta)(\\.gz)?$", "", basename(params$genome_fasta))) else file.path(out, "genome")
  if (!dir.exists(file.path(idx, "Bisulfite_Genome"))) {
    dir.create(idx, recursive = TRUE, showWarnings = FALSE)
    file.copy(params$genome_fasta, file.path(idx, basename(params$genome_fasta)))
    log_info("preparing the bisulfite genome in ", idx, " (once; large genomes take about an hour)")
    code <- system2("bismark_genome_preparation", c("--bowtie2", idx), stdout = file.path(out, "genome_preparation.log"), stderr = file.path(out, "genome_preparation.log"))
    if (code != 0) fail("bismark_genome_preparation failed: see genome_preparation.log")
  }
}
log_info("Bismark genome: ", idx)
trimmed <- read_table_file(file.path(run_dir, "W02_trim_qc", "trimmed.csv"))
bdir <- step_dir(out, "bam")
rows <- list(); bams <- list()
pe <- isTRUE(params$paired_end)
for (i in seq_len(nrow(trimmed))) {
  s <- as.character(trimmed$sample_id[i])
  reads <- if (pe) c("-1", trimmed$fq1[i], "-2", trimmed$fq2[i]) else trimmed$fq1[i]
  log_info("aligning ", s)
  code <- system2("bismark", c("--genome", idx, "--basename", s, "-o", bdir, "--parallel", params$bismark_parallel,
                               if (isTRUE(params$non_directional)) "--non_directional", "--temp_dir", tempdir(), reads),
                  stdout = file.path(bdir, paste0(s, "_bismark.log")), stderr = file.path(bdir, paste0(s, "_bismark.log")))
  if (code != 0) fail("Bismark failed for ", s, ": see ", file.path(bdir, paste0(s, "_bismark.log")))
  bam <- file.path(bdir, paste0(s, if (pe) "_pe.bam" else ".bam"))
  rep <- readLines(file.path(bdir, paste0(s, if (pe) "_PE_report.txt" else "_SE_report.txt")), warn = FALSE)
  val <- function(pat) { l <- grep(pat, rep, value = TRUE); if (length(l)) as.numeric(sub("%", "", trimws(sub(".*:\t?", "", l[1])))) else NA }
  dup_pct <- NA
  if (isTRUE(params$deduplicate)) {
    code <- system2("deduplicate_bismark", c(if (pe) "-p" else "-s", "--output_dir", bdir, bam),
                    stdout = file.path(bdir, paste0(s, "_dedup.log")), stderr = file.path(bdir, paste0(s, "_dedup.log")))
    if (code != 0) fail("deduplicate_bismark failed for ", s)
    bam <- sub("\\.bam$", ".deduplicated.bam", bam)
    dr <- list.files(bdir, pattern = paste0("^", s, ".*deduplication_report.txt$"), full.names = TRUE)
    if (length(dr)) { l <- grep("Total number duplicated alignments removed", readLines(dr[1], warn = FALSE), value = TRUE)
      if (length(l)) dup_pct <- as.numeric(sub(".*\\(([0-9.]+)%\\).*", "\\1", l[1])) }
  }
  bams[[s]] <- data.frame(sample_id = s, bam = bam)
  rows[[s]] <- data.frame(sample_id = s, reads = val(if (pe) "Sequence pairs analysed in total" else "Sequences analysed in total"),
                          mapping_efficiency_pct = val("Mapping efficiency"), pct_duplicates_removed = dup_pct,
                          bismark_mCG_pct = val("C methylated in CpG context"), bismark_mCHG_pct = val("C methylated in CHG context"),
                          bismark_mCHH_pct = val("C methylated in CHH context"))
}
summ <- do.call(rbind, rows)
summ$low_mapping <- !is.na(summ$mapping_efficiency_pct) & summ$mapping_efficiency_pct < 50
write_table(summ, file.path(out, "alignment_summary.csv"))
write_table(do.call(rbind, bams), file.path(out, "bams.csv"))
write_json_file(list(ran = TRUE, genome = idx, low_mapping = as.list(summ$sample_id[summ$low_mapping])), file.path(out, "alignment_summary.json"))
write_step_provenance(run_dir, STEP, S$started, params[c("non_directional", "deduplicate", "bismark_parallel")],
                      tools = list(bismark = tool_version("bismark"), bowtie2 = tool_version("bowtie2"), samtools = tool_version("samtools")),
                      outputs = list.files(out, full.names = TRUE))
log_info("W03 finished: mapping efficiency ", paste(sprintf("%s %.1f%%", summ$sample_id, summ$mapping_efficiency_pct), collapse = ", "))
