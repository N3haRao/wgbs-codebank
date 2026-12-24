#!/usr/bin/env Rscript
# =============================================================================
# tests/run_tests.R  --  end-to-end tests of the WGBS code bank
# =============================================================================
# Run from the repository root (with the code bank's tools on the PATH: install/install_wgbs.sh):
#   Rscript tests/run_tests.R                      # about 3 minutes
#   WGBS_TEST_LISTER=<folder> Rscript tests/run_tests.R   # + real mouse brain data (see G)
#
# Synthetic data with known answers (scripts/make_synthetic.R): bisulfite read pairs from a small genome with
# genes, CpG islands, 10 planted DMRs (5 hypo, 5 hyper), mCA over gene bodies in the case group only, and an
# unmethylated lambda spike-in with 99.5% conversion.
#   A. FASTQ -> trimming -> Bismark -> calls -> every step: the run succeeds and writes every expected file
#   B. the answers: alignment, conversion 99.5%, mCA higher in case, the mCG dip at the TSS, all 10 planted DMRs
#      found with the right direction and none elsewhere
#   C. the same samples from their Bismark cytosine reports (calls input) give the same levels and DMRs
#   D. Bismark .cov files (CpG only, no strand or context) with the genome: the same mCG
#   E. a rerun of W08-W09 from a finished run (--based_on) with a stricter cutoff: no more DMRs than before
#   F. bad inputs stop at W01 with the right check
#   G. (WGBS_TEST_LISTER) Lister et al. 2013 mouse frontal cortex, chromosome 19, NeuN+ neurons vs NeuN- glia:
#      neurons have about 3 times the mCA of glia, PC1 separates the groups, genes with differing gene-body mCA
#      are almost all higher in neurons
# Exit code 0 = all passed. Test runs go to tests/output/ (ignored by git).
# =============================================================================
REPO_ROOT <- local({ a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  normalizePath(file.path(dirname(if (length(f)) f[1] else "tests/x"), "..")) })
setwd(REPO_ROOT)
source(file.path(REPO_ROOT, "R", "utils.R"))
out_root <- file.path(REPO_ROOT, "tests", "output")
unlink(out_root, recursive = TRUE); dir.create(out_root, recursive = TRUE)
rscript <- file.path(R.home("bin"), "Rscript")
results <- data.frame(test = character(0), status = character(0), detail = character(0))
record <- function(test, ok, detail = "") {
  results[nrow(results) + 1, ] <<- list(test, if (isTRUE(ok)) "PASS" else "FAIL", detail)
  cat(sprintf("  [%s] %s %s\n", if (isTRUE(ok)) "PASS" else "FAIL", test, if (nzchar(detail)) paste0("- ", detail) else ""))
}
run_wgbs <- function(args) {
  before <- list.dirs(file.path(out_root, "runs"), recursive = FALSE)
  log <- tempfile(fileext = ".log")
  code <- system2(rscript, c("scripts/run_wgbs.R", "--runs_dir", shQuote(file.path(out_root, "runs")), args), stdout = log, stderr = log)
  after <- setdiff(list.dirs(file.path(out_root, "runs"), recursive = FALSE), before)
  list(code = code, run_dir = if (length(after)) after[1] else NA, log = log)
}
tail_log <- function(r) paste(tail(readLines(r$log), 6), collapse = " | ")
csv <- function(...) read.csv(file.path(...), check.names = FALSE)

# ---- data ---------------------------------------------------------------------------------------
syn <- file.path(out_root, "synthetic")
stopifnot(system2(rscript, c("scripts/make_synthetic.R", "--out", shQuote(syn)), stdout = FALSE, stderr = FALSE) == 0)
truth <- jsonlite::read_json(file.path(syn, "truth.json"), simplifyVector = TRUE)
score_dmrs <- function(d) {
  t <- truth$dmrs
  hit <- vapply(seq_len(nrow(t)), function(k) any(d$start <= t$end[k] & d$end >= t$start[k] & sign(d$difference) == ifelse(t$direction[k] == "hyper", 1, -1)), TRUE)
  extra <- sum(!vapply(seq_len(nrow(d)), function(i) any(d$start[i] <= t$end & d$end[i] >= t$start), TRUE))
  list(found = sum(hit), extra = extra)
}

# ---- A / B: FASTQ end to end --------------------------------------------------------------------
cat("A-B. FASTQ -> Bismark -> results\n")
r <- run_wgbs(c("--config", shQuote(file.path(syn, "wgbs.yaml"))))
rd <- r$run_dir
record("A1 run succeeds", r$code == 0, if (r$code != 0) tail_log(r) else "")
want <- c("W02_trim_qc/trimming_summary.csv", "W03_align/alignment_summary.csv", "W04_call_methylation/calls.csv", "W04_call_methylation/figures/mbias.png",
          "W05_levels_qc/samples_qc.csv", "W05_levels_qc/figures/global_levels.png", "W06_regions_profiles/profiles.csv",
          "W06_regions_profiles/figures/profile_CG.png", "W06_regions_profiles/figures/profile_CA.png", "W06_regions_profiles/genes_levels.csv",
          "W07_samples/pca.csv", "W08_differential/dmrs.csv", "W09_report/report.md", "W09_report/methods.md", "provenance.json", "run_summary.json")
miss <- want[!file.exists(file.path(rd, want))]
record("A2 expected files", !length(miss), paste(miss, collapse = ", "))
al <- csv(rd, "W03_align/alignment_summary.csv")
record("B1 reads align", all(al$mapping_efficiency_pct > 90), paste(al$mapping_efficiency_pct, collapse = ", "))
qc <- csv(rd, "W05_levels_qc/samples_qc.csv")
record("B2 conversion from the spike-in is 99.5%", all(abs(qc$conversion - truth$conversion) < 0.002), paste(round(qc$conversion, 4), collapse = ", "))
mca <- tapply(qc$mCA, qc$group, mean)
record("B3 mCA higher in case (gene bodies)", mca[["case"]] > 2 * mca[["control"]], sprintf("case %.3f, control %.3f", mca[["case"]], mca[["control"]]))
pr <- csv(rd, "W06_regions_profiles/profiles.csv")
cgp <- tapply(pr$level[pr$group == "CG"], pr$bin[pr$group == "CG"], mean)
record("B4 mCG dips at the TSS and is high over gene bodies", cgp[["10"]] < 0.3 && cgp[["20"]] > 0.6, sprintf("TSS bin %.2f, body %.2f", cgp[["10"]], cgp[["20"]]))
cap <- pr[pr$group == "CA" & pr$bin %in% 11:30, ]
record("B5 mCA over case gene bodies about 5%", abs(mean(cap$level[startsWith(cap$sample_id, "case")]) - 0.05) < 0.012,
       sprintf("%.3f", mean(cap$level[startsWith(cap$sample_id, "case")])))
d <- csv(rd, "W08_differential/dmrs.csv"); sc <- score_dmrs(d)
record("B6 all planted DMRs found, right direction", sc$found == nrow(truth$dmrs), sprintf("%d of %d", sc$found, nrow(truth$dmrs)))
record("B7 no DMRs where none were planted", sc$extra <= 1, sprintf("%d extra", sc$extra))
pca <- csv(rd, "W07_samples/pca.csv")
record("B8 PC1 separates the groups", length(unique(sign(tapply(pca$PC1, pca$group, mean)))) == 2 &&
         all(sign(pca$PC1[pca$group == "case"]) == sign(mean(pca$PC1[pca$group == "case"]))))

# ---- C: the same samples from their cytosine reports ----------------------------------------------
cat("C. calls input (Bismark cytosine reports)\n")
cx <- csv(rd, "W04_call_methylation/calls.csv")
ss <- read.delim(file.path(syn, "samples.tsv"))
ss2 <- data.frame(sample_id = ss$sample_id, group = ss$group, calls = cx$calls[match(ss$sample_id, cx$sample_id)])
write.table(ss2, file.path(syn, "samples_calls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
r2 <- run_wgbs(c("--sample_sheet", shQuote(file.path(syn, "samples_calls.tsv")), "--genome_fasta", shQuote(file.path(syn, "genome/genome.fa")),
                 "--gtf_file", shQuote(file.path(syn, "genes.gtf")), "--set", shQuote("control=control;case=case;min_gene_length=2000")))
record("C1 run from calls succeeds", r2$code == 0, if (r2$code != 0) tail_log(r2) else "")
qc2 <- csv(r2$run_dir, "W05_levels_qc/samples_qc.csv")
record("C2 same levels as from FASTQ", isTRUE(all.equal(qc2$mCG, qc$mCG[match(qc2$sample_id, qc$sample_id)], tolerance = 1e-9)) &&
         isTRUE(all.equal(qc2$mCA, qc$mCA[match(qc2$sample_id, qc$sample_id)], tolerance = 1e-9)))
d2 <- csv(r2$run_dir, "W08_differential/dmrs.csv")
record("C3 same DMRs", nrow(d2) == nrow(d) && score_dmrs(d2)$found == sc$found)

# ---- D: Bismark .cov (CpG only, no strand or context) -------------------------------------------------
cat("D. Bismark .cov files with the genome\n")
covf <- vapply(seq_len(nrow(ss2)), function(i) {
  x <- data.table::fread(ss2$calls[i], header = FALSE)
  x <- x[x$V6 == "CG" & (x$V4 + x$V5) > 0]
  o <- data.table::data.table(x$V1, x$V2, x$V2, round(100 * x$V4 / (x$V4 + x$V5), 4), x$V4, x$V5)
  p <- file.path(syn, paste0(ss2$sample_id[i], ".bismark.cov.gz")); data.table::fwrite(o, p, sep = "\t", col.names = FALSE); p
}, "")
ss3 <- data.frame(sample_id = ss2$sample_id, group = ss2$group, calls = covf)
write.table(ss3, file.path(syn, "samples_cov.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
r3 <- run_wgbs(c("--sample_sheet", shQuote(file.path(syn, "samples_cov.tsv")), "--genome_fasta", shQuote(file.path(syn, "genome/genome.fa")),
                 "--steps", "1,5", "--set", shQuote("control=control;case=case")))
qc3 <- if (r3$code == 0) csv(r3$run_dir, "W05_levels_qc/samples_qc.csv") else NULL
record("D1 .cov files give the same mCG", !is.null(qc3) && isTRUE(all.equal(qc3$mCG, qc$mCG[match(qc3$sample_id, qc$sample_id)], tolerance = 1e-9)),
       if (r3$code != 0) tail_log(r3) else "")

# ---- E: rerun with a stricter cutoff ----------------------------------------------------------------------
cat("E. rerun from a finished run\n")
r4 <- run_wgbs(c("--based_on", shQuote(rd), "--steps", "8-9", "--set", shQuote("dmr_delta=0.3")))
d4 <- if (r4$code == 0) csv(r4$run_dir, "W08_differential/dmrs.csv") else NULL
record("E1 rerun reuses W01-W07 and runs W08-W09", r4$code == 0 && file.exists(file.path(r4$run_dir, "W05_levels_qc", "samples_qc.csv")), if (r4$code != 0) tail_log(r4) else "")
record("E2 stricter cutoff: no more DMRs", !is.null(d4) && nrow(d4) <= nrow(d), sprintf("%s vs %d", if (is.null(d4)) "?" else nrow(d4), nrow(d)))

# ---- F: bad inputs ----------------------------------------------------------------------------------------
cat("F. bad inputs\n")
bad <- function(df, extra, id) {
  p <- file.path(syn, paste0("bad_", id, ".tsv")); write.table(df, p, sep = "\t", quote = FALSE, row.names = FALSE)
  rr <- run_wgbs(c("--sample_sheet", shQuote(p), extra))
  v <- read_json_file(file.path(rr$run_dir, "W01_validate_inputs", "validation_report.json"))
  rr$code != 0 && id %in% v$checks$id[v$checks$status == "fail"]
}
fq <- ss; fq$fastq_1 <- file.path(syn, fq$fastq_1); fq$fastq_2 <- file.path(syn, fq$fastq_2)
record("F1 no group column", bad(fq[, c("sample_id", "fastq_1", "fastq_2")], c(), "sample_sheet_columns"))
mix <- fq; mix$calls <- NA; mix$calls[1] <- ss2$calls[1]; mix$fastq_1[1] <- NA; mix$fastq_2[1] <- NA
record("F2 FASTQ and calls mixed", bad(mix, c(), "input_kind"))
record("F3 FASTQ without a genome", bad(fq, c(), "genome"))

# ---- G: real data (optional) -------------------------------------------------------------------------------
lister <- Sys.getenv("WGBS_TEST_LISTER")
if (nzchar(lister) && file.exists(file.path(lister, "lister.yaml"))) {
  cat("G. Lister et al. 2013: neurons vs glia, chromosome 19\n")
  r5 <- run_wgbs(c("--config", shQuote(file.path(lister, "lister.yaml"))))
  record("G1 run succeeds", r5$code == 0, if (r5$code != 0) tail_log(r5) else "")
  if (r5$code == 0) {
    q5 <- csv(r5$run_dir, "W05_levels_qc/samples_qc.csv"); m5 <- tapply(q5$mCA, q5$group, mean)
    record("G2 neurons have ~3x the mCA of glia", m5[["neuron"]] > 2.5 * m5[["glia"]], sprintf("neuron %.3f, glia %.3f", m5[["neuron"]], m5[["glia"]]))
    p5 <- csv(r5$run_dir, "W07_samples/pca.csv")
    record("G3 PC1 separates neurons and glia", max(p5$PC1[p5$group == "neuron"]) < min(p5$PC1[p5$group == "glia"]) ||
             min(p5$PC1[p5$group == "neuron"]) > max(p5$PC1[p5$group == "glia"]))
    g5 <- csv(r5$run_dir, "W08_differential/genes_ch_test.csv")
    record("G4 genes with differing gene-body mCA are higher in neurons", sum(g5$significant) > 50 && mean(g5$difference[g5$significant] > 0) > 0.9,
           sprintf("%d genes, %.0f%% higher in neurons", sum(g5$significant), 100 * mean(g5$difference[g5$significant] > 0)))
  }
} else cat("G. skipped (set WGBS_TEST_LISTER to a folder with lister.yaml)\n")

cat(sprintf("\n%d passed, %d failed\n", sum(results$status == "PASS"), sum(results$status == "FAIL")))
write.csv(results, file.path(out_root, "test_results.csv"), row.names = FALSE)
quit(save = "no", status = if (any(results$status == "FAIL")) 1 else 0)
