#!/usr/bin/env Rscript
# =============================================================================
# scripts/make_synthetic.R  --  synthetic WGBS data with known answers (FASTQ, genome, genes)
# =============================================================================
# A small random genome (one chromosome, --genome_kb) with genes and CpG islands at their promoters, plus an
# unmethylated lambda spike-in contig ("lambda"). Directional bisulfite paired-end reads are simulated from it for
# --n_per_group samples in each of two groups (control and case):
#   * CpG methylation: 80% outside CpG islands, 5% inside them; in PLANTED_DMRS regions the case group is 40
#     percentage points lower (hypo) or higher (hyper)
#   * non-CpG: CA 5% over gene bodies in the case group (like neurons), 1% elsewhere and in controls; CT / CC 0.5%
#   * bisulfite conversion 99.5% (0.5% of unmethylated Cs stay C, on the lambda contig too)
# Writes into --out: genome/genome.fa, genes.gtf, fastq/<sample>_R1.fq.gz + _R2.fq.gz, samples.tsv, wgbs.yaml (a
# ready run config) and truth.json (the planted DMRs and the expected levels).
#   Rscript scripts/make_synthetic.R --out synthetic_wgbs
# =============================================================================
suppressPackageStartupMessages(library(optparse))
opt <- parse_args(OptionParser(option_list = list(
  make_option("--out", default = "synthetic_wgbs"), make_option("--genome_kb", type = "integer", default = 300),
  make_option("--coverage", type = "double", default = 15), make_option("--n_per_group", type = "integer", default = 3),
  make_option("--read_length", type = "integer", default = 100), make_option("--seed", type = "integer", default = 7))))
set.seed(opt$seed)
out <- opt$out
dir.create(file.path(out, "genome"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(out, "fastq"), showWarnings = FALSE)
L <- opt$genome_kb * 1000

# ---- genome: random sequence (CpG-depleted like mammals) with CpG-rich islands at promoters ----------------------
bases <- sample(c("A", "C", "G", "T"), L, replace = TRUE, prob = c(0.3, 0.2, 0.2, 0.3))
s <- paste(bases, collapse = "")
s <- gsub("CG", "CA", s)                                   # deplete CpGs ...
g <- strsplit(s, "")[[1]]
idx <- sample(which(g[-length(g)] == "C"), round(L * 0.01)); g[idx + 1] <- "G"   # ... then put ~1% back
n_genes <- max(4, floor((L - 30000) / 24000))
starts <- round(seq(10000, L - 30000, length.out = n_genes))          # >= 24 kb apart
lens <- sample(8000:18000, n_genes, replace = TRUE)
genes <- data.frame(gene_id = sprintf("G%02d", seq_len(n_genes)), start = starts, end = starts + lens,
                    strand = sample(c("+", "-"), n_genes, replace = TRUE))
tss <- ifelse(genes$strand == "+", genes$start, genes$end)
cgi <- data.frame(start = tss - 600, end = tss + 600)
for (k in seq_len(nrow(cgi))) {                             # CpG islands: GC-rich, many CpGs
  p <- cgi$start[k]:cgi$end[k]
  g[p] <- sample(c("C", "G", "A", "T"), length(p), replace = TRUE, prob = c(0.32, 0.32, 0.18, 0.18))
  cgs <- p[seq(1, length(p) - 1, by = 9)]; g[cgs] <- "C"; g[cgs + 1] <- "G"
}
in_any <- function(pos, reg) { o <- rep(FALSE, length(pos)); for (k in seq_len(nrow(reg))) o <- o | (pos >= reg$start[k] & pos <= reg$end[k]); o }
# planted DMRs: 500 bp regions outside CpG islands
cand <- seq(3000, L - 3000, by = 4000)
cand <- cand[!in_any(cand, data.frame(start = cgi$start - 1500, end = cgi$end + 1500))]
dmr_starts <- sort(sample(cand, min(10, length(cand))))
dmrs <- data.frame(start = dmr_starts, end = dmr_starts + 499, direction = rep(c("hypo", "hyper"), length.out = length(dmr_starts)))
for (k in seq_len(nrow(dmrs))) { cgs <- seq(dmrs$start[k], dmrs$end[k] - 1, by = 25); g[cgs] <- "C"; g[cgs + 1] <- "G" }   # ~20 CpGs per DMR
chrom <- paste(g, collapse = "")
lambda <- paste(sample(c("A", "C", "G", "T"), 10000, replace = TRUE), collapse = "")
writeLines(c(">chr1", strwrap(chrom, 80), ">lambda", strwrap(lambda, 80)), file.path(out, "genome", "genome.fa"))
gtf <- sprintf('chr1\tsynthetic\tgene\t%d\t%d\t.\t%s\t.\tgene_id "%s"; gene_name "%s"; gene_type "protein_coding";', genes$start, genes$end, genes$strand, genes$gene_id, genes$gene_id)
writeLines(gtf, file.path(out, "genes.gtf"))

# ---- methylation truth -----------------------------------------------------------------------------------------
gv <- strsplit(chrom, "")[[1]]
nx <- c(gv[-1], "N"); nx2 <- c(gv[-(1:2)], "N", "N"); pv <- c("N", gv[-length(gv)]); pv2 <- c("N", "N", gv[-((length(gv) - 1):length(gv))])
comp <- c(A = "T", C = "G", G = "C", T = "A", N = "N")
# context of each top-strand C (next base) and each bottom-strand C (a top G; next base on the bottom strand = comp of previous top base)
top_ctx <- ifelse(gv == "C", ifelse(nx == "G", "CG", paste0("C", nx)), NA)
bot_ctx <- ifelse(gv == "G", ifelse(pv == "C", "CG", paste0("C", comp[pv])), NA)
pos <- seq_along(gv)
in_cgi <- in_any(pos, cgi); in_body <- in_any(pos, genes[, c("start", "end")])
level_cg <- ifelse(in_cgi, 0.05, 0.8)
level_cg_case <- level_cg
for (k in seq_len(nrow(dmrs))) { p <- dmrs$start[k]:dmrs$end[k]
  base_lv <- if (dmrs$direction[k] == "hyper") 0.4 else 0.8
  level_cg[p] <- base_lv; level_cg_case[p] <- if (dmrs$direction[k] == "hyper") 0.8 else 0.4 }
ch_level <- function(ctx, case) ifelse(substr(ctx, 1, 2) == "CA", ifelse(case & in_body, 0.05, 0.01), 0.005)

# ---- reads --------------------------------------------------------------------------------------------------------
conv <- 0.995
rc <- function(x) paste(rev(comp[strsplit(x, "")[[1]]]), collapse = "")
convert <- function(seq_chars, levels) {   # each C: stays C if methylated, or if conversion fails
  isC <- seq_chars == "C"
  keep <- isC & (runif(length(seq_chars)) < levels | runif(length(seq_chars)) > conv)
  seq_chars[isC & !keep] <- "T"
  seq_chars
}
simulate <- function(sample_id, case) {
  RL <- opt$read_length
  lv_top <- ifelse(top_ctx == "CG", if (case) level_cg_case else level_cg, ch_level(top_ctx, case))
  cgl <- if (case) level_cg_case else level_cg
  lv_bot <- ifelse(bot_ctx == "CG", c(0, cgl[-length(cgl)]), ch_level(bot_ctx, case))   # the bottom-strand C of a CpG sits on its G: same level
  n_pairs <- round(L * opt$coverage / (2 * RL))
  n_lam <- round(10000 * opt$coverage / (2 * RL))
  q <- strrep("I", RL)
  r1 <- character(0); r2 <- character(0)
  make <- function(seqv, lv_t, lv_b, n, prefix) {
    a1 <- character(n); a2 <- character(n)
    fl <- pmax(RL + 20, round(rnorm(n, 260, 30)))
    st <- sample.int(length(seqv) - max(fl) - 1, n, replace = TRUE)
    top <- runif(n) < 0.5
    for (i in seq_len(n)) {
      p <- st[i]:(st[i] + fl[i] - 1)
      if (top[i]) { f <- convert(seqv[p], lv_t[p]) }                                     # original top strand
      else { b <- rev(comp[seqv[p]]); f <- convert(b, rev(lv_b[p])) }                     # original bottom strand
      fs <- paste(f, collapse = "")
      a1[i] <- substr(fs, 1, RL)
      a2[i] <- rc(substr(fs, nchar(fs) - RL + 1, nchar(fs)))
    }
    nm <- sprintf("@%s_%s_%d", sample_id, prefix, seq_len(n))
    list(r1 = c(rbind(paste0(nm, "/1"), a1, "+", q)), r2 = c(rbind(paste0(nm, "/2"), a2, "+", q)))
  }
  g1 <- make(gv, lv_top, lv_bot, n_pairs, "chr")
  lv <- strsplit(lambda, "")[[1]]
  g2 <- make(lv, rep(0, length(lv)), rep(0, length(lv)), n_lam, "lam")
  con <- gzfile(file.path(out, "fastq", paste0(sample_id, "_R1.fq.gz")), "w"); writeLines(c(g1$r1, g2$r1), con); close(con)
  con <- gzfile(file.path(out, "fastq", paste0(sample_id, "_R2.fq.gz")), "w"); writeLines(c(g1$r2, g2$r2), con); close(con)
}
ids <- c(sprintf("ctrl_%d", seq_len(opt$n_per_group)), sprintf("case_%d", seq_len(opt$n_per_group)))
for (s in ids) { message("simulating ", s); simulate(s, startsWith(s, "case")) }
write.table(data.frame(sample_id = ids, group = ifelse(startsWith(ids, "case"), "case", "control"),
                       fastq_1 = file.path("fastq", paste0(ids, "_R1.fq.gz")), fastq_2 = file.path("fastq", paste0(ids, "_R2.fq.gz"))),
            file.path(out, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
yaml::write_yaml(list(sample_sheet = "samples.tsv", genome_fasta = "genome/genome.fa", gtf_file = "genes.gtf", control = "control", case = "case",
                      run_name = "synthetic", min_gene_length = 2000, bismark_parallel = 1), file.path(out, "wgbs.yaml"))
jsonlite::write_json(list(dmrs = dmrs, genes = genes, conversion = conv, mCG_outside_cgi = 0.8, mCA_case_gene_body = 0.05, mCA_other = 0.01),
                     file.path(out, "truth.json"), auto_unbox = TRUE, pretty = TRUE)
message(sprintf("%d genes, %d planted DMRs, %d samples -> %s", nrow(genes), nrow(dmrs), length(ids), out))
