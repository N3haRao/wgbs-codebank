# =============================================================================
# R/calls.R  --  reading methylation calls, filling in sequence contexts, summing them into regions
# =============================================================================
# A methylation call = one cytosine of the genome with the reads that show it methylated (mc) and all reads over
# it (cov). Whole-genome files hold every cytosine (over a billion per sample), so they are read in chunks and never
# all at once:
#   * CpG sites are kept one by one (both strands of a CpG added together): W07 and W08 need them
#   * every cytosine also adds its reads to the regions it falls in (genes, promoters, profile bins) and to the
#     genome-wide totals per sequence context, so non-CpG methylation (mCA, mCT, mCC) never needs to be kept per site
#
# Formats (detected from the columns, or set with calls_format):
#   bismark_cx   Bismark cytosine report (CX or CpG): chr, pos, strand, count_methylated, count_unmethylated,
#                context (CG/CHG/CHH), trinucleotide
#   bismark_cov  Bismark coverage file (.cov / .bismark.cov.gz): chr, start, end, percent, count_meth, count_unmeth
#                (no strand or context: both come from the genome FASTA)
#   allc         methylpy / Lister lab allc: chr, pos, strand, context, mc, total [, methylated]
# The standard columns used everywhere after reading: chr, pos (1-based position of the C), strand, context
# (trinucleotide such as CAG when known, else CG / CHG / CHH), mc, cov.
# =============================================================================

CA_CONTEXTS <- c("CAA", "CAC", "CAG", "CAT")

detect_format <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  first <- readLines(con, n = 5, warn = FALSE)
  first <- first[!startsWith(first, "#") & nzchar(first)]
  if (!length(first)) return(NA_character_)
  f <- strsplit(first[1], "\t")[[1]]
  if (length(f) >= 7 && f[3] %in% c("+", "-") && f[6] %in% c("CG", "CHG", "CHH")) return("bismark_cx")
  if (length(f) == 6 && !f[3] %in% c("+", "-") && suppressWarnings(!is.na(as.numeric(f[4])))) return("bismark_cov")
  if (length(f) >= 6 && f[3] %in% c("+", "-") && grepl("^C", f[4])) return("allc")
  NA_character_
}

# Parse a block of lines in a given format into the standard columns
parse_block <- function(lines, format) {
  dt <- data.table::fread(text = lines, header = FALSE, sep = "\t", showProgress = FALSE, colClasses = list(character = 1))
  if (format == "bismark_cx") {
    out <- data.table::data.table(chr = dt[[1]], pos = as.integer(dt[[2]]), strand = dt[[3]],
                                  context = if (ncol(dt) >= 7) dt[[7]] else dt[[6]], mc = as.integer(dt[[4]]), cov = as.integer(dt[[4]] + dt[[5]]))
  } else if (format == "bismark_cov") {
    out <- data.table::data.table(chr = dt[[1]], pos = as.integer(dt[[2]]), strand = "*", context = NA_character_,
                                  mc = as.integer(dt[[5]]), cov = as.integer(dt[[5]] + dt[[6]]))
  } else {
    out <- data.table::data.table(chr = dt[[1]], pos = as.integer(dt[[2]]), strand = dt[[3]], context = dt[[4]],
                                  mc = as.integer(dt[[5]]), cov = as.integer(dt[[6]]))
  }
  out[out$cov > 0]
}

# ---- Genome sequence (contexts when the file does not give them) ------------------------------------------
GenomeCache <- function(fasta) {
  env <- new.env()
  env$fasta <- fasta; env$name <- NULL; env$seq <- NULL
  env$index <- if (!is.null(fasta)) names(Biostrings::fasta.seqlengths(fasta)) else character(0)
  env$index_short <- sub("\\s.*$", "", env$index)
  env$get <- function(chr) {
    if (identical(env$name, chr)) return(env$seq)
    cand <- unique(c(chr, sub("^chr", "", chr), paste0("chr", chr)))
    k <- match(cand, env$index_short); k <- k[!is.na(k)][1]
    if (is.na(k)) { env$name <- chr; env$seq <- NULL; return(NULL) }
    s <- Biostrings::readDNAStringSet(env$fasta)[k]   # one chromosome at a time
    env$name <- chr; env$seq <- toupper(as.character(s[[1]]))
    env$seq
  }
  env
}

comp <- function(x) chartr("ACGTN", "TGCAN", x)
revcomp3 <- function(x) { y <- comp(x); paste0(substr(y, 3, 3), substr(y, 2, 2), substr(y, 1, 1)) }   # vectorised

# Trinucleotide context (and strand, when unknown) of each C from the genome; offset 0 = positions are 1-based
fill_context <- function(dt, genome, offset = 0L) {
  for (ch in unique(dt$chr)) {
    s <- genome$get(ch)
    if (is.null(s)) next
    i <- which(dt$chr == ch)
    p <- dt$pos[i] + offset
    n <- nchar(s)
    ok <- p >= 3 & p <= n - 2
    base <- rep("N", length(i)); base[ok] <- substring(s, p[ok], p[ok])
    st <- dt$strand[i]
    st[st == "*"] <- ifelse(base[st == "*"] == "C", "+", ifelse(base[st == "*"] == "G", "-", "*"))
    ctx <- rep(NA_character_, length(i))
    plus <- ok & st == "+"; minus <- ok & st == "-"
    ctx[plus] <- substring(s, p[plus], p[plus] + 2)
    if (any(minus)) ctx[minus] <- revcomp3(substring(s, p[minus] - 2, p[minus]))
    data.table::set(dt, i, "strand", st)
    data.table::set(dt, i, "context", ifelse(is.na(ctx), dt$context[i], ctx))
  }
  dt
}

# 0-based or 1-based positions? The share of + strand calls that sit on a C in the genome tells.
detect_offset <- function(dt, genome) {
  plus <- dt[dt$strand == "+"][seq_len(min(5000, sum(dt$strand == "+")))]
  if (!nrow(plus)) return(0L)
  hits <- vapply(c(0L, 1L), function(off) {
    s <- genome$get(plus$chr[1]); if (is.null(s)) return(NA_real_)
    p <- plus$pos + off; ok <- p >= 1 & p <= nchar(s)
    mean(substring(s, p[ok], p[ok]) == "C")
  }, 1)
  if (all(is.na(hits))) return(0L)
  c(0L, 1L)[which.max(hits)]
}

context_group <- function(ctx) {
  g <- substr(ctx, 1, 2)
  out <- rep(NA_character_, length(ctx))
  out[g == "CG"] <- "CG"
  k <- g %in% c("CA", "CT", "CC") & nchar(ctx) == 3
  out[k] <- g[k]
  out[ctx == "CHG" | ctx == "CHH"] <- "CH"
  out
}

# ---- Chromosome names -------------------------------------------------------------------------------------
# Call files and the annotation may write "19" or "chr19": calls are renamed to the annotation's style.
harmonise_chr <- function(chr, ref_names) {
  if (!length(ref_names)) return(chr)
  has_chr <- mean(startsWith(ref_names, "chr")) > 0.5
  ifelse(has_chr & !startsWith(chr, "chr") & !chr %in% ref_names, paste0("chr", chr),
         ifelse(!has_chr & startsWith(chr, "chr") & !chr %in% ref_names, sub("^chr", "", chr), chr))
}
is_spike_in <- function(chr) tolower(sub("^chr", "", chr)) %in% c("l", "lambda", "j02459.1", "phix", "puc19", "pUC19")

# ---- Regions ----------------------------------------------------------------------------------------------
# Genes from a GTF: id, name, biotype, position
genes_from_gtf <- function(path, biotypes = character(0), min_length = 2000) {
  g <- rtracklayer::import(path)
  m <- S4Vectors::mcols(g)
  gene_rows <- if ("type" %in% names(m) && any(m$type == "gene")) m$type == "gene" else m$type == "exon"
  g <- g[gene_rows]; m <- S4Vectors::mcols(g)
  id <- as.character(m$gene_id)
  nm <- as.character(m$gene_name %||% m$gene_id); nm[is.na(nm)] <- id[is.na(nm)]
  bt <- as.character(m$gene_type %||% m$gene_biotype %||% rep(NA, length(g)))
  d <- data.table::data.table(gene_id = id, gene_name = nm, biotype = bt, chr = as.character(GenomicRanges::seqnames(g)),
                              start = GenomicRanges::start(g), end = GenomicRanges::end(g), strand = as.character(GenomicRanges::strand(g)))
  d <- d[, .(gene_name = gene_name[1], biotype = biotype[1], chr = chr[1], start = min(start), end = max(end), strand = strand[1]), by = gene_id]
  if (length(biotypes) && any(!is.na(d$biotype))) d <- d[is.na(d$biotype) | d$biotype %in% biotypes]
  d[d$end - d$start + 1 >= min_length & d$strand %in% c("+", "-")]
}

# Profile bins: flank_bins upstream (flank_bp), body_bins over the gene body, flank_bins downstream; bin 1 is the
# most upstream on the gene's own strand. Plus promoters (TSS +- promoter_bp) and gene bodies.
build_regions <- function(genes, flank_bp = 2000, flank_bins = 10, body_bins = 20, promoter_bp = 1000) {
  tss <- ifelse(genes$strand == "+", genes$start, genes$end)
  body <- data.table::data.table(region = paste0("body:", genes$gene_id), kind = "body", chr = genes$chr, start = genes$start, end = genes$end)
  prom <- data.table::data.table(region = paste0("prom:", genes$gene_id), kind = "promoter", chr = genes$chr,
                                 start = pmax(1, tss - promoter_bp), end = tss + promoter_bp)
  bins <- list()
  for (part in c("up", "body", "down")) {
    k <- if (part == "body") body_bins else flank_bins
    # upstream = the 5' side on the gene's own strand
    five <- xor(part == "up", genes$strand == "-")
    a <- if (part == "body") genes$start else ifelse(five, genes$start - flank_bp, genes$end + 1)
    b <- if (part == "body") genes$end else ifelse(five, genes$start - 1, genes$end + flank_bp)
    w <- (b - a + 1) / k
    off <- if (part == "up") 0 else if (part == "body") flank_bins else flank_bins + body_bins
    for (j in seq_len(k)) {
      s <- floor(a + (j - 1) * w); e <- floor(a + j * w) - 1
      idx <- ifelse(genes$strand == "+", j, k - j + 1)        # bin order along the gene's strand
      bins[[length(bins) + 1]] <- data.table::data.table(gene = genes$gene_id, bin = off + idx, chr = genes$chr, start = pmax(1, s), end = pmax(1, e))
    }
  }
  bins <- data.table::rbindlist(bins)
  bins <- bins[bins$end >= bins$start]
  prof <- data.table::data.table(region = paste0("bin:", bins$gene, ":", bins$bin), kind = "bin", chr = bins$chr, start = bins$start, end = bins$end)
  data.table::rbindlist(list(body, prom, prof))
}

# Sum mc and cov of a chunk of calls into regions, per context group
aggregate_regions <- function(dt, regions_gr, region_ids) {
  if (!nrow(dt) || is.null(regions_gr)) return(NULL)
  q <- GenomicRanges::GRanges(dt$chr, IRanges::IRanges(dt$pos, dt$pos))
  h <- GenomicRanges::findOverlaps(q, regions_gr, ignore.strand = TRUE)
  if (!length(h)) return(NULL)
  qi <- S4Vectors::queryHits(h); si <- S4Vectors::subjectHits(h)
  a <- data.table::data.table(region = region_ids[si], group = dt$group[qi], mc = dt$mc[qi], cov = dt$cov[qi])
  a[!is.na(a$group), .(mc = sum(as.numeric(mc)), cov = sum(as.numeric(cov))), by = .(region, group)]
}

# One pass over one sample's calls. Returns the CpG sites (strands merged), the genome-wide totals per context,
# the spike-in totals and the region sums. chunk_lines lines are read at a time.
read_sample_calls <- function(path, format = "auto", genome = NULL, regions = NULL, ref_names = character(0),
                              chromosomes = character(0), chunk_lines = 2e6, log = log_info) {
  if (identical(format, "auto")) format <- detect_format(path)
  if (is.na(format)) stop("Cannot tell the format of ", basename(path), ": set calls_format (bismark_cx, bismark_cov or allc).")
  regions_gr <- if (!is.null(regions)) GenomicRanges::GRanges(regions$chr, IRanges::IRanges(regions$start, regions$end)) else NULL
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  cg <- list(); ctx_tot <- list(); spike <- c(mc = 0, cov = 0); reg <- list(); offset <- NULL; n_lines <- 0
  need_ctx <- NULL
  repeat {
    lines <- readLines(con, n = chunk_lines, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[!startsWith(lines, "#") & nzchar(lines)]
    if (!length(lines)) next
    n_lines <- n_lines + length(lines)
    dt <- parse_block(lines, format)
    dt$chr <- harmonise_chr(dt$chr, ref_names)
    sp <- is_spike_in(dt$chr)
    if (any(sp)) { spike <- spike + c(sum(as.numeric(dt$mc[sp])), sum(as.numeric(dt$cov[sp]))); dt <- dt[!sp] }
    if (length(chromosomes)) dt <- dt[dt$chr %in% chromosomes]
    if (!nrow(dt)) next
    if (is.null(need_ctx)) need_ctx <- format == "bismark_cov" || !any(nchar(dt$context) == 3 & dt$context != "CHG" & dt$context != "CHH")
    if (need_ctx && !is.null(genome)) {
      if (is.null(offset)) { offset <- if (format == "allc") detect_offset(dt, genome) else 0L
        if (offset) log("positions are 0-based: shifted by 1") }
      dt <- fill_context(dt, genome, offset)
      if (offset) dt$pos <- dt$pos + offset
    }
    dt$group <- context_group(dt$context)
    # genome-wide totals per context
    ctx_tot[[length(ctx_tot) + 1]] <- dt[!is.na(dt$context), .(mc = sum(as.numeric(mc)), cov = sum(as.numeric(cov)), n = .N), by = context]
    # CpG sites, strands merged (the - strand C of a CpG is one base after the + strand C)
    c1 <- dt[dt$group %in% "CG"]
    if (nrow(c1)) {
      c1$site <- ifelse(c1$strand == "-", c1$pos - 1L, c1$pos)
      cg[[length(cg) + 1]] <- c1[, .(mc = sum(mc), cov = sum(cov)), by = .(chr, pos = site)]
    }
    if (!is.null(regions_gr)) { a <- aggregate_regions(dt, regions_gr, regions$region); if (!is.null(a)) reg[[length(reg) + 1]] <- a }
    log(sprintf("  %s: %s lines read", basename(path), format(n_lines, big.mark = ",")))
  }
  sum_by <- function(l, by) if (length(l)) data.table::rbindlist(l)[, lapply(.SD, sum), by = by] else NULL
  list(format = format, offset = offset %||% 0L, contexts_from_genome = isTRUE(need_ctx) && !is.null(genome),
       contexts_missing = isTRUE(need_ctx) && is.null(genome), n_lines = n_lines,
       cg = sum_by(cg, c("chr", "pos")), contexts = sum_by(ctx_tot, "context"), spike_in = spike,
       regions = sum_by(reg, c("region", "group")))
}
