# Changelog

## v0.1.2 (2026-12-24)

- **Releases go through the website's check, like the RNA-seq code bank:** `scripts/release.sh 0.1.3` checks that
  the version agrees in R/utils.R, manifest/tools.yaml and this CHANGELOG, runs tests/run_tests.R, tags the release
  (with who released it) and starts the website's release check. The site keeps the version it uses
  ($COPILOT_HOME/wgbs-codebank-live) until the person who released it runs
  `$COPILOT_HOME/copilot/ops/release approve v0.1.3 --bank wgbs`. See docs/RELEASING.md. No change to any analysis.

## v0.1.1 (2026-12-24)

- The prepared Bismark genome is cached per FASTA file (name plus a key of its path, size and date) and only used once
  its preparation finished, so two genomes with the same file name (e.g. `genome.fa`) no longer share an index.

## v0.1.0 (2026-12-24)

First version.

- From FASTQ: Trim Galore, Bismark (bowtie2) alignment, PCR-duplicate removal, methylation calls in every context, M-bias.
- From existing calls: Bismark CX / cytosine reports, Bismark .cov, and allc files (Lister/Ecker lab, 0- or 1-based positions detected); trinucleotide context filled in from the genome when a file lacks it.
- Global levels per sample: mCG, mCA, mCT, mCC (or mCHG / mCHH), per trinucleotide; CpG coverage; bisulfite conversion from the lambda spike-in.
- Profiles (line plots) of mCG and mCA across genes (upstream, scaled gene body, downstream); gene-body and promoter levels per gene.
- PCA and correlation of samples.
- DSS: DMLs and DMRs (CpG) between two groups, annotated with genes; per-gene test of gene-body mCA.
- Report, methods text, figure index, provenance.
- Tests: synthetic bisulfite reads with planted DMRs (FASTQ, cytosine-report and .cov inputs) and, optionally, Lister et al. 2013 mouse frontal cortex neurons vs glia (chromosome 19).
