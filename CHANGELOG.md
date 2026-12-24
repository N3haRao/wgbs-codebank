# Changelog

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
