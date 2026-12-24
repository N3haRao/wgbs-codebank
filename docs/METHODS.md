# Methods

## Reads to methylation calls (FASTQ inputs)

- **Trimming.** Trim Galore (cutadapt) removes adapters and low-quality ends (Phred < 20) and drops reads shorter than 20 bp. Optional fixed clipping of read ends (`clip_r1`, `clip_r2`, ...) when M-bias shows biased ends.
- **Alignment.** Bismark aligns the in-silico converted reads with bowtie2 to the converted genome (directional libraries by default; `non_directional: true` for PBAT and some single-cell protocols). The genome is prepared once and cached.
- **Duplicates.** `deduplicate_bismark` removes PCR duplicates (`deduplicate: false` for RRBS).
- **Calls.** `bismark_methylation_extractor --comprehensive --cytosine_report --CX` writes methylated and unmethylated read counts for every cytosine with its context. Overlapping parts of read pairs are counted once (`--no_overlap`). M-bias (methylation along the read) is plotted for checking.

## Methylation levels

For each sample and sequence context, the level is methylated reads over all reads at the cytosines of that context (the weighted mean; Schultz et al. 2012). Contexts: CpG (both strands of a CpG combined), and non-CpG split by the following base: **mCA** (CAA, CAC, CAG, CAT), **mCT** and **mCC**, plus each trinucleotide. When the calls have no trinucleotide (e.g. Bismark `.cov`) and no genome is given, CHG and CHH are reported instead.

Bisulfite conversion is 1 minus the methylation level of the unmethylated lambda spike-in. Samples below 99% (`min_conversion`) are flagged: unconverted Cs look like methylation and inflate non-CpG levels in particular.

## Profiles across genes

Genes (protein-coding by default, at least 2 kb) from the GTF; each gene body is scaled to 20 bins, and 2 kb upstream and downstream are split into 10 bins each, oriented by strand. The level of a bin is the summed methylated reads over the summed reads of all genes in it. In neurons, mCA builds up over gene bodies (Lister et al. 2013; Gabel et al. 2015); mCG dips at the TSS. Gene-body and promoter (TSS ± 1 kb) levels are also given per gene.

## Sample structure

PCA of the 10,000 most variable CpGs among those with at least 5 reads in every sample, and Pearson correlation of all such CpGs. A sample whose closest neighbour is in another group is flagged.

## Differential methylation

DSS (Feng et al. 2014; Wu et al. 2015; Park & Wu 2016) models read counts at each CpG with a beta-binomial distribution, shrinks the dispersion across sites, smooths levels over neighbouring CpGs (500 bp; recommended for WGBS, which has few reads per site) and compares the groups with a Wald test. CpGs must be covered in at least half the samples of each group.

- **DMRs** (`callDMR`): CpGs with p < 1e-5 joined into regions with at least 3 CpGs, 50 bp and a mean difference of at least 10 percentage points; regions closer than 100 bp are merged. Each DMR is annotated with promoters and gene bodies it overlaps, and the nearest gene.
- **Single CpGs** (`callDML`): p < 0.001 and a difference of at least 10 points.
- **Gene-body mCA.** mCA levels are small (a few percent) and spread over whole gene bodies, so they are tested per gene: methylated and total CA reads are summed over each gene body and compared with the same beta-binomial model without smoothing. Genes with at least 200 CA reads in every sample; FDR < 0.05 and a difference of at least 1 point.

At least 2 samples per group are needed; 3 or more are recommended.

## References

- Krueger F, Andrews SR (2011). Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics* 27:1571–1572.
- Langmead B, Salzberg SL (2012). Fast gapped-read alignment with Bowtie 2. *Nat Methods* 9:357–359.
- Feng H, Conneely KN, Wu H (2014). A Bayesian hierarchical model to detect differentially methylated loci from single nucleotide resolution sequencing data. *Nucleic Acids Res* 42:e69.
- Wu H, Xu T, Feng H, et al. (2015). Detection of differentially methylated regions from whole-genome bisulfite sequencing data without replicates. *Nucleic Acids Res* 43:e141.
- Park Y, Wu H (2016). Differential methylation analysis for BS-seq data under general experimental design. *Bioinformatics* 32:1446–1453.
- Hansen KD, Langmead B, Irizarry RA (2012). BSmooth: from whole genome bisulfite sequencing reads to differentially methylated regions. *Genome Biol* 13:R83 (bsseq).
- Schultz MD, Schmitz RJ, Ecker JR (2012). 'Leveling' the playing field for analyses of single-base resolution DNA methylomes. *Trends Genet* 28:583–585.
- Lister R, Mukamel EA, Nery JR, et al. (2013). Global epigenomic reconfiguration during mammalian brain development. *Science* 341:1237905 (GEO GSE47966; test data).
- Gabel HW, Kinde B, Stroud H, et al. (2015). Disruption of DNA-methylation-dependent long gene repression in Rett syndrome. *Nature* 522:89–93.
