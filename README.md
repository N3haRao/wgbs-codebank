# WGBS code bank

Tested R and command-line steps for **whole-genome bisulfite sequencing (WGBS)**: from reads (or existing methylation calls) to methylation levels in every context (**mCG, mCA, mCT, mCC**), profiles across genes, sample QC and **differentially methylated regions**. Written for mouse and human brain studies, where neurons carry high non-CpG (mostly mCA) methylation. Works for any genome that has a FASTA file and a GTF.

It is one of the lab's code banks behind the PoleStarAI site (with [rnaseq-codebank](https://github.com/N3haRao/rnaseq-codebank) and [msi-codebank](https://github.com/N3haRao/msi-codebank)). Every step can also be run by hand.

## What it does

| Step | What | Main outputs |
|---|---|---|
| W01 validate inputs | checks the sample sheet, files, formats, tools; picks control and case | `validation_report.json` |
| W02 trim | Trim Galore (adapters, quality) | `trimming_summary.csv` |
| W03 align | Bismark (bowtie2), duplicate removal | `alignment_summary.csv`, BAMs |
| W04 call methylation | Bismark methylation extractor, every context; M-bias | cytosine reports, `figures/mbias.png` |
| W05 levels and QC | mCG, mCA, mCT, mCC per sample and per trinucleotide; CpG coverage; conversion from the lambda spike-in | `samples_qc.csv`, `figures/global_levels.png`, `trinucleotide_levels.png`, `cpg_coverage.png` |
| W06 profiles | mCG and mCA across genes: 2 kb upstream, scaled gene body, 2 kb downstream; gene-body and promoter levels per gene | `figures/profile_CG.png`, `profile_CA.png`, `genes_levels.csv` |
| W07 samples | PCA and correlation of CpG methylation | `figures/pca.png`, `correlation.png` |
| W08 differential | DSS: DMRs and single CpGs between the groups, with genes; per-gene test of gene-body mCA | `dmrs.csv`, `genes_ch_test.csv`, `figures/dmr_*.png`, `genes_ch_volcano.png` |
| W09 report | plain summary, methods text, figure legends | `report.md`, `methods.md` |

W02–W04 run only when the inputs are FASTQ files. Every figure is saved as PNG and PDF, with the numbers behind it as CSV.

## Inputs

A sample sheet (TSV or CSV), one row per sample, and a config file:

```
sample_id   group    fastq_1                   fastq_2
wt_1        WT       fastq/wt_1_R1.fq.gz        fastq/wt_1_R2.fq.gz
...
```

or, from existing methylation calls (one file per sample):

```
sample_id   group    calls
neuron_1    neuron   calls/neuron_1.CX_report.txt.gz
```

Accepted call files: Bismark CX / cytosine reports, Bismark `.cov` (CpG only), and allc files (e.g. GEO data of the Ecker lab). Format and 0- or 1-based positions are detected automatically. Give the genome FASTA too and the sequence context (CA, CT, CC) is read from it when a file lacks it.

```yaml
# wgbs.yaml
sample_sheet: samples.tsv
genome_fasta: /data/genomes/mm10/mm10.fa
gtf_file: /data/genomes/mm10/genes.gtf
control: WT
case: KO
```

Relative paths in the sheet are read from the sheet's folder. Add an unmethylated lambda spike-in (a contig named `lambda` or `L`) to the genome to measure bisulfite conversion.

## Run

```bash
export PATH=$COPILOT_HOME/envs/wgbs/bin:$PATH      # tools from install/install_wgbs.sh
Rscript scripts/run_wgbs.R --config wgbs.yaml
Rscript scripts/run_wgbs.R --config wgbs.yaml --set "chromosomes=chr19"           # a quick look at one chromosome
Rscript scripts/run_wgbs.R --based_on runs/<earlier run> --steps 8-9 --set "dmr_delta=0.2"   # rerun the comparison only
```

Each run gets its own folder under `runs/` with every step's outputs, logs, the parameters used (`params.yaml`) and `provenance.json` (versions, input checksums). All parameters, with explanations, are in `config/default_params.yaml`.

## Install

```bash
install/install_wgbs.sh            # conda environment at $COPILOT_HOME/envs/wgbs
PATH=$COPILOT_HOME/envs/wgbs/bin:$PATH Rscript tests/run_tests.R
```

## Tests

`tests/run_tests.R` (about 3 minutes) simulates bisulfite read pairs from a small genome with genes, CpG islands, 10 planted DMRs and gene-body mCA in one group, and checks that the whole pipeline finds them (all 10, right direction, none elsewhere), gets 99.5% conversion from the spike-in, and gives the same answers from cytosine reports and `.cov` files. With `WGBS_TEST_LISTER=<folder>` it also runs on Lister et al. 2013 mouse frontal cortex (chromosome 19, NeuN+ neurons vs NeuN− glia; GEO GSE47966): neurons have about 3 times the mCA of glia (5.0% vs 1.6%), and gene-body mCA differences are all higher in neurons.

## Methods and references

See [docs/METHODS.md](docs/METHODS.md).

## License

MIT. The tools it runs have their own licenses (Bismark, bowtie2 GPL-3; DSS GPL; bsseq Artistic-2.0).
