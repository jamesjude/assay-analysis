# Assay Analysis Scripts

Custom bioinformatics scripts for amplicon quantification, differential gene expression, RNA A-to-G variant calling, and chimeric junction analysis.

## Overview

| Script | Purpose |
|---|---|
| `01_amplicon_quant.py` | Long-read amplicon quantification: competitive multi-reference alignment (`competitive`), exact junction motif counting (`motif`), and CIGAR deletion parsing overlapping a target interval (`deletion`). |
| `02_deseq2_analysis.R` | Differential gene expression analysis of poly(A) RNA-seq libraries using `DESeq2` (`~ condition`, Wald test, Benjamini–Hochberg FDR < 0.05 and \|log₂FC\| > 1). |
| `03_rna_variant_analysis.py` | Transcriptome-wide *de novo* A-to-G (A-to-I) RNA variant analysis: BAM deduplication/6-nt end-masking/strand splitting (`prep-bam`), candidate site discovery (`discover`), union recounting (`recount`), and pooled-read two-sided Fisher's exact test with Benjamini–Hochberg FDR (`test`). |
| `04_chimeric_junctions.py` | Quantification of construct–host chimeric junctions from passed Arriba fusion calls (`count`) and replicate-level recurrence calling (`summarize`, ≥3 split reads in all replicates). |

## Requirements

### Python (≥ 3.9)
- `pysam` (required for BAM reading/writing in `03_rna_variant_analysis.py prep-bam` and BAM input in `01_amplicon_quant.py`)
- `scipy` (used for two-sided Fisher's exact tests in `03_rna_variant_analysis.py test`)

### Command-line tools
- Long-read amplicon analysis: `minimap2` (v2.26 or newer), `samtools` (v1.17 or newer), and optionally `NanoFilt` (v2.8.0)
- Short-read RNA-seq analysis: `Cutadapt` (v4.7), `STAR` (v2.7.11b), `featureCounts` (v2.0.6), `Arriba` (v2.5.1), `SAMtools` (v1.22.1), and `ViennaRNA / RNAfold` (v2.4.7)

### R (≥ 4.2)
- `DESeq2` (v1.46.0)

Install Python dependencies:

```bash
pip install -r requirements.txt
```

## Usage

### 1. Long-read amplicon quantification (`01_amplicon_quant.py`)

#### Competitive multi-reference mode (`competitive`)
Aligns long reads (`minimap2 -ax map-ont --secondary=no`) against a custom multi-reference FASTA containing unedited, product, and deletion reference sequences:

```bash
python3 01_amplicon_quant.py competitive sample.fastq.gz references.fasta
```

#### Exact junction motif mode (`motif`)
Counts FASTQ reads containing an exact junction motif or its reverse complement:

```bash
python3 01_amplicon_quant.py motif sample.fastq.gz ACGTACGTACGT
```

#### CIGAR-based deletion mode (`deletion`)
Parses CIGAR deletions (`D`) overlapping a required 0-based half-open target interval `[target_start, target_end)` from an aligned BAM/SAM file, or aligns a FASTQ file directly when `--reference` is supplied:

```bash
# Example coordinates (replace with target-specific 0-based interval)
python3 01_amplicon_quant.py deletion aligned.bam --target-start 260 --target-end 340 --min-del 1

# Directly from FASTQ
python3 01_amplicon_quant.py deletion sample.fastq.gz --reference target.fasta --target-start 260 --target-end 340
```

### 2. Differential gene expression (`02_deseq2_analysis.R`)

Runs `DESeq2` on host `ENSG` raw gene counts for one assay arm under either the `reporter` or `endogenous` profile:

```bash
Rscript 02_deseq2_analysis.R \
  endogenous \
  counts.tsv \
  genes.tsv \
  design.tsv \
  Targeting \
  EV \
  NT \
  deg_results.tsv
```

- `counts.tsv`: tab-delimited raw counts with column `gene_id` and one column per library.
- `genes.tsv`: tab-delimited annotation table with columns `gene_id` and `gene_name`.
- `design.tsv`: tab-delimited metadata with columns `library` and `condition` (3 biological replicates per condition).

### 3. Transcriptome-wide A-to-G variant analysis (`03_rna_variant_analysis.py`)

#### Step 1: BAM filtering, deduplication, 6-nt end-masking, and strand splitting (`prep-bam`)
```bash
python3 03_rna_variant_analysis.py prep-bam sample.Aligned.sortedByCoord.out.bam out/sample --threads 4
```

#### Step 2: Per-sample candidate site discovery (`discover`)
Calls A>G (`+` strand) and T>C (`-` strand) candidate sites (coverage ≥ 10, alternate reads ≥ 2, level ≥ 1%) while filtering known SNPs, homopolymers (≥ 5 bp), Ig/TCR loci, and (for non-Alu sites) simple repeats and ±4 bp splice junctions:

```bash
python3 03_rna_variant_analysis.py discover out/sample.plus.bam out/sample.minus.bam \
  --fasta GRCh38.fa \
  --snp-bed known_snps.bed.gz \
  --homopolymer-bed homopolymers_ge5.bed.gz \
  --exclude-bed ig_tcr.bed \
  --alu-bed alu.bed.gz \
  --simple-repeat-bed simple_repeats.bed.gz \
  --splice-bed splice_pm4.bed.gz > out/sample.candidates.tsv
```

#### Step 3: Union recounting across 3 treatment and 3 control libraries (`recount`)
Applies non-Alu recurrence filtering (≥ 3 alternate reads and ≥ 10% level in ≥ 2 libraries), excludes multiallelic artifacts, and recounts exact per-replicate reference and alternate reads across all six libraries:

```bash
python3 03_rna_variant_analysis.py recount \
  --manifest manifest_6libs.tsv \
  --fasta GRCh38.fa \
  --candidates out/*.candidates.tsv > site_counts.tsv
```

#### Step 4: Differential site test (`test`)
Retains sites with coverage ≥ 20 in at least two of three replicates per group and runs pooled-read two-sided Fisher's exact tests with Benjamini–Hochberg FDR adjustment (`padj < 0.05` and `|delta_pp| ≥ 10`):

```bash
python3 03_rna_variant_analysis.py test site_counts.tsv > variant_diff.tsv
```

### 4. Chimeric junction quantification (`04_chimeric_junctions.py`)

Counts oriented construct–host split-read support per library (`count`, separating optional on-target host sites and excluding sequences matching competing constructs) and calls recurrent sites across replicates (`summarize`, ≥ 3 split reads in every replicate):

```bash
# Single-library counting
python3 04_chimeric_junctions.py count endogenous 3p fusions_rep1.tsv construct_ends.tsv constructs.fasta \
  --on-target-site chr1:100000:+ > rep1.json

# Replicate-level recurrence calling
python3 04_chimeric_junctions.py summarize rep1.json rep2.json rep3.json --min-support 3 > recurrent.json
```

## Data Availability

Associated sequencing datasets are available via the public repository accession reported in the accompanying manuscript.

## License

MIT License (see `LICENSE`).
