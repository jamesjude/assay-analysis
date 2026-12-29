# Assay Analysis Scripts

The [demo](#demo) measures editing efficiency at the endogenous **SEPHS2-2** site using three biological replicates from Supplementary Table S4b. The FASTQ files and amplicon references are included. [Using your own data](#using-your-own-data-or-full-public-datasets) covers all four analysis scripts.

## System requirements and installation

The demo uses Bash, Python 3.10 or later, minimap2 and standard shell utilities (`cat`, `diff`, `dirname`, `mkdir`, `mktemp` and `rm`). No Python packages, genome download, GPU or special hardware are required. Use a writable checkout and temporary directory.

We tested on macOS 27.2 (26B123, arm64), Apple M3 with 8 CPU cores and 24 GiB RAM, Bash 3.2.57, Python 3.12.16 and minimap2 2.30-r1287. Use this minimap2 version to reproduce the alignments. Python 3.14.3 also passed on the same desktop.

With [Conda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/index.html) initialized in Bash, run the following from the repository root.

```bash
conda create -y -n amplicon-demo --override-channels -c conda-forge -c bioconda \
  --strict-channel-priority python=3.12 minimap2=2.30
conda activate amplicon-demo
python3 -V
minimap2 --version
```

Allow **about half a minute** for installation on a similar connection. A clean install with Conda 26.1.0 and an empty package cache took 22.81 s, including 32.0 MB of downloads. This excludes installing Conda and downloading the repository.

## Demo

```bash
bash demo/run_demo.sh
```

The command processes all three replicates offline. It writes a fresh `demo/output/run.*` directory and compares every result byte for byte with [demo/expected_output](demo/expected_output/). Success prints `PASS: all 5 files match demo/expected_output`. A failed command, missing file, extra file or difference returns a nonzero exit code.

**Runtime.** On the desktop above, three consecutive runs took 1.579, 1.544 and 1.449 seconds (median **1.544 s**), including alignment, counting and file comparison.

### Expected editing efficiency

| Replicate | Sample | SRA run | Input reads | Eligible reads | Expected junction | Editing (%) |
|---|---|---|---:|---:|---:|---:|
| 1 | RS26B-S006 | [SRR42291547](https://www.ncbi.nlm.nih.gov/sra/SRR42291547) | 4,163 | 3,865 | 228 | 5.899094 |
| 2 | RS26B-S003 | [SRR42291658](https://www.ncbi.nlm.nih.gov/sra/SRR42291658) | 3,408 | 3,096 | 167 | 5.394057 |
| 3 | RS26B-S016 | [SRR42291600](https://www.ncbi.nlm.nih.gov/sra/SRR42291600) | 3,879 | 3,575 | 266 | 7.440559 |

The **mean editing efficiency is 6.244570%**. For each replicate, the demo divides the number of reads assigned to the expected target–donor junction (`Product_ref_j60`) by all eligible reads and multiplies by 100. It averages the three unrounded percentages with equal weight.

[replicates.tsv](demo/expected_output/replicates.tsv) reports the counts and percentages. [mean.tsv](demo/expected_output/mean.tsv) gives the group mean. The per-sample JSON files for [RS26B-S006](demo/expected_output/RS26B-S006.json), [RS26B-S003](demo/expected_output/RS26B-S003.json) and [RS26B-S016](demo/expected_output/RS26B-S016.json) contain the counts for each reference.

### Run one replicate

From the repository root, run the following commands to calculate the first replicate and compare its JSON output with the supplied result.

```bash
a=demo/inputs/amplicon
work=$(mktemp -d)
echo "$work"
python3 demo/filter_amplicons.py "$a/RS26B-S006.fastq.gz" "$a/classes.fa" > "$work/spanning.fastq"
python3 01_amplicon_quant.py competitive "$work/spanning.fastq" "$a/classes.fa" \
  --max-softclip 49 --indel-window 51:82 --min-deletion-count 2 > "$work/RS26B-S006.json"
diff demo/expected_output/RS26B-S006.json "$work/RS26B-S006.json"
python3 - "$work/RS26B-S006.json" <<'PYTHON'
import json
import sys
from pathlib import Path

result = json.loads(Path(sys.argv[1]).read_text())
rate = 100 * result["by_reference"]["Product_ref_j60"] / result["eligible"]
print(f"{rate:.6f}%")
PYTHON
```

[classes.fa](demo/inputs/amplicon/classes.fa) contains the native SEPHS2 amplicon, five target–donor junctions and ten deletion products. `jN` denotes a junction after N target bases and `dN` a deletion of N bases. [filter_amplicons.py](demo/filter_amplicons.py) keeps primary alignments spanning at least 30 reference bases on each side of the modeled junction. For the native amplicon the boundary is after base 60.

[01_amplicon_quant.py](01_amplicon_quant.py) then applies the soft-clipping and deletion filters shown above. All retained classes contribute to `eligible`. The demo uses `by_reference["Product_ref_j60"]` for the expected junction. The JSON fields `product` and `product_percent` combine all five junctions.

The three [Nanopore FASTQ files](demo/inputs/amplicon/) come from [BioProject PRJNA1572690](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1572690). They preserve the original read order, UUIDs, sequences and quality scores. SRA Toolkit 3.4.1 with `fastq-dump --origfmt` retains the read names used by minimap2 to resolve ties.

## Using your own data or full public datasets

The remaining sections describe command-line use with independently prepared inputs. Full sequencing runs are available under [PRJNA1572690](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1572690). Supplementary Tables S4a and S4b map RNA-seq and amplicon runs to sample groups, respectively.

| Script | Inputs | Results |
|---|---|---|
| [01_amplicon_quant.py](01_amplicon_quant.py) | Long-read FASTQ and a motif or reference FASTA, or aligned SAM/BAM | JSON counts and fractions for exact motifs, competing references or overlapping deletions |
| [02_deseq2_analysis.R](02_deseq2_analysis.R) | Raw gene counts, gene annotation and library design | DESeq2 Wald tests, adjusted P values and direction per gene |
| [03_rna_variant_analysis.py](03_rna_variant_analysis.py) | Reverse-stranded paired-end BAMs, reference FASTA and optional BED masks | A>G and T>C candidates, per-library counts and pooled-read differential tests |
| [04_chimeric_junctions.py](04_chimeric_junctions.py) | Passed Arriba calls, oriented construct ends, construct FASTA and, for reporter calls, host flanks | Split-read support by host site and recurrence across libraries |

### Environment for all four scripts

For the full set of analyses, create this environment instead. The versions below were tested on the same desktop.

| Component | Tested version | Where it is used |
|---|---|---|
| Python | 3.12.16 | 01, 03 and 04, plus the demo filter |
| pysam | 0.24.1 | BAM input in 01, optional SAM reader in 01, BAM processing in 03 |
| SciPy, NumPy | 1.18.1, 2.5.5 | SciPy Fisher test in 03 and its numerical dependency. The script has a fallback when SciPy is absent. |
| minimap2 | 2.30-r1287 | FASTQ alignment in 01 |
| SAMtools, HTSlib | 1.23.1, 1.23.1 | External commands for BAM processing and pileup in 03 |
| R, Bioconductor, DESeq2 | 4.4.3, [3.20 series](https://bioconductor.org/about/release-announcements/), 1.46.0 | Gene-level analysis in 02 |

The reference R session also loaded SummarizedExperiment 1.36.0, Biobase 2.66.0, MatrixGenerics 1.18.0, matrixStats 1.5.0, GenomicRanges 1.58.0, GenomeInfoDb 1.42.0, IRanges 2.40.0, S4Vectors 0.44.0 and BiocGenerics 0.52.0. The SAMtools version bundled with pysam was 1.24. Script 03 calls the separate SAMtools executable for pileup and preprocessing.

For full sequencing libraries, start with 8–16 CPU cores, 32–64 GiB RAM and local scratch space several times the size of the largest BAM per simultaneous job. Check peak usage on one library before increasing concurrency. Set `TMPDIR` to a writable path without spaces for R.

**Optional and upstream tools.** Only `01 competitive` and FASTQ-based `01 deletion` invoke NanoFilt when `--use-nanofilt` is set (optional version 2.8.0). Example upstream tools include Cutadapt 4.7 for trimming, STAR 2.7.11b for alignment, featureCounts 2.0.6 for gene counts and Arriba 2.5.1 for fusion calls. RNAfold (ViennaRNA 2.4.7) is a separate structure analysis. Install these optional tools separately if needed.

The following installs the dependencies in [requirements.txt](requirements.txt), R, [Bioconductor DESeq2](https://bioconda.github.io/recipes/bioconductor-deseq2/README.html) and the external alignment tools. A clean installation took 90.70 s on the test desktop.

```bash
conda create -y -n assay-full --override-channels -c conda-forge -c bioconda \
  --strict-channel-priority python=3.12 pysam scipy r-base=4.4 \
  bioconductor-deseq2=1.46.0 minimap2=2.30 samtools=1.23
conda activate assay-full
```

```bash
bash --version
python3 -V
python3 -c 'import pysam, scipy.stats, numpy; print(pysam.__version__, scipy.__version__, numpy.__version__)'
Rscript --vanilla -e 'suppressPackageStartupMessages(library(DESeq2)); print(sessionInfo())'
minimap2 --version
samtools --version
```

For tabular inputs, use tab-separated files with a header and the column names below. Omit the header for BED intervals. Substitute your own file paths, identifiers and thresholds in the examples. Run a script or subcommand with `--help` for all options.

### 01 · Amplicons

Choose references and junction coordinates for the assay being analyzed. Supply four-line FASTQ records (`.fastq` or `.fastq.gz`) with equal sequence and quality lengths. Each mode uses a different denominator.

- **motif** takes a nonempty A/C/G/T sequence. It counts each read once if either orientation matches exactly. The denominator is all reads.
- **competitive** aligns against a FASTA with unique identifiers. Use exactly `Unedited_ref` and prefixes `Product_ref_` and `Deletion_ref_`, or set `--unedited-name`, `--product-prefix` and `--deletion-prefix`. Every entry must match a class. The script runs minimap2 with `-ax map-ont --secondary=no`. `raw_by_reference` counts primary mapped reads. `by_reference` applies the optional total `--max-softclip` limit, `--indel-window START:END` (0-based inclusive, deletion references only) and `--min-deletion-count` (default 1 per deletion reference). `eligible` sums retained counts across all classes and is the denominator for both percentages.
- **deletion** accepts `.sam` or `.bam` with reference headers, or FASTQ with `--reference`. For multiple contigs specify `--reference-name`. Count a primary mapped read once if a CIGAR `D` of at least `--min-del` bases (default 1) overlaps the 0-based half-open target interval. The denominator includes all retained primary mapped reads on the selected contig, even if they miss the interval. The length histogram uses the longest qualifying deletion per read.

Both alignment modes accept `--minimap2`, `--threads` (default 4) and optional `--use-nanofilt` (Q ≥ 7, 200–10,000 nt). Read `hits`, `total` and `percent` for motif counts, `product_percent` and `deletion_percent` for competition, or `mapped_reads`, `deletion_reads`, `deletion_percent` and `max_deletion_length_counts` for deletion calls. Percentages with an empty denominator are JSON `null`.

```bash
python3 01_amplicon_quant.py motif reads.fastq.gz TCTTGATTGGATACAT > hits.json
python3 01_amplicon_quant.py competitive reads.fastq.gz classes.fa --threads 4 > products.json
python3 01_amplicon_quant.py deletion aligned.bam --reference-name amplicon \
  --target-start 240 --target-end 280 --min-del 20 > deletions.json
```

### 02 · Differential gene expression

Prepare one assay arm at a time. Convert count-tool exports to these plain tables before use.

| Input | Required content |
|---|---|
| `counts.tsv` | Unique `gene_id` plus one uniquely named column per library. Use nonnegative integer counts. Only IDs starting with `ENSG` enter the host matrix. Each library needs a positive host total. |
| `genes.tsv` | Unique `gene_id` and `gene_name`, covering every host ID with exactly the same version suffix as in the counts |
| `design.tsv` | Unique `library` matching a count column and `condition`. Supply exactly three biological replicates per condition, including any additional baseline group. |

```bash
Rscript --vanilla 02_deseq2_analysis.R reporter counts.tsv genes.tsv design.tsv \
  treated control control results.tsv
```

The final three labels before the output path are numerator, denominator and factor baseline. All must occur in the design and the first two must differ. DESeq2 fits `~ condition` across the design. The reporter profile excludes `UBC` and uses a named coefficient when the denominator is the baseline. The endogenous profile excludes both `UBC` and `RNU6-1`. Other comparisons use a contrast. Both profiles require ≥10 counts in at least three libraries and ≥1 CPM in all three replicates of either compared group, using host totals before exclusions.

Output columns are `gene_id`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj` and `direction`. The script labels `up` or `down` when BH-adjusted P < 0.05 and absolute log2 fold change > 1. Remaining labels are `other` or `NA` for missing adjusted P values.

### 03 · Strand-specific RNA variants

Use matching genome builds, contig names and coordinates across the BAMs, FASTA and masks. For a human analysis, obtain genome FASTA and gene annotation from the same [GENCODE release](https://www.gencodegenes.org/human/). Index the uncompressed FASTA with `samtools faidx genome.fa`. Prepare any masks as tab-delimited BED (`chrom`, `start`, `end`, 0-based half-open, no header, optional `.gz`). Sources can include [dbSNP](https://www.ncbi.nlm.nih.gov/snp/) and [UCSC repeat tracks](https://genome.ucsc.edu/cgi-bin/hgTables). Prepare homopolymer and splice intervals from the matching reference and transcript annotation. Supply mask files explicitly.

1. **prep-bam** accepts coordinate- or name-sorted paired-end BAM. Use reverse-stranded libraries. The script retains same-contig pairs with exact SAM flag sets 83/163 (+ RNA) or 99/147 (− RNA), MAPQ ≥20, aligned query length ≥30, qualities present, no `SA` and `NH=1` if present. Default contigs are `chr1`–`chr22`, `chrX` and `chrY`. It removes duplicates, sets the first and last six aligned query qualities to zero and writes indexed `PREFIX.plus.bam` and `PREFIX.minus.bam`. Adjust `--all-contigs`, `--min-mapq`, `--min-aligned-len`, `--end-mask` and `--threads` as needed.
2. **discover** takes plus then minus BAM. It scans A>G (+) and T>C (−) by pileup. Defaults are base quality ≥30, MAPQ ≥20, depth ≥10, ≥2 alternate reads and alternate fraction ≥0.01 (`--min-bq`, `--min-mapq`, `--min-depth`, `--min-alt`, `--min-level`). `--region` restricts the scan. SNP, homopolymer and general exclusion BEDs apply to both classes. Simple repeats and splice masks apply outside `--alu-bed`. With no Alu file, all sites are non-Alu. Output fields are `site`, `chrom`, `pos` (1-based), `strand`, `ref_count`, `alt_count`, `other_count`, `depth`, `variant_pct` and `repeat_class`.
3. **recount** requires a plain manifest with `group`, `replicate`, `plus_bam` and `minus_bam`. Use each combination of `target` or `control` and 1, 2 or 3 exactly once. BAM paths are relative to the working directory or absolute. Pass one distinct discovery TSV per library, including header-only files. Non-Alu sites require ≥3 alternate reads and ≥10% in ≥2 libraries (`--nonalu-min-alt`, `--nonalu-min-level`, `--nonalu-min-libs`). The script excludes other-base signals of ≥3 reads and ≥1% pooled, or ≥2 reads and ≥5% in a library with depth ≥10. Recount uses the same quality defaults as discovery.
4. **test** accepts the recount TSV (optionally gzipped). It requires a unique `site` key (`chrom:position:+` or `chrom:position:-`) and 12 nonnegative integer columns named `{target,control}_{ref,alt}_{1,2,3}` in all combinations. At least two replicates per group must reach `--min-cov` (default 20 ref + alt reads). A two-sided Fisher test pools all three libraries per group. The separate means use only replicates meeting the depth cutoff. Output fields are `site`, `target_pct`, `control_pct`, `delta_pp` (pooled target minus control, in percentage points), `target_mean_pct`, `control_mean_pct`, `mean_delta_pp`, `p_value`, `padj` and `status` (`increased`, `decreased` or `ns`). Default calls require BH-adjusted P < 0.05 and absolute pooled difference ≥10 percentage points (`--fdr`, `--min-delta-pp`). The unit of this test is the read.

For example, provide `control1.bam` through `control3.bam` and `target1.bam` through `target3.bam`. Replace the mask paths or omit unused options. Use a fresh results directory for each comparison.

```bash
samtools faidx genome.fa
run=$(mktemp -d variants.XXXXXXXX)
printf 'group\treplicate\tplus_bam\tminus_bam\n' > "$run/manifest.tsv"
for group in control target; do
  for rep in 1 2 3; do
    id=$group$rep
    p=$run/$id
    python3 03_rna_variant_analysis.py prep-bam "$id.bam" "$p" --threads 4
    python3 03_rna_variant_analysis.py discover "$p.plus.bam" "$p.minus.bam" \
      --fasta genome.fa --snp-bed snps.bed.gz --homopolymer-bed runs_ge5.bed \
      --exclude-bed excluded.bed --alu-bed alu.bed --simple-repeat-bed repeats.bed \
      --splice-bed splice_pm4.bed > "$p.candidates.tsv"
    printf '%s\t%s\t%s.plus.bam\t%s.minus.bam\n' "$group" "$rep" "$p" "$p" >> "$run/manifest.tsv"
  done
done
python3 03_rna_variant_analysis.py recount --manifest "$run/manifest.tsv" \
  --fasta genome.fa --candidates "$run"/*.candidates.tsv > "$run/counts.tsv"
python3 03_rna_variant_analysis.py test "$run/counts.tsv" > "$run/diff.tsv"
```

### 04 · Chimeric junctions

- Provide one **passed-call TSV per library** with `breakpoint1`, `breakpoint2`, `direction1`, `direction2`, `split_reads1` and `split_reads2`. If present, `sample` must identify one library. Use `contig:position` exactly as called, `upstream` or `downstream`, and nonnegative integer support. The script sums the two split counts and ignores zero support.
- The **endpoint TSV** has `breakpoint` and `direction`. Exactly one side must match a supplied construct endpoint. The **construct FASTA** contains all competing DNA sequences. A host flank of 30 bases matching a construct in either orientation excludes an off-target call.
- **endogenous** additionally requires `fusion_transcript` with a `|` separator and comma-separated `read_identifiers`. Supply 30 unambiguous host bases immediately before the first separator for host side 1 or after the last for side 2. Deduplication uses site, endpoint, sorted identifier list, transcript and support together.
- **reporter** requires `--host-tips` with `host_site` and `sequence`, with one consistent flank of 30 bases (A/C/G/T) per oriented off-target site. This mode does not deduplicate calls by read ID.
- For `3p`, a downstream host direction denotes `+`. For `5p`, upstream denotes `+`. Other valid directions denote `-`. Repeat `--on-target-site contig:position:strand` to separate intended sites before flank filtering. Omit it to treat all retained sites as off-target.

```bash
for rep in 1 2 3; do
  python3 04_chimeric_junctions.py count reporter 5p "calls$rep.tsv" ends.tsv constructs.fa \
    --host-tips tips.tsv --on-target-site chr1:100000:- > "library$rep.json"
done
python3 04_chimeric_junctions.py summarize library1.json library2.json library3.json \
  --min-replicates 3 --min-support 3 > recurrent.json
```

`count` reports `chimeric_split_support` and `support_by_host_site`, plus `on_target_split_support` and `on_target_by_host_site` when requested. Pass distinct JSON files with descriptive basenames to `summarize`. The default minimum is three files. A recurrent off-target site needs at least three split reads in **every supplied file**, with absent sites counted as zero. `all_sites` and `recurrent_sites` preserve support in command-line order.

## License

[MIT License](LICENSE).
