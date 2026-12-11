# Differential gene expression analysis for poly(A) RNA-seq libraries.
# Fit one assay arm at a time using DESeq2 (~ condition).
# Arguments: profile counts.tsv genes.tsv design.tsv numerator denominator baseline output.tsv
a <- commandArgs(trailingOnly = TRUE)
if (identical(a, "--help") || identical(a, "-h")) {
    cat("Usage: Rscript 02_deseq2_analysis.R PROFILE counts.tsv genes.tsv design.tsv NUM DEN BASE output.tsv\n",
        "  PROFILE    : 'reporter' or 'endogenous'\n",
        "  counts.tsv : raw gene count matrix with column 'gene_id' and one column per library\n",
        "  genes.tsv  : gene annotation table with columns 'gene_id' and 'gene_name'\n",
        "  design.tsv : sample table with columns 'library' and 'condition' (3 replicates per condition)\n",
        "  NUM, DEN   : contrast numerator and denominator conditions\n",
        "  BASE       : reference level for the DESeq2 condition factor\n",
        "  output.tsv : output TSV path (BH-adjusted P values, alpha = 0.05, |log2FC| > 1)\n",
        sep = "")
    quit(status = 0)
}
suppressPackageStartupMessages(library(DESeq2))
if (length(a) != 8) stop("Expected 8 arguments: profile counts.tsv genes.tsv design.tsv numerator denominator baseline output.tsv")
profile <- match.arg(a[1], c("reporter", "endogenous"))
read_input <- function(path, col_classes = NA) {
    read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = col_classes)
}
counts <- read_input(a[2], col_classes = c(gene_id = "character"))
genes <- read_input(a[3], col_classes = c(gene_id = "character", gene_name = "character"))
design <- read_input(a[4], col_classes = c(library = "character", condition = "character"))
num <- a[5]
den <- a[6]
base <- a[7]

stopifnot(all(c("library", "condition") %in% names(design)),
          all(c("gene_id", "gene_name") %in% names(genes)), "gene_id" %in% names(counts),
          !anyDuplicated(genes$gene_id), !anyDuplicated(counts$gene_id),
          !anyDuplicated(design$library), !anyDuplicated(names(counts)),
          all(design$library %in% names(counts)), num != den,
          all(c(num, den, base) %in% design$condition), all(table(design$condition) == 3))
rownames(counts) <- counts$gene_id
host <- as.matrix(counts[startsWith(counts$gene_id, "ENSG"), design$library, drop = FALSE])
stopifnot(is.numeric(host), all(is.finite(host)), all(host >= 0), all(host == floor(host)))
libsize <- colSums(host)
stopifnot(all(libsize > 0), all(rownames(host) %in% genes$gene_id))
symbols <- genes$gene_name[match(rownames(host), genes$gene_id)]
exclude <- if (profile == "reporter") "UBC" else c("UBC", "RNU6-1")
cpm <- sweep(host, 2, libsize / 1e6, "/")
expressed <- function(group) rowSums(cpm[, design$condition == group, drop = FALSE] >= 1) == 3
keep <- !(symbols %in% exclude) & rowSums(host >= 10) >= 3 & (expressed(num) | expressed(den))
rownames(design) <- design$library
# Encode condition labels as syntactically safe factor levels.
labels <- unique(design$condition)
code <- setNames(sprintf("g%02d", seq_along(labels)), labels)
design$condition <- relevel(factor(unname(code[design$condition])), ref = code[[base]])
dds <- DESeqDataSetFromMatrix(host[keep, , drop = FALSE], design, ~ condition)
dds <- DESeq(dds, quiet = TRUE)
if (profile == "reporter" && den == base) {
    coefficient <- paste0("condition_", code[[num]], "_vs_", code[[den]])
    r <- as.data.frame(results(dds, name = coefficient, alpha = 0.05))
} else {
    contrast <- c("condition", code[[num]], code[[den]])
    r <- as.data.frame(results(dds, contrast = contrast, alpha = 0.05))
}
out <- data.frame(gene_id = rownames(r), r, check.names = FALSE)
out <- out[order(out$padj, out$pvalue, out$gene_id, na.last = TRUE), ]
out$direction <- ifelse(is.na(out$padj), NA_character_,
    ifelse(out$padj < 0.05 & out$log2FoldChange > 1, "up",
    ifelse(out$padj < 0.05 & out$log2FoldChange < -1, "down", "other")))
write.table(out, a[8], sep = "\t", quote = FALSE, row.names = FALSE)
