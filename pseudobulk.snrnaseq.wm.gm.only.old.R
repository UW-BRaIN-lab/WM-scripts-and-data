#Pseudobulk DE

library(Seurat)
library(ggplot2)
library(ggrastr)
library(dplyr)
library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(viridisLite)

data <- readRDS("C:/Users/josep/Documents/Revisions Figures MSI/Omics Datasets/ols.cca.integrated.by.tissueoforigin.wm.gm.dlpfc.counts.md.aligned.res.0.1.rds")


md <- data[[]]

table(md$Donor) #well ID has duplicates
data$Donor[data$Donor =="B2"] <- "A8" #well A8 and B2 are same donor, two runs

table(md$Group, md$X10x.sample.well.ID)
ols <- data


#snrnaseq pseudobulk - donor level, by ADNC status
#Merging all OLs together
#Comparisons are WM vs. GM, and ADNC 0-3

ols$Unique.Group <- paste0(ols$Donor, "_", ols$ADNC, "_", ols$Tissue)
table(ols$Unique.Group)
# Aggregate raw counts by donor_id and region
pseudo_bulk <- AggregateExpression(
  ols,
  assays = "RNA",
  return.seurat = F,
  group.by = c("Unique.Group"),
  slot = "counts"
)

# Extract the count matrix
counts_matrix <- pseudo_bulk$RNA

# Create metadata from the column names of the aggregated matrix
sample_names <- colnames(counts_matrix)
meta_df <- data.frame(
  sample = sample_names,
  Donor = sapply(strsplit(sample_names, "-"), `[`, 1),
  ADNC = sapply(strsplit(sample_names, "-"), `[`, 2),
  Tissue = sapply(strsplit(sample_names,"-"), `[`, 3),
  row.names = sample_names
)

# Convert variables to factors and set WM as the reference level
meta_df$Donor <- factor(meta_df$Donor)
meta_df$ADNC <- factor(meta_df$ADNC, levels = c("0", "1", "2", "3"))
meta_df$Tissue <- factor(meta_df$Tissue, levels = c("WM", "GM"))
meta_df$Tissue.ADNC <-paste0(meta_df$Tissue, meta_df$ADNC)
#above - set ADNC 0 as baseline, and WM as baseline
# Initialize DESeq2 dataset - wm vs. gm by ADNC status 
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_matrix), # Ensure integer counts
  colData = meta_df,
  design = ~ Tissue.ADNC
)

# Filter out lowly expressed genes across samples
#keep <- rowSums(counts(dds) >= 10) >= 3
#dds <- dds[keep, ]

# Run differential expression
dds <- DESeq(dds)

# Extract results comparing groups





resw01 <- results(dds, contrast = c("Tissue.ADNC", "WM0", "WM1"))
resw01 <- resw01[order(resw01$padj), ]
write.csv(resw01, "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/snrna.wm.gm.pseudobulk.by.donor.notpaired.wm0.vs.wm1.de.csv")

# 1. Define your groups and output directory
groups <- c("WM0", "WM1", "WM3", "GM0", "GM1", "GM2", "GM3")
out_dir <- "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/test"

# 2. Generate all 21 unique pairs
pairs <- combn(groups, 2)

# Helper to build your shorthand suffix (e.g., WM0 + WM1 -> "w01", WM0 + GM0 -> "wg00")
make_suffix <- function(x, y) {
  t1 <- tolower(substr(x, 1, 1))
  n1 <- substr(x, 3, 3)
  t2 <- tolower(substr(y, 1, 1))
  n2 <- substr(y, 3, 3)
  
  if (t1 == t2) {
    paste0(t1, n1, n2)
  } else {
    paste0(t1, t2, n1, n2)
  }
}

# Helper to convert group codes to readable labels (e.g., "WM0" -> "WM ADNC0")
format_label <- function(g) {
  paste0(substr(g, 1, 2), " ADNC", substr(g, 3, 3))
}

# 3. Single loop to run DESeq2 contrasts, export CSVs, subset target genes, and clean columns
clean_list <- list()

for (i in seq_len(ncol(pairs))) {
  x <- pairs[1, i]
  y <- pairs[2, i]
  suffix <- make_suffix(x, y)
  
  # --- Step A: Run DESeq2 contrast and sort by adjusted p-value ---
  res <- results(dds, contrast = c("Tissue.ADNC", x, y))
  res <- res[order(res$padj), ]
  
  # Save full result object (e.g., resw01, reswg00)
  assign(paste0("res", suffix), res, envir = .GlobalEnv)
  
  # Export full sorted table to CSV
  file_name <- paste0(
    "snrna.wm.gm.pseudobulk.by.donor.notpaired.",
    tolower(x), ".vs.", tolower(y), ".de.csv"
  )
  write.csv(as.data.frame(res), file = file.path(out_dir, file_name))
  
  # --- Step B: Subset to target genes and format clean table ---
  genes_sub <- as.data.frame(res[rownames(res) %in% genes, ])
  assign(paste0("genes.", suffix), genes_sub, envir = .GlobalEnv)
  
  comp_label <- paste0(format_label(x), " vs. ", format_label(y))
  
  clean_df <- genes_sub |>
    select(
      !!paste0(comp_label, " Avg.Log2FC") := log2FoldChange,
      !!paste0(comp_label, " lfcSE") := lfcSE,
      !!paste0(comp_label, " adj. p value") := padj
    ) |>
    rownames_to_column(var = "Gene")
  
  # Save cleaned table object (e.g., clean.w01, clean.wg00) and store in list
  assign(paste0("clean.", suffix), clean_df, envir = .GlobalEnv)
  clean_list[[suffix]] <- clean_df
}

#merge into one data frame
all_clean_merged <- Reduce(function(a, b) full_join(a, b, by = "Gene"), clean_list)

write.csv(all_clean_merged, "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/snrna.wm.gm.ols.pseudobulk.by.donor.figure5.genes.adnc.de.csv")

#heatmap of log2fc and pvalues 
mat.lfc <- all_clean_merged |>
  select(Gene, ends_with("Avg.Log2FC"))

mat.pval <- all_clean_merged|>
  select(Gene, ends_with("adj. p value"))
mat.lfc <- mat.lfc %>% column_to_rownames(var="Gene")
mat.pval <- mat.pval %>% column_to_rownames(var="Gene")

mat.lfc <- -mat.lfc

# Convert p-values to symbols
mat.pval <- as.matrix(mat.pval)
storage.mode(mat.pval) <- "numeric"

p.symbols <- symnum(
  mat.pval,
  corr = FALSE,
  na = FALSE,
  cutpoints = c(0, 1e-70, 1e-60, 1e-50, 1e-40, 1e-30, 1e-20, 1e-15, 1e-10, 1e-5, 0.01, 1),
  symbols = c("^^^^^","^^^^","^^^","^^", "^", "*****", "****", "***", "**", "*", "ns")
)

p.symbols <- matrix(
  as.character(p.symbols), 
  nrow = nrow(mat.pval), 
  ncol = ncol(mat.pval), 
  dimnames = dimnames(mat.pval)
)


matrix.genes <- rownames(mat.lfc)
keep <- genes[(genes %in% matrix.genes)]
keep <- rev(keep)

# 1. Automatically calculate the symmetric limit (mimics ComplexHeatmap's default)
abs_vals <- abs(mat.lfc[!is.na(mat.lfc)])
q <- if (length(unique(abs_vals)) < 100) max(abs_vals) else quantile(abs_vals, 0.99)

# 2. Create the zero-centered color mapping function
col_fun <- colorRamp2(c(-q, 0, q), c("#542788", "white", "#B35806"))

Heatmap(
  mat.lfc,
  name = "log2FC",
  col = col_fun,
  cluster_rows = FALSE,        # Turn off row clustering
  row_order = rev(keep),   # Enforce your custom gene order
  cluster_columns = FALSE,     # Keep your 3 conditions in order
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(p.symbols[i, j], x, y, gp = gpar(fontsize = 12, col = "black"))
  }
)

