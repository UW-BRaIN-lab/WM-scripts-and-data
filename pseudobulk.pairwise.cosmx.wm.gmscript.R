#Pseudobulk DE

library(Seurat)
library(ggplot2)
library(ggrastr)
library(dplyr)
library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(viridisLite)

data <- readRDS("C:/Users/josep/Documents/Revisions Figures MSI/Omics Datasets/cosmx.all.ols.wm.gm.rds")


md <- data[[]]

table(md$Tissue)
table(md$Donor)
data$Run.AD <- paste0(data$Run_Tissue_name, data$AD.Pathology)


df$full_name <- paste(df$first_name, df$last_name, sep = " ")
#cosmx pseudobulk - donor level and cell type aggregation
#Recall 3 slides, 6 donors, 12 samples (6WM, 6GM), OL1-3 on each. So, pseudobulking this way
#Run.AD column is unique to each donor, tissue is wm vs. gm
#need to do paired comparison here since WM and GM are from same donor

# Aggregate raw counts by donor_id and region
pseudo_bulk <- AggregateExpression(
  data,
  assays = "RNA",
  return.seurat = F,
  group.by = c("Run.AD", "Tissue", "Final.Clusters"),
  slot = "counts"
)
sample_names
# Extract the count matrix
counts_matrix <- pseudo_bulk$RNA

# Create metadata from the column names of the aggregated matrix
sample_names <- colnames(counts_matrix)
meta_df <- data.frame(
  sample = sample_names,
  donor_id = sapply(strsplit(sample_names, "_"), `[`, 1),
  region = sapply(strsplit(sample_names, "_"), `[`, 2),
  cluster = sapply(strsplit(sample_names, "_"), `[`, 3),
  row.names = sample_names
)

# Convert variables to factors and set WM as the reference level
meta_df$donor_id <- factor(meta_df$donor_id)
meta_df$region <- factor(meta_df$region, levels = c("WM", "GM"))
meta_df$cluster <- factor(meta_df$cluster, levels=c("OL1", "OL2", "OL3"))

# Initialize DESeq2 dataset with paired design
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_matrix), # Ensure integer counts
  colData = meta_df,
  design = ~ donor_id + cluster
)

# Filter out lowly expressed genes across samples
#keep <- rowSums(counts(dds) >= 10) >= 3
#dds <- dds[keep, ]

# Run differential expression
dds <- DESeq(dds)

# Extract results comparing WM vs GM
res <- results(dds, contrast = c("region", "WM", "GM"))
res_ordered <- res[order(res$padj), ]
write.csv(res_ordered, "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/cosmx.ols.pseudobulk.run.tissue.wm.v.gm.deseq2.PAIRED.de.csv")

#extract results comparing OL1, OL2, OL3
res12 <- results(dds, contrast=c("cluster", "OL1", "OL2"))
res13 <- results(dds, contrast=c("cluster", "OL1", "OL3"))
res23 <- results(dds, contrast=c("cluster", "OL2", "OL3"))

res12.ordered <- res12[order(res12$padj), ]
res13.ordered <- res13[order(res13$padj), ]
res23.ordered <- res23[order(res23$padj), ]

head(res12.ordered)
head(res13.ordered)
head(res23.ordered)

write.csv(res12.ordered, "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/cosmx.ols.pseudobulk.run.tissue.ol1.vs.ol2.deseq2.PAIRED.de.csv")
write.csv(res13.ordered, "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/cosmx.ols.pseudobulk.run.tissue.ol1.vs.ol3.deseq2.PAIRED.de.csv")
write.csv(res23.ordered, "C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/cosmx.ols.pseudobulk.run.tissue.ol2.vs.ol3.deseq2.PAIRED.de.csv")

#subset genes in dot plots/heatmaps
genes.test <- test[test$X %in% genes,]
genes.test <- as.data.frame(genes.test)

clean <- genes.test |>
  select(
    'Gene' = "X",
    'WM vs. GM log2FC' = log2FoldChange,          
    'WM vs. GM lfcSE' = lfcSE,
    'WM vs. GM adj. p value' = padj
  )


final.df <- read.csv("C:/Users/josep/Documents/Revisions Figures MSI/Pseudobulk/cosmx.ols.pseudobulk.run.tissue.wm.v.gm.deseq2.PAIRED.de.csv")


#heatmap of log2fc and pvalues 
mat.lfc <- final.df |>
  select(Gene, ends_with("Log2FC"))

mat.pval <- final.df|>
  select(Gene, ends_with("adj. p value"))

mat.lfc <- mat.lfc %>% 
  remove_rownames() %>% 
  column_to_rownames(var = "Gene")

mat.pval <- mat.pval %>% 
  remove_rownames() %>% 
  column_to_rownames(var = "Gene")

mat.lfc <- -mat.lfc

# Convert p-values to symbols
mat.pval <- as.matrix(mat.pval)
storage.mode(mat.pval) <- "numeric"

p.symbols <- symnum(
  mat.pval,
  corr = FALSE,
  na = FALSE,
  cutpoints = c(0, 1e-15, 1e-13, 1e-11, 1e-9, 1e-7, 1e-5, 0.001, 0.01, 0.05, 1),
  symbols = c("^^^^","^^^","^^", "^", "*****", "****", "***", "**", "*", "ns")
)

p.symbols <- matrix(
  as.character(p.symbols), 
  nrow = nrow(mat.pval), 
  ncol = ncol(mat.pval), 
  dimnames = dimnames(mat.pval)
)


matrix.genes <- rownames(mat.lfc)
keep <- genes[(genes %in% matrix.genes)]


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
  row_order = keep,   # Enforce your custom gene order
  cluster_columns = FALSE,     # Keep your 3 conditions in order
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(p.symbols[i, j], x, y, gp = gpar(fontsize = 12, col = "black"))
  }
)
