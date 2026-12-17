
library(Seurat)
library(dplyr)

# 1. Identify differentially expressed markers for every cluster
# only.pos = TRUE ensures you only grab upregulated markers
data <- JoinLayers(data)
md <- data[[]]



all.markers <- FindAllMarkers(
  object = ols,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.1
)

# 2. Extract the top 15 genes per cluster ranked by average log2 fold change
top15 <- all.markers %>%
  group_by(cluster) %>%
  slice_max(n = 15, order_by = avg_log2FC)

top8 <- all.markers %>%
  group_by(cluster) %>%
  slice_max(n = 8, order_by = avg_log2FC)

genes <- top15 %>% filter(cluster %in% c("OL1", "OL2", "OL3")) 
md <- ols[[]]
table(md$RNA_snn_res.0.3)
ols <- subset(data, idents=c("0", "1", "2", "4", "6", "9"))

# 3. Generate the heatmap
data <- UpdateSeuratObject(data)
ols <- subset(data, idents=c("OL1", "OL2", "OL3"))
downsample <- subset(ols, downsample=5000)

heatmap <- DoHeatmap(
  object = downsample,
  features = top15$gene,
  slot="data",
  disp.max = 3, raster=T)+
  scale_fill_viridis_c()+
  guides(
    fill = guide_colorbar(
      frame.colour = "black",
      frame.linewidth = 1,
      ticks.colour = "black",
      ticks.linewidth = 1.5
    ))

ggsave("C:/Users/josep/Documents/Revisions Figures MSI/heatmaps that can open/cosmx.ol.clusters.top15.genes.by.cluster.heatmap.raster.tiff", plot=heatmap, height=4, width = 6, units="in", dpi=600)
Idents(ols) <- "Final.Clusters"
gene.list <- genes$gene
gene.list <- top8$gene
unique <- unique(gene.list)

ols[["percent.mt"]] <- PercentageFeatureSet(ols, pattern = "^MT-")

md <- ols[[]]

seurat_obj@meta.data %>%
  group_by(cell_type) %>%
  summarise(mean_counts = mean(nCount_RNA, na.rm = TRUE))

mito <- ols@meta.data %>%
  group_by(RNA_snn_res.0.3) %>%
  summarise(mean_val = mean(percent.mt, na.rm = TRUE))
write.csv(mito, "C:/Users/josep/Documents/Revisions Figures MSI/heatmaps that can open/snrna.wm.only.ols.mitochondrial.transcripts.by.group.csv")
DotPlot(ols, features=unique, col.min=0,cols=c("white", "red"), scale=F)+
  coord_flip()







