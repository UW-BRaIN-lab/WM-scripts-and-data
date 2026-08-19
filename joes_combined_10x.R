library(Seurat)
library(ggplot2)
library(extrafont)

wm.v.gm <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/")
gm.v.wm <- read.csv("F:/snWM compilation/Young WM/dlpfc cell types for de analysis/oligodendrocyte.de.wm.dlpfc.gm.merged/two.vs.rest.all.wm.csv")


wm.reorder<- wm.v.gm[order(wm.v.gm$pct.1, decreasing=TRUE),]
top50.wm <- wm.reorder[1:50,]
top25.wm <- top50.wm[1:25,]
top50.gm <- wm.v.gm[1:50,]
top25.gm <- top50.gm[1:25,]
together <- rbind(top25.wm, top25.gm)
genes <- together$X
seurat <- readRDS("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/downsampled.30k.wm.gm.ols.rds")
genes <- rownames(seurat)
gene.list <- genes

myelin.genes <- c("MBP", "MAG", "MOG", "PLP1", "MOBP", "APLP1", "APOD", "CDKN1C", "CRYAB", "CNP", "SOX10", "HSPA2", "HSP90AA1", "GPM6B", "SCD")
gm.genes <- top25.gm$X
gene.list <- paste(c(myelin.genes, gm.genes))


Idents(seurat) <- "Tissue"
downsample <- subset(seurat, downsample=10000) #doheatmap() fails with more than 30k cells 
Idents(downsample) <- "Tissue"
#disp.min and disp.max= will set threshold range for heatmap parameters - add to DoHeatmap()
heatmap.figure <- DoHeatmap(downsample, features = gene.list, group.by="ident", slot = "data", angle=0, disp.max=5, label = FALSE)+
  #theme(text = element_text(family = "Arial"))+
  theme(text = element_text(face = "bold"))+
  theme(axis.text.y = element_text(size = "14", color="black"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)

ggsave("10x.ols.heatmap.tiff", plot=heatmap.figure, device = grDevices::tiff, path = "F:/snWM compilation/Young WM/Manuscript/high.res.heatmaps/", dpi=600, units = "in", width = 7.50, height = 10)
ggsave("test.10x.ols.heatmap.eps", plot=heatmap.figure, device = "eps", path = "F:/snWM compilation/Young WM/Manuscript/high.res.heatmaps/", dpi=600, units = "in", width = 7.50, height = 10)


young.bp <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.noad.de..greater.bp.csv")
young.cc <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.noad.de..greater.cc.csv")
noad.bp <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.noad.de..lesser.bp.csv")
noad.cc <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.noad.de..lesser.cc.csv")

young.bp.ad <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.ad.de..greater.bp.csv")
young.cc.ad <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.ad.de..greater.cc.csv")
ad.bp <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.ad.de..lesser.bp.csv")
ad.cc <- read.csv("F:/snWM compilation/wm.ols.cluster.de/pathway analysis/young.v.ad.de..lesser.cc.csv")



top.young.cc <- young.cc[c(1,5,28),]
top.young.bp <- young.bp[c(3, 15, 128),]
top5.young <- rbind(top.young.cc, top.young.bp)

top.bp <- noad.bp[c(44,230,217,879),]
top.cc <- noad.cc[c(1),]
top5.old <- rbind(top.bp)

short.young <- top5.young[,c("X", "stat.mean", "q.val")]
short.young$q.val <- -log10(short.young$q.val)

short.old <- top5.old[,c("X", "stat.mean", "q.val")]
short.old$q.val <- log10(short.old$q.val)

together <- rbind(short.young, short.old)
together <- together[order(together$q.val, decreasing = TRUE),]
paths <- together$X
paths.rev <- rev(paths)

together$X <- factor(together$X, levels = paths.rev)
together$Color <- ifelse(together$q.val > 0, "darkgoldenrod2", "#440154FF")

together %>% mutate(Color = ifelse (together$q.val > 0, "darkgoldenrod2", "#440154FF")) %>%
  ggplot(aes(x=q.val, y=X, fill = Color))+
  geom_bar(stat = "identity")+
  scale_color_identity()+
  geom_vline(xintercept = c(-log10(0.05), log10(0.05)))+
  coord_cartesian(xlim=c(-2,4 ))

library(dplyr)
library(ggplot2)

ggplot(together, aes(x=q.val, y=X, fill = Color))+
  geom_bar(stat = "identity")+
  scale_color_identity()
scale_color_manual(name = "q.val > 0", values = setNames(c("darkgoldenrod2", "#440154FF"), c(T,F)))

fill = ifelse(q.val < 0, "darkgoldenrod2", "#440154FF")
library(Seurat)
library(ggplot2)
library(extrafont)
library(readxl)

ols <- readRDS("G:/wm.only.dataset.and.cell.type.seurats.post.doublet.removal/wm.ols.downsampled.rds")
ols <- JoinLayers(ols)
table(ols$Group)

group <- ols$Group
group <- gsub("AD \\+ VBI", "AD", group)
group <- gsub("VBI", "No AD", group)
group <- gsub("Young - Fentanyl", "Young", group)
group <- gsub("No AD ", "No AD", group)
ols$Old.Groups <- ols$Group
ols$Group <- group
table(ols$Group)
saveRDS(ols, "G:/wm.only.dataset.and.cell.type.seurats.post.doublet.removal/wm.opcs.post.doublet.removal.rds")

Idents(ols) <-"Group"
downsample.group <- subset(ols, downsample = 10000)

senescence <- read.csv("F:/snWM compilation/senescence.gene.list.csv")
genes <- senescence$Gene

ferroptosis <- read_excel("F:/snWM compilation/ferroptosis genes.xlsx")
genes <- ferroptosis$Gene

Idents(ols) <- "Tissue"
downsample.tissue <- subset(ols, downsample=10000)
genes <- Features(ols)
first.50 <- genes [1:50]
second.50 <- genes[51:98]

downsample.group <- JoinLayers(downsample.group)
Idents(downsample.group) <- "Group"
DoHeatmap(ols, features = genes, group.by="ident", slot = "data", angle=0, disp.max=2)+
  theme(text = element_text(family = "Arial"))+
  ggtitle("WM vs GM OLs - Senescence Genes")+
  theme(axis.text.y = element_text(size = "12"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)


Idents(ols) <- "Group"
ad <- subset(ols, idents="AD")
noad <- subset(ols, idents="No AD")

Idents(ad) <- "Tissue"
ad.downsample <- subset(ad, downsample=10000)

Idents(noad) <- "Tissue"
noad.downsample <- subset(noad, downsample=10000)

DoHeatmap(ad.downsample, features = genes, group.by="ident", slot = "data", angle=0, disp.max=2)+
  theme(text = element_text(family = "Arial"))+
  ggtitle("WM vs GM OLs - Senescence Genes - AD Only")+
  theme(axis.text.y = element_text(size = "12"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)

DoHeatmap(noad.downsample, features = genes, group.by="ident", slot = "data", angle=0, disp.max=2)+
  theme(text = element_text(family = "Arial"))+
  ggtitle("WM vs GM OLs - Senescence Genes - No AD Only")+
  theme(axis.text.y = element_text(size = "12"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)


Idents(ols) <- "Tissue"

wm <- subset(ols, idents="WM")
gm <- subset(ols, idents="GM")

Idents(wm) <- "Group"
downsample.wm <- subset(wm, downsample=10000)

Idents(gm) <- "Group"
downsample.gm <- subset(gm, downsample=10000)

DoHeatmap(downsample.wm, features = genes, group.by="ident", slot = "data", angle=0, disp.max=2)+
  theme(text = element_text(family = "Arial"))+
  ggtitle("WM OLs - Senescence Genes - AD vs. No AD")+
  theme(axis.text.y = element_text(size = "12"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)

DoHeatmap(downsample.gm, features = genes, group.by="ident", slot = "data", angle=0, disp.max=2)+
  theme(text = element_text(family = "Arial"))+
  ggtitle("GM OLs - Senescence Genes - AD vs. No AD")+
  theme(axis.text.y = element_text(size = "12"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)


VlnPlot(ols, features=c("FTH1", "MIF", "GFAP", "CRYAB", "RPL8", "CLU"), layer="data", pt.size=0)

VlnPlot(ols, features=c("FTH1", "FTL", "CRYAB", "MOBP", "PLP1", "MBP", "HSPA1A", "SELENOP", "NEAT1", "HSPH1", "CHORDC1", "SLC38A2"), layer="data", pt.size=0)
table(ols$seurat_clusters)

test.genes <- c("MOBP", "CRYAB", "GPC5", "HSPH1", "HSPA1A", "RBFOX1", "NRXN1", "FMN1", "CD55", "SGCZ", "CNTN1", "TENM3", "SLC38A2", "ADAM12", "CHRM5", 
                "CHORDC1", "HSPA4L", "CTNNA2", "LHFPL3", "SAMMSON", "SVEP1", "LINC00877", "LDLRAD4")
demyelination.genes <- c("NCALD", "ATP10B", "MBP", "TPST1", "ARHGEF3", "RAB3IP", "CST3", "RALYL", "SLC35F3")

other.genes <- c("CD36", "FTL", "PTGDS")

Idents(ols) <- "seurat_clusters"
Idents(ols) <- "Group"
DotPlot(ols, features=other.genes, scale=F, cols = ("RdYlBu")) + 
  coord_flip()

heatshock <- c("HSPA1A", "HSPH1", "HSPA6", "HSPB1", "HSPA4L", "HSPA1B", "HSPE1","HSPD1", "HSP90AB1", "HSPA8", "HSP90AA1")

small.hsps <- c("HSPB1", "HSPB2", "HSPB3", "CRYAA", "CRYAB", "HSPB6", "HSPB7", "HSPB8", "HSBP9", "ODF1", "IFT25")

heatshock.90kda <- c("HSP90AA1", "HSP90AA3P", "HSP90AB1", "HSP90B1", "TRAP1")

heatshock.70kda <- c("HSP1A1", "HSPA1B", "HSPA1L", "HSPA2", "HSPA4", "HSPA4L", "HSPA5", "HSPA6", "HSPA7", "HSPA8", "HSPA9", "HSPA12A", "HSPA12B", "HSPA13", "HSPA14", "HSPH1", "HYOU1")

chaperonins <- c("BBS10", "BBS12", "TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT6B", "CCT7", "CCT8", "CLBP", "HSPD1", "HSPE1", "MKKS")

hsp40 <- c("DNAJA1","DNAJA2",'DNAJA3','DNAJA4','DNAJB1','DNAJB2','DNAJB3','DNAJB4','DNAJB5','DNAJB6','DNAJB7','DNAJB8','DNAJB9',
           'DNAJB11','DNAJB12','DNAJB13','DNAJB14','DNAJC1','DNAJC2','DNAJC3','DNAJC4','DNAJC5','DNAJC5B','DNAJC5G','DNAJC6','DNAJC7','DNAJC8','DNAJC9','DNAJC10', 'DNAJC11','DNAJC12','DNAJC13','DNAJC14','DNAJC15','DNAJC16','DNAJC17','DNAJC18','DNAJC19','HSCB','DNAJC21','DNAJC22','SEC63','DNAJC24','DNAJC25','GAK',
           'DNAJC27','DNAJC28','SACS','DNAJC30')

er.genes <- c("CERT1","OSBPL5", "OSBPL8", "EIF2AK3", "ATF6", "ERN1", "SEC62", "TEX264", "CCPG1", "RETREG1", "RTN3", "STIM1" ,"ATP2A2", "PRKN", "TPC2", "P2X4", "TRPML", "ORAI1")

excess.upr <- c("DDIT3", "DDIT4", "AMPK", "EIF2AK3", "ERN1", "ATG5", "ATG7", "SQSTM1", "CALCOCO2", "BECN1", "BCL2LI1", "BAX", "BAK1", "NLRP3", "TXNIP")

upr.more <- c("DDIT3", "EIF2A", "CASP1", "IL1B", "PYCARD")
Idents(ols) <- "Group"
iron.genes <- c("STEAP2", "STEAP3", "SLC11A2", "TFRC", "SLC40A1", "SLC39A14", "CP")

hypoxia <- c("HIF1A", "EPAS1", "ARNT", "ARNT2", "BMAL1", "HIF3A")

dna.damage <- c("MRE11", "RAD50", "MDC1", "BRCA1", "BRCA2", "TP53BP1", "TP53", "H2A.X", "NBN", "NLRP2", "XRCC6", "XRCC5", "CLU", "ERBB2", "RAD51", "ATM", "PARP1", "LIG4", "NHEJ1", "RPA1", "DCLRE1C")

ideal.shortlist <- c("HSPA1A", "CRYAB", "SLC38A2", "CLU", "CHORDC1", "HSPH1", "HSP90AA1", "HSP90AB1", "DNAJA1", "DNAJB1", "DNAJB6", "SQSTM1", "TXNIP", "FTH1", "FTL","SLC11A2")

VlnPlot(ols, features=ideal.shortlist, layer="data", pt.size=0)

DotPlot(ols, features=ideal.shortlist, scale=F,col.min=-3, col.max=3, cols="RdYlBu")+
  coord_flip()
RidgePlot(ols, features=ideal.shortlist)

downsample <- subset(ols, downsample=10000)
Idents(downsample) <- "Group"
DoHeatmap(downsample, features = ideal.shortlist, group.by="ident", slot = "data", angle=0, disp.max=3)+
  theme(text = element_text(family = "Arial"))+
  ggtitle("GM OLs - Senescence Genes - AD vs. No AD")+
  theme(axis.text.y = element_text(size = "12"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)

de <- read.csv("F:/snWM compilation/wm.ols.cluster.de/ad.noad.ol.de.csv")
library(EnhancedVolcano)
volcano <- EnhancedVolcano(de, lab = de$X , x='avg_log2FC', y='p_val_adj',
                           selectLab = ideal.shortlist,
                           pCutoff = 0.05,
                           FCcutoff = 1,
                           max.overlaps = Inf,
                           drawConnectors = T,
                           raster = T,
                           arrowheads = F
)
volcano

library(Seurat)
library(gage)
library(pathview)
library(AnnotationDbi)
library(gageData)
library(EnsDb.Hsapiens.v86)
library(tidyverse)

#prep KEGG data
data(kegg.sets.hs)
data("sigmet.idx.hs")
kegg.sets.hs = kegg.sets.hs[sigmet.idx.hs]

#prep Gene Ontology database
data(go.gs)
go.hs=go.gsets(species="human") 
go.bp=go.hs$go.sets[go.hs$go.subs$BP] 
go.mf=go.hs$go.sets[go.hs$go.subs$MF] 
go.cc=go.hs$go.sets[go.hs$go.subs$CC] 

setwd("F:/snWM compilation/Young WM/subcluster.de/neurons/")
files <- list.files(".")
p <- 1

# for loop ----------------------------------------------------------------

for(i in files) {
  temp <- read.csv(i)  
  entrez <- mapIds(EnsDb.Hsapiens.v86, keys=(temp$X), keytype="SYMBOL", column=c("SYMBOL", "ENTREZID"))
  Final.entrez <- cbind(temp, entrez)
  
  folds <- Final.entrez$avg_log2FC
  entrez <- Final.entrez$entrez
  together <- cbind(entrez, folds) #merging two into one DF
  omit <- na.omit(together) #omits rows with an NA value
  omit.df <- as.data.frame(omit) # creates new DF (needed to bypass atomic vector error using $ operator)
  entrez <- omit.df$entrez # rerunning entrez and folds now that NAs are removed
  folds <- omit.df$folds
  entrez_num <- as.numeric(entrez) #converts from character to numeric vectors
  folds_num <- as.numeric(folds)
  names(folds_num) = entrez
  
  pathwayanalysis <- gage(folds_num,gsets=kegg.sets.hs, same.dir=TRUE)
  greater <- pathwayanalysis[["greater"]]
  lesser <- pathwayanalysis[["less"]]  
  write.csv(greater, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/", paste(i),".kegg.greater.csv"))
  write.csv(lesser, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/", paste(i),".kegg.lesser.csv"))
  saveRDS(pathwayanalysis,  paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".kegg.rds"))
  
  pathwayanalysis.bp <- gage(folds_num, gsets=go.bp, same.dir=TRUE)
  pathwayanalysis.mf <- gage(folds_num, gsets=go.mf, same.dir=TRUE)
  pathwayanalysis.cc <- gage(folds_num, gsets=go.cc, same.dir=TRUE)
  greater.bp <- pathwayanalysis.bp[["greater"]]
  lesser.bp <- pathwayanalysis.bp[["less"]]
  greater.mf <- pathwayanalysis.mf[["greater"]]
  lesser.mf <- pathwayanalysis.mf[["less"]]
  greater.cc <- pathwayanalysis.cc[["greater"]]
  lesser.cc <- pathwayanalysis.cc[["less"]]
  saveRDS(pathwayanalysis.bp, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".go.bp.rds"))
  saveRDS(pathwayanalysis.mf, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".go.mf.rds"))
  saveRDS(pathwayanalysis.cc, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".go.cc.rds"))
  write.csv(greater.bp, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".greater.bp.csv"))
  write.csv(lesser.bp, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".lesser.bp.csv"))
  write.csv(greater.mf, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".greater.mf.csv"))
  write.csv(lesser.mf, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".lesser.mf.csv"))
  write.csv(greater.cc, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".greater.cc.csv"))
  write.csv(lesser.cc, paste0("F:/snWM compilation/Young WM/subcluster.de/zpathways/",paste(i),".lesser.cc.csv"))
}


greater <- as.data.frame(greater)
adj.pval <- as.numeric(log10(1/greater$exp1))
gage <- rownames(greater)
geneset <- as.numeric(greater$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
great.subset <- table[1:10,]
great.subset.num <- great.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

lesser <- as.data.frame(lesser)
adj.pval <- as.numeric(log10(1/lesser$exp1))
gage <- rownames(lesser)
geneset <- as.numeric(lesser$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
less.subset <- table[1:10,]
less.subset.num <- less.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

great.subset.num$type <- "Up"
less.subset.num$type <- "Down"
combined <- rbind(great.subset.num,less.subset.num)
combined$gage <- factor(combined$gage, levels=combined$gage[order(combined$adj.pval)])
saveRDS(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".kegg.rds"))
write.csv(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".kegg.csv"))

greater.bp <- as.data.frame(greater.bp)
adj.pval <- as.numeric(log10(1/greater.bp$exp1))
gage <- rownames(greater.bp)
geneset <- as.numeric(greater.bp$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
great.subset <- table[1:10,]
great.subset.num <- great.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

lesser.bp <- as.data.frame(lesser.bp)
adj.pval <- as.numeric(log10(1/lesser.bp$exp1))
gage <- rownames(lesser.bp)
geneset <- as.numeric(lesser.bp$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
less.subset <- table[1:10,]
less.subset.num <- less.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

great.subset.num$type <- "Up"
less.subset.num$type <- "Down"
combined <- rbind(great.subset.num,less.subset.num)
combined$gage <- factor(combined$gage, levels=combined$gage[order(combined$adj.pval)])
saveRDS(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".go.bp.rds"))
write.csv(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".go.bp.csv"))

greater.mf <- as.data.frame(greater.mf)
adj.pval <- as.numeric(log10(1/greater.mf$exp1))
gage <- rownames(greater.mf)
geneset <- as.numeric(greater.mf$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
great.subset <- table[1:10,]
great.subset.num <- great.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

lesser.mf <- as.data.frame(lesser.mf)
adj.pval <- as.numeric(log10(1/lesser.mf$exp1))
gage <- rownames(lesser.mf)
geneset <- as.numeric(lesser.mf$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
less.subset <- table[1:10,]
less.subset.num <- less.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

great.subset.num$type <- "Up"
less.subset.num$type <- "Down"
combined <- rbind(great.subset.num,less.subset.num)
combined$gage <- factor(combined$gage, levels=combined$gage[order(combined$adj.pval)])
saveRDS(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".go.mf.rds"))
write.csv(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".go.mf.csv"))

greater.cc <- as.data.frame(greater.cc)
adj.pval <- as.numeric(log10(1/greater.cc$exp1))
gage <- rownames(greater.cc)
geneset <- as.numeric(greater.cc$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
great.subset <- table[1:10,]
great.subset.num <- great.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

lesser.cc <- as.data.frame(lesser.cc)
adj.pval <- as.numeric(log10(1/lesser.cc$exp1))
gage <- rownames(lesser.cc)
geneset <- as.numeric(lesser.cc$set.size)
table <- data.frame(cbind(gage, adj.pval, geneset))
matrix <- data.frame(table) #make into data frame from atomic vector
table <- transform(table, adj.pval=as.numeric(adj.pval)) # makes adj.pval column numeric, not character
less.subset <- table[1:10,]
less.subset.num <- less.subset %>% mutate_at(c('adj.pval', 'geneset'), as.numeric)

great.subset.num$type <- "Up"
less.subset.num$type <- "Down"
combined <- rbind(great.subset.num,less.subset.num)
combined$gage <- factor(combined$gage, levels=combined$gage[order(combined$adj.pval)])
saveRDS(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".go.cc.rds"))
write.csv(combined, paste0("F:/snWM compilation/mbp.gfap.comparisons/pathway.analysis/figures/", paste(i),".go.cc.csv"))

}
library(Seurat)
library(DESeq2)
library(AnnotationDbi)
library(tidyverse)
library(presto)

setwd("~/Whole.Datasets/12.29.23.cca.integrated/")

files <- list.files(".")
for (i in files){
  
  seurat <- readRDS("F:/snWM compilation/Young WM/Cell Type Seurats/OLs.rds")
  Idents(seurat) <- "Group"
  
  young.v.ad.DE <- FindMarkers(
    seurat,
    ident.1 = c("Young"),
    ident.2 = c("AD"),
    group.by = NULL,
    subset.ident = NULL,
    assay = NULL,
    slot = "data",
    reduction = NULL,
    features = NULL,
    logfc.threshold = 0.00,
    test.use = "wilcox",
    min.pct = 0.01,
    min.diff.pct = -Inf,
    verbose = TRUE,
    only.pos = FALSE,
    max.cells.per.ident = Inf,
    random.seed = 1,
    latent.vars = NULL,
    min.cells.feature = 3,
    min.cells.group = 3,
    pseudocount.use = 1,
    mean.fxn = NULL,
    fc.name = NULL,
    base = 2)
  
  write.csv(young.v.noad.DE, paste0("F:/snWM compilation/Young WM/Cell Type Seurats/zDE/OLs.no.fentanyl.young.v.ad.csv"))
  
  opc.DE <- FindMarkers(
    seurat,
    ident.1 = c("AD + VBI"),
    ident.2 = c("No AD", "No AD "),
    group.by = NULL,
    subset.ident = NULL,
    assay = NULL,
    slot = "data",
    reduction = NULL,
    features = NULL,
    logfc.threshold = 0.00,
    test.use = "wilcox",
    min.pct = 0.01,
    min.diff.pct = -Inf,
    verbose = TRUE,
    only.pos = FALSE,
    max.cells.per.ident = Inf,
    random.seed = 1,
    latent.vars = NULL,
    min.cells.feature = 3,
    min.cells.group = 3,
    pseudocount.use = 1,
    mean.fxn = NULL,
    fc.name = NULL,
    base = 2)
  
  write.csv(opc.DE, paste0("~/Whole.Datasets/12.29.23.cca.integrated/zouts/",paste(i),"advbi.v.no.ad.csv"))
  
  
  opc.DE <- FindMarkers(
    seurat,
    ident.1 = c("VBI"),
    ident.2 = c("No AD", "No AD "),
    group.by = NULL,
    subset.ident = NULL,
    assay = NULL,
    slot = "data",
    reduction = NULL,
    features = NULL,
    logfc.threshold = 0.00,
    test.use = "wilcox",
    min.pct = 0.01,
    min.diff.pct = -Inf,
    verbose = TRUE,
    only.pos = FALSE,
    max.cells.per.ident = Inf,
    random.seed = 1,
    latent.vars = NULL,
    min.cells.feature = 3,
    min.cells.group = 3,
    pseudocount.use = 1,
    mean.fxn = NULL,
    fc.name = NULL,
    base = 2)
  
  write.csv(opc.DE, paste0("~/Whole.Datasets/12.29.23.cca.integrated/zouts/",paste(i),"vbi.v.no.ad.csv"))
  
  
}
#differential expression - WM and GM high vs. low AD
#also add cluster names in MD column

seurat <- readRDS("F:/snWM compilation/Young WM/Joe__WM_vs_GM_with_new_slide_28_10_2024_9_37_46_222/reclusted.resolution.0.5/reclustered.whole.cca.dataset.res.0.5.clusters.below.10.cells.removed.rds")

Idents(seurat) <- "seurat_clusters"
DimPlot(seurat, reduction = "umap", order = c("8", "11", "0", "1", "10", "5", "7", "9", "2", "3", "4", "6"))

clusters <- seurat$seurat_clusters

values <- c( "11" = "OPC","10" = "OL3", "1" = "OL2","2" = "GLU1", "0" = "OL1","8" = "VASC", "5" = "AS1", "7" = "AS2", "9" = "MG", "3" = "GLU2", "4" = "GLU3", "6" = "GABA")
clusters <- str_replace_all(clusters, values)
table(clusters)
#close - a couple get replaced iteratively - correct those
corrections <- c("OLGLU1" = "OL2", "OLGLU2" = "OL3")
clusters <- str_replace_all(clusters, corrections)
table(clusters)
seurat$Final.Clusters <- clusters
md <- seurat[[]]
Idents(seurat) <- "Final.Clusters"
DimPlot(seurat, reduction="umap", order = c("VASC", "OPC", "OL1",  "OL2", "OL3",  "AS1", "AS2", "MG", "GLU1", "GLU2", "GLU3", "GABA"))


Idents(seurat) <- "brainregion"
genes <- as.data.frame(rownames(seurat)) # all genes in 6k plex panel

ideal.shortlist <- c("HSPA1A", "CRYAB", "SLC38A2", "CLU", "CHORDC1", "HSPH1", "HSP90AA1", "HSP90AB1", "DNAJA1", "DNAJB1", "DNAJB6", "SQSTM1", "TXNIP", "FTH1", "FTL","SLC11A2")
#dont have FTH1, FTL, DNAJB6, but do have rest of ideal.shortlist
#consider HFE - homeostatic iron regulator - MHC-1 like protein that mediates iron intake

#add metadata for AD status, sex, and WM or GM as separate columns in md - currently all one column

brainregion <- seurat$brainregion
table(brainregion)

sex <- brainregion
values <- c("No AD GM Female" = "Female", "No AD GM Male" = "Male", "No AD WM Female" = "Female", "No AD WM Male" = "Male", "AD GM Female" = "Female", "AD GM Male" = "Male", "AD WM Female"  = "Female", "AD WM Male" = "Male")
sex <- str_replace_all(sex, values)
table(sex)

tissue <- brainregion
values <- c("No AD GM Female" = "GM", "No AD GM Male" = "GM", "No AD WM Female" = "WM", "No AD WM Male" = "WM", "AD GM Female" = "GM", "AD GM Male" = "GM", "AD WM Female"  = "WM", "AD WM Male" = "WM")
tissue <- str_replace_all(tissue, values)
table(tissue)

ad <- brainregion
values <- c("No AD GM Female" = "Low AD", "No AD GM Male" = "Low AD", "No AD WM Female" = "Low AD", "No AD WM Male" = "Low AD", "AD GM Female" = "High AD", "AD GM Male" = "High AD", "AD WM Female"  = "High AD", "AD WM Male" = "High AD")
ad <- str_replace_all(ad, values)
table(ad)
seurat$Sex <- sex
seurat$Tissue.origin <- tissue
seurat$AD.Pathology <- ad

saveRDS(seurat, "F:/snWM compilation/Young WM/Joe__WM_vs_GM_with_new_slide_28_10_2024_9_37_46_222/reclusted.resolution.0.5/reclustered.whole.cca.dataset.res.0.5.clusters.below.10.cells.removed.rds")

Idents(seurat) <- "Final.Clusters"
ols <- subset(seurat, idents=c("OL1", "OL2", "OL3"))
rm(seurat)
gc()

Idents(ols) <- "AD.Pathology"
ols$AD.Tissue <- paste(ols$AD.Pathology,ols$Tissue) #column merging two metadata fields for dotplot
table(ols$AD.Tissue)
Idents(ols) <- "AD.Tissue"

DotPlot(ols, features = ideal.shortlist, scale=F) + coord_flip()
ols <- JoinLayers(ols)

ols.de <- FindMarkers(
  ols,
  ident.1 = c("High AD WM"),
  ident.2 = c("Low AD WM"),
  group.by = NULL,
  subset.ident = NULL,
  assay = NULL,
  slot = "data",
  reduction = NULL,
  features = NULL,
  logfc.threshold = 0.00,
  test.use = "wilcox",
  min.pct = 0.01,
  min.diff.pct = -Inf,
  verbose = TRUE,
  only.pos = FALSE,
  max.cells.per.ident = Inf,
  random.seed = 1,
  latent.vars = NULL,
  min.cells.feature = 3,
  min.cells.group = 3,
  pseudocount.use = 1,
  mean.fxn = NULL,
  fc.name = NULL,
  base = 2)

ols.de$difference <- ols.de$pct.1 - ols.de$pct.2

write.csv(ols.de, "F:/snWM compilation/Young WM/Joe__WM_vs_GM_with_new_slide_28_10_2024_9_37_46_222/reclusted.resolution.0.5/Pathway Analysis/ols.high.ad.gm.vs.low.ad.gm.de.csv")


library(Seurat)
library(ggplot2)
library(dplyr)

seurat <- readRDS("F:/snWM compilation/Young WM/subset.genes.for.olas.heatmap.rds")
md <- seurat[[]]
table(md$seurat_clusters)
Idents(seurat) <- "seurat_clusters"
subset <- subset(seurat, idents = c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19","20", "21", "22", "23", "24", "25", "26", "27", "29", "32", "94") )
subset <- subset(seurat, idents = c("0", "1", "5", "14", "18", "19", "26", "11", "20"))

genes <- c("MBP", "MOBP", "AQP4", "GFAP", "PDGFRA","CSPG4", "ITGAM", "PTPRC", "PECAM1", "CD34", "GRM1", "SLC17A7", "GAD2", "GAD1")
astro.genes <- c("AQP4", "GFAP", "S100B", "ALDH1L1", "SOX9", "GJA1", "SLC1A2", "SLC17A7", "GAP43", "LGALS3", "HES1", "PEA15", "ITGA6")
ol.genes <- c("MBP", "OLIG2", "OLIG1", "MOG", "MAG", "PLP1", "CNP", "MOBP", "APC", "ASPA", "BOK", "MAL", "MYRF", "OMG","SIRT2", "SIRT1", "SOX10")
opc.genes <- c("PDGFRA", "CSPG4")
together <- c(astro.genes, ol.genes, opc.genes)

Idents(subset) <- "seurat_clusters"
levels(subset) <-c('0','1','2','3','4','6','7','8','10','13','15','16','21','23','24','94', '5', '14', '18', '19','26', '11', '20','32', '9', '12', '17','25', '22', '29', '27')
levels(subset) <- c("0", "1", "5", "14", "18", "19", "26", "11", "20")

DotPlot(subset, features = together, group.by=levels("seurat_clusters"), cols = ("RdYlBu"))+
  coord_flip()

#assessing amyloid pathways and genes in ols and opcs - gm vs. wm

library(Seurat)
library(ggplot2)
library(tidyverse)


wm.v.gm.ols <- read.csv("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/pathway analysis/ols.wm.v.gm.de..greater.bp.csv")
gm.v.wm.ols <- read.csv("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/pathway analysis/ols.wm.v.gm.de..lesser.bp.csv")

amyloid.paths <- c("GO:1904645 response to amyloid-beta", "GO:0042983 amyloid precursor protein biosynthetic process", "GO:1990000 amyloid fibril formation", "GO:0097242 amyloid-beta clearance")

wm.amyloid.subset <- wm.v.gm.ols[wm.v.gm.ols$X %in% amyloid.paths,]

wm.ad.v.noad.ols <- read.csv("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/pathway analysis/ols.wm.ad.v.noad.de..greater.bp.csv")

wm.ols.amyloid <- wm.ad.v.noad.ols[wm.ad.v.noad.ols$X %in% amyloid.paths,]
#not much difference between AD and No AD OLs in WM 

gm.ad.v.noad.ols <- read.csv("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/pathway analysis/ols.gm.ad.v.noad.de..greater.bp.csv")

gm.ols.amyloid <- gm.ad.v.noad.ols[gm.ad.v.noad.ols$X %in% amyloid.paths,]
#not much difference between AD and No AD OLs in GM either
#seems like primary difference is between WM and GM OLs then 

### What about OPCs?
opcs.wm.ad <- read.csv("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/adnc2.removed.opc.de/oocs.wm.ad.v.noad.de..greater.bp.csv")
opcs.wm.amyloid <- opcs.wm.ad[opcs.wm.ad$X %in% amyloid.paths,]

opcs.gm.ad <- read.csv("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/adnc2.removed.opc.de/oocs.gm.ad.v.noad.de..greater.bp.csv")
opcs.gm.amyloid <- opcs.gm.ad[opcs.gm.ad$X %in% amyloid.paths,]
#no significance in either gm or wm opcs either 

##### Gene level heatmaps and dotplots may show specific transcript significance 
amyloid.genes <- as.data.frame(go.bp$"GO:1990000 amyloid fibril formation")
amyloid.genes <- as.data.frame(eg2sym(amyloid.genes$'go.bp$"GO:1990000 amyloid fibril formation"'))

colnames(amyloid.genes) <- c("Genes")
print(amyloid.genes$Genes)

amyloid.genes <- c("APOE", "APP", "B2M", "CAMP", "CD36", "CDSN", "CHRNA7", "CLU", "CRYAB", "FKBP1A", "FUS", "GSN", "HNRNPA1", "IAPP", "LDLR", "MAPT", "MDM2", "FURIN", "PARK2", "PFDN1", "PFDN2", "PFDN4", "PFDN5", "PSEN1", "SIAH1", "SIAH2", "SNCA", "VBP1", "VHL", "USP9X", "SERF1A", "RIPK1", "NAT8", "USP8", "PFDN6", "RIPK3", "TARDBP", "BACE1", "NAT8B", "TREM2", "MIR31", "SERF1B") 

ol.amyloid.subset <- readRDS("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/ols.amyloid.genes.subset.rds")
Idents(ol.amyloid.subset) <- 'seurat_clusters'
downsample <- subset(ol.amyloid.subset, downsample = 2500)

heatmap.figure <- DoHeatmap(downsample, features = amyloid.genes, group.by="ident", slot = "data", raster=TRUE, angle=0, disp.max=3)+
  #theme(text = element_text(family = "Times New Roman"))+
  theme(axis.text.y = element_text(face="bold"))+
  theme(axis.text.y = element_text(size=14, colour="black"))+
  theme(legend.text = element_text(face="bold"))+
  theme(legend.title = element_text(face="bold"))+
  guides(color=FALSE)

heatmap.figure

DotPlot(ol.amyloid.subset, features = amyloid.genes)+
  coord_flip()

wm <- subset(ol.amyloid.subset, idents = "WM")
Idents(wm) <- "Group"
wm.ad <- subset(wm, idents = c("AD", "AD + VBI"))
wm.noad <- subset(wm, idents = c("No AD", "VBI"))
wm.ad$Dementia.Status <- "AD"
wm.noad$Dementia.Status <- "No AD"
wm <- merge (wm.ad, wm.noad, merge.dr=T, merge.data=T)

gm <- subset(ol.amyloid.subset, idents="GM")
Idents(gm) <- "Group"
gm.ad <- subset(gm, idents ="Dementia")
gm.noad <- subset(gm, idents="No AD")
gm.ad$Dementia.Status <- "AD"
gm.noad$Dementia.Status <- "No AD"
gm <- merge(gm.ad, gm.noad, merge.dr=T, merge.data=T)
ol.merge <- merge(wm, gm, merge.dr=T, merge.data=T)

Idents(ol.merge) <- "Dementia.Status"
ad <- subset(ol.merge, idents="AD")
noad <- subset(ol.merge, idents="No AD")
DotPlot(ad, features = amyloid.genes, group.by="Tissue", scale=F)+
  coord_flip()

Idents(ol.merge) <- "seurat_clusters"
DotPlot(ol.merge, features = amyloid.genes, cols=c("RdYlBu"), scale=F)+
  coord_flip()



saveRDS(ol.merge, "F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/ols.amyloid.genes.subset.with.dementia.status.added.rds")


opcs <- readRDS("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/opcs.reference.removed.reclustered.rds")
table(opcs$seurat_clusters)
Idents(opcs) <- "Tissue"

Idents(ols) <- "Tissue"
DotPlot(ols, features = cell.paper.genes, cols=c("RdYlBu"), split.by = "ADNC", scale=F)+
  coord_flip()

cell.paper.genes <- c("APP", "LRRTM3", "LRP1B", "RAB11A", "ITM2A", "ITM2B", "CLU", "NECAB1", "VPS29", "TMED10", "VPS35", "EFNA1", "SORL1", "SORL2", "SIRT1", "SIRT2", "BACE2", "ITM2C")
ols <- readRDS("F:/snWM compilation/Young WM/All DLPFC GM and OLD WM/downsampled.30k.wm.gm.ols.rds")








