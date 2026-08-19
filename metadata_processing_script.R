
library(Seurat)
ols <- readRDS("D:/single cell stuff/dlpfc cell types with raw counts/ols.old.wm.gm.md.aligned.counts.post.merged.post.doublet.removed.rds")
#so there are a couple ways to split this - one is to split donor and tissue, the other would be to split by only tissue -so aligning wm and gm. Let's try this first
#splitting by tissue - so each layer is GM or WM - then run CCA
table(ols$Tissue)
ols[["RNA"]] <- split(ols[["RNA"]], f = ols$Tissue) #Donor column is merge of X10x WM and Donor.ID GM
#note that split() will only split counts and data layers by default - I really only need normalized layer split since counts from GM is actually normalized


#pre-integration analysis
ols <- NormalizeData(ols)
ols <- FindVariableFeatures(ols) #it will stall at the end of this step for 10-20 min - let it go - it will progress on its own
ols <- ScaleData(ols)
ols <- RunPCA(ols)
ols <- FindNeighbors(ols, dims=1:30, reduction="pca")
ols <- FindClusters(ols, resolution = 0.5, cluster.name="unintegrated.clusters")
ols <- RunUMAP(ols, dims=1:30, reduction="pca", reduction.name = "umap.unintegrated")
#DimPlot(ols, reduction = "umap.unintegrated", group.by = c("Run_Tissue_name", "seurat_clusters"))
library(future)
plan()
plan("multicore", workers = 8)
options(future.globals.maxSize = 15000 * 1024^2)
#saveRDSfuture#saveRDS(ols, "~/wm vs. gm cell type files redone/ols.pre.integration.wm.gm.dlpfc.normalize.fixed.rds")

#CCA Integration
ols <- IntegrateLayers(ols, method = CCAIntegration, orig.reduction="pca", new.reduction="integrated.cca", k.weight = 30)
#this command errored: k.weight (100) is set larger than number of cells in smallest object (41). choose smaller k.weight
#this is because there are samples with only 41-71 cells in the GM dataset - this is causing error. 
#two ideas - one is to integrate the WM and GM together with WM and GM in separate layers
#other idea is to use CCAIntegration() command instead of integrate layers - can change k.weight here 
#ols <- readRDS("~/wm vs. gm cell type files redone/ols.pre.integration.wm.gm.dlpfc.rds")
#ols <- CCAIntegration(ols, orig = "umap.unintegrated", new.reduction="integrated.cca", k.weight = 30)

ols <- JoinLayers(ols)
#ElbowPlot(ols, ndims=20)
ols <- FindNeighbors(ols, reduction = "integrated.cca", dims=1:30)
ols <- FindClusters(ols, resolution=0.5)
ols <- RunUMAP(ols, dims=1:30, reduction="integrated.cca")
#DimPlot(ols, reduction="integrated.cca", group.by = c("seurat_clusters"))
#table(ols$Tissue, ols$seurat_clusters)
#table(ols$X10x.sample.well.ID, ols$seurat_clusters) #test that all cases are represented in each cluster
#table(ols$Donor.ID, ols$seurat_clusters) #test that all cases are represented in each cluster
saveRDS(ols, "~/dlpfc cell types with raw counts/ols.cca.integrated.by.tissue.wm.gm.dlpfc.counts.md.aligned.rds")


library(Seurat)

seurat <- readRDS("~/dlpfc cell types with raw counts/dlpfc.seaad.opcs.with.counts.rds")
md <- seurat[[]]
#clean up metadata - first remove all unneeded columns
seurat$Organism <- NULL
seurat$sample_id <- NULL
seurat$`Neurotypical reference` <- NULL
seurat$Race..choice.White.<- NULL
seurat$Race..choice.Black..African.American. <- NULL 
seurat$Race..choice.Asian. <- NULL 
seurat$Race..choice.American.Indian..Alaska.Native. <- NULL 
seurat$Race..choice.Native.Hawaiian.or.Pacific.Islander. <- NULL 
seurat$Race..choice.Unknown.or.unreported. <- NULL 
seurat$Race..choice.Other. <- NULL 
seurat$specify.other.race <- NULL 
seurat$Hispanic.Latino <- NULL 
seurat$Highest.level.of.education <- NULL 
seurat$Fresh.Brain.Weight <- NULL 
seurat$Brain.pH <- NULL 
seurat$Interval.from.last.MOCA.in.months <- NULL 
seurat$Severely.Affected.Donor <- NULL 
seurat$Subclass.confidence <- NULL 
seurat$Class.confidence <- NULL 
seurat$Used.in.analysis <- NULL 
seurat$ATAC_Non.nuclear_read_pairs <- NULL
seurat$GEX_Estimated_number_of_cells <- NULL 
seurat$GEX_Valid_UMIs <- NULL 
seurat$GEX_Reads_mapped_confidently_to_transcriptome <- NULL 
seurat$GEX_Median_UMI_counts_per_cell <- NULL 
seurat$GEX_MedianFeaturess_RNA_per_cell <- NULL 
seurat$GEX_Total_genes_detected <- NULL 
seurat$GEX_Valid_barcodes <- NULL 
seurat$GEX_Reads_mapped_to_genome <- NULL 
seurat$GEX_Reads_mapped_confidently_to_genome <- NULL 
seurat$GEX_Fraction_of_transcriptomic_reads_in_cells <- NULL 
seurat$GEX_Reads_mapped_confidently_to_exonic_regions <- NULL 
seurat$GEX_Reads_mapped_confidently_to_intronic_regions <- NULL 
seurat$GEX_Reads_mapped_confidently_to_intergenic_regions <- NULL 


gmmd<-seurat[[]]


seurat$`Hispanic/Latino` <- NULL
seurat$`Fresh Brain Weight` <- NULL
seurat$`Brain pH` <- NULL
seurat$`Last CASI Score` <- NULL
seurat$`Interval from last CASI in months` <- NULL
seurat$`Last MMSE Score` <- NULL
seurat$`Interval from last MMSE in months` <- NULL
seurat$`Last MOCA Score` <- NULL
seurat$`Interval from last MOCA in months` <- NULL
seurat$`Primary Study Name` <- NULL
seurat$`Secondary Study Name` <- NULL

seurat$`NeuN positive fraction on FANS`<- NULL
seurat$cell_prep_type <- NULL
seurat$expc_cell_capture <- NULL
seurat$ATAC_Median_high_quality_fragments_per_cell <- NULL
seurat$ATAC_Confidently_mapped_read_pairs <- NULL
seurat$ATAC_Fraction_of_genome_in_peaks <- NULL
seurat$ATAC_Fraction_of_high_quality_fragments_in_cells <- NULL
seurat$ATAC_Fraction_of_high_quality_fragments_overlapping_peaks <- NULL
seurat$ATAC_Fraction_of_high_quality_fragments_overlapping_TSS <- NULL
seurat$ATAC_Fraction_of_transposition_events_in_peaks_in_cells <- NULL
seurat$ATAC_Mean_raw_read_pairs_per_cell <- NULL


seurat$ATAC_Number_of_peaks <- NULL
seurat$ATAC_Percent_duplicates <- NULL
seurat$ATAC_Q30_bases_in_read_1 <- NULL
seurat$ATAC_Q30_bases_in_barcode <- NULL
seurat$ATAC_Q30_bases_in_read_2 <- NULL
seurat$ATAC_Q30_bases_in_sample_index_i1 <- NULL
seurat$ATAC_Sequenced_read_pairs <- NULL
seurat$ATAC_TSS_enrichment_score <- NULL
seurat$ATAC_Unmapped_read_pairs < NULL
seurat$ATAC_Valid_barcodes <- NULL
seurat$facs_population_plan <- NULL
seurat$rna_amplification <- NULL
seurat$sample_name <- NULL
seurat$sample_quantity_count <- NULL
seurat$method <- NULL

seurat$pcr_cycles <- NULL
seurat$percent_cdna_longer_than_400bp <- NULL
seurat$rna_amplification_pass_fail <- NULL
seurat$amplified_quantity_ng <- NULL
seurat$load_name <- NULL
seurat$library_prep <- NULL
seurat$library_input_ng <- NULL
seurat$r1_index <- NULL
seurat$avg_size_bp <- NULL
seurat$quantification_fmol <- NULL
seurat$library_prep_pass_fail <- NULL
seurat$exp_component_vendor_name <- NULL
seurat$batch_vendor_name <- NULL
seurat$experiment_component_failed <- NULL
seurat$alignment <- NULL
seurat$Genome <- NULL
seurat$ar_id <- NULL
seurat$bc <- NULL

seurat$`Number of unmapped reads` <- NULL
seurat$ATAC_Unmapped_read_pairs <- NULL
seurat$`Continuous Pseudo-progression Score` <- NULL

seurat$GEX_Mean_raw_reads_per_cell <- NULL
seurat$GEX_Q30_bases_in_barcode <- NULL
seurat$GEX_Q30_bases_in_read_2 <- NULL
seurat$GEX_Q30_bases_in_sample_index_i1 <- NULL
seurat$GEX_Q30_bases_in_sample_index_i2 <- NULL
seurat$GEX_Q30_bases_in_UMI <- NULL
seurat$GEX_Reads_mapped_antisense_to_gene <- NULL
seurat$GEX_Reads_with_TSO <- NULL

seurat$Gender <- NULL
seurat$GEX_sequencing_saturation <- NULL
seurat$GEX_number_of_reads <- NULL
seurat$GEX_Percent_duplicates <- NULL
seurat$GEX_Sequenced_read_pairs <- NULL

seurat$`Class confidence` <- NULL
seurat$`Supertype confidence` <- NULL
seurat$`Subclass confidence` <- NULL
seurat$`Supertype (non-expanded)` <- NULL
seurat$`Used in analysis` <- NULL
seurat$`ATAC_Non-nuclear_read_pairs` <- NULL
seurat$`Highest level of education` <- NULL

seurat$Multiome_Feature_linkages_detected <- NULL 
seurat$Multiome_Linked_genes <- NULL 
seurat$Multiome_Linked_peaks <- NULL 
seurat$Primary.Study.Name <- NULL 
seurat$Secondary.Study.Name <- NULL
seurat$Brain.Region <- NULL 
seurat$Neurotypical.reference <- NULL 
seurat$Last.CASI.Score <- NULL 
seurat$Interval.from.last.CASI.in.months <- NULL 
seurat$Interval.from.last.MMSE.in.months <- NULL
seurat$Last.MMSE.Score <- NULL 
seurat$Last.MOCA.Score <- NULL 


#rename metadata columns to align with my wm
gmmd <- seurat[[]]
age <- seurat$`Age.at.Death`
seurat$Age <- age

ADNC <- seurat$Overall.AD.neuropathological.Change
ADNC <- gsub("Not AD", "0", ADNC)
seurat$ADNC <- ADNC

count <- seurat$Number.of.UMIs
seurat$nCount_RNA <- count

feature <- seurat$Genes.detected
seurat$nFeature_RNA <- feature

group <- seurat$Cognitive.Status
group <- gsub("No dementia", "No AD", group)
group <- gsub("Dementia", "AD", group)
seurat$Group <- group
table(seurat$Group)

thal <- seurat$Thal
thal <- gsub("Thal 0", "0", thal)
thal <- gsub("Thal 1", "1", thal)
thal <- gsub("Thal 2", "2", thal)
thal <- gsub("Thal 3", "3", thal)
thal <- gsub("Thal 4", "4", thal)
thal <- gsub("Thal 5", "5", thal)
seurat$Thal <- thal
table(seurat$Thal)


braak <- seurat$Braak
braak <- gsub("Braak VI", "6", braak)
braak <- gsub("Braak IV", "4", braak)
braak <- gsub("Braak V", "5", braak)
braak <- gsub("Braak III", "3", braak)
braak <- gsub("Braak II", "2", braak)
braak <- gsub("Braak I", "1", braak)
braak <- gsub("Braak 0", "0", braak)

seurat$BRAAK <- braak
table(seurat$BRAAK)


caa <- seurat$Overall.CAA.Score
caa <- gsub("Not identified", "0", caa)
caa <- gsub("Mild", "1", caa)
caa <- gsub("Moderate", "2", caa)
caa <- gsub("Severe", "3", caa)
seurat$CAA <- caa
table(seurat$CAA)

cscore <- seurat$`CERAD.score`
cscore <- gsub("Absent", "0", cscore)
cscore <- gsub("Sparse", "1", cscore)
cscore <- gsub("Moderate", "2", cscore)
cscore <- gsub("Frequent", "3", cscore)

seurat$C.Score <- cscore
table(seurat$C.Score)


micro <- seurat$Total.microinfarcts.in.screening.sections
micro <- gsub("2.0", "2", micro)
micro <- gsub("0.0", "0", micro)
micro <- gsub("1.0", "1", micro)
micro <- gsub("3.0", "3", micro)
micro <- gsub("4.0", "4", micro)
micro <- gsub("5.0", "5", micro)
micro <- gsub("8.0", "8", micro)
micro <- gsub("9.0", "9", micro)
micro <- gsub("10.0", "10", micro)

seurat$Microinfarcts <- micro
table(seurat$Microinfarcts)


mt <- seurat$Fraction.mitochondrial.UMIs
seurat$percent.mt <- mt

donor <- seurat$Donor.ID
seurat$Donor <- donor

seurat$Tissue <- "GM"

seurat$Years.of.education <- NULL 
seurat$Supertype.confidence <- NULL 
seurat$Supertype..non.expanded. <- NULL
seurat$Class <- NULL 
seurat$Total.Microinfarcts..not.observed.grossly. <- NULL 
seurat$Age.at.Death <- NULL
seurat$Overall.AD.neuropathological.Change <- NULL 
seurat$Thal <- NULL 
seurat$Braak <- NULL
seurat$CERAD.score <- NULL 
seurat$Overall.CAA.Score <- NULL 
seurat$Total.microinfarcts.in.screening.sections <- NULL
seurat$Cognitive.Status <- NULL 
seurat$Number.of.mapped.reads <- NULL 
seurat$Number.of.unmapped.reads <- NULL
seurat$Number.of.multimapped.reads <- NULL 
seurat$Number.of.reads <- NULL 
seurat$Number.of.UMIs <- NULL
seurat$Fraction.mitochondrial.UMIs <- NULL 
seurat$Donor.ID <- NULL 


gmmd <-seurat[[]]


sex <- seurat$Sex
sex <- gsub("Female", "F", sex)
sex <- gsub("Male", "M", sex)
seurat$Sex <- sex
table(seurat$Sex)

table(seurat$Group)
Idents(seurat) <- "Group"
subset <- subset(seurat, idents = c("No AD", "AD"))
table(subset$Group)
saveRDS(subset, "~/dlpfc cell types with raw counts/dlpfc.opcs.md.aligned.counts.rds")

#script to merge WM and GM samples
#SEA-AD rds files have normalized values in "counts" slot AND "data" slot
library(Seurat)

wm <-readRDS("D:/single cell stuff/wm.only.dataset.and.cell.type.seurats.post.doublet.removal/wm.old.ols.doublet.removed.rds")
gm <- readRDS("D:/single cell stuff/Merging WM and GM/dlpfc.ols.all.cases.rds")

wm.md <- wm[[]]
gm.md <- gm[[]]
DimPlot(wm, reduction="umap")
table(gm$Group)
Idents(gm) <- "Group"
gm.old <- subset(gm, idents = c("Dementia", "No AD"))
saveRDS(gm, "D:/single cell stuff/Merging WM and GM/dlpfc.ols.all.cases.reference.removed.rds")
#both wm and gm OLs are only old cells now. That is the first step.
gm.md <- gm.old[[]]
wm$Tissue <- "WM"
gm.old$Donor <- gm.old$Donor.ID
wm$Donor <- wm$X10x.sample.well.ID

wm.counts <- as.data.frame(wm@assays$RNA@layers$counts[1:15,])
wm.data <- as.data.frame(wm@assays$RNA@layers$data[1:15,])
#confirmed that the wm data slot is normalized already. Should be sufficient to merge with gm now. Don't do normalization again

gm.counts <- as.data.frame(gm.old@assays$RNA@counts[1:15,])
gm.data <- as.data.frame(gm.old@assays$RNA@data[1:15,])
#confirmed that gm data slot is same as count data - so merging normalized layers is ready


merge <- merge(wm, gm.old, merge.data=TRUE) #need merge.data=TRUE to merge normalized together
merge.md <-merge[[]]

#clean up metadata - remove unneeded columns
merge$Severely.Affected.Donor <- NULL
merge$Multiome_Linked_genes <- NULL
merge$Multiome_Linked_peaks <- NULL
merge$Multiome_Feature_linkages_detected <- NULL
merge$GEX_MedianFeaturess_RNA_per_cell <- NULL
merge$GEX_Median_UMI_counts_per_cell <- NULL
merge$GEX_Estimated_number_of_cells <- NULL
merge$GEX_Fraction_of_transcriptomic_reads_in_cells <- NULL
merge$GEX_Reads_mapped_confidently_to_genome <- NULL
merge$GEX_Reads_mapped_confidently_to_exonic_regions <- NULL
merge$GEX_Reads_mapped_confidently_to_intergenic_regions <- NULL
merge$GEX_Reads_mapped_confidently_to_intronic_regions <- NULL
merge$GEX_Reads_mapped_confidently_to_transcriptome <- NULL
merge$Number.of.multimapped.reads <- NULL
merge$APOE.Genotype <- NULL
merge$GEX_Valid_UMIs <- NULL
merge$GEX_Valid_barcodes <- NULL
merge$GEX_Reads_mapped_to_genome <- NULL
merge$GEX_Total_genes_detected <- NULL
merge$Age.at.Death <- NULL
merge$Donor.ID <- NULL
merge$orig.ident <- NULL
merge$X10x.sample.well.ID <- NULL
merge$Years.of.education <- NULL
merge$Class <- NULL
merge$Subclass <- NULL
merge$Fraction.mitochondrial.UMIs <- NULL
merge$Number.of.multimapped.reads <- NULL
merge$Number.of.mapped.reads <- NULL
merge$Total.microinfarcts.in.screening.sections <- NULL
merge$Total.Microinfarcts..not.observed.grossly. <- NULL
merge$Overall.AD.neuropathological.Change <- NULL
merge$Overall.CAA.Score <- NULL
merge$CERAD.score <- NULL
merge$Highest.Lewy.Body.Disease <- NULL
merge$Sequencing.Group <- NULL
merge$Brain.Region <- NULL
merge$Braak <- NULL
merge$PMI <- NULL
merge$Cognitive.Status <- NULL
merge$Number.of.reads <- NULL
merge$Number.of.UMIs <- NULL
merge$Genes.detected <- NULL

#spot check that normalized values were merged together right - pull 15 wm and 15 gm samples
wm.data <- as.data.frame(merge@assays$RNA@layers$data.young.old.wm.together[1:15,])
gm.data <- as.data.frame(merge@assays$RNA@layers$data.SeuratProject[1:15,])
#the normalized layers are separate slots in the RNA layer - maybe try JoinLayers to see if that merges them?
#NOTE: merge will merge counts and data layer by default - thats good - I want to scale myself
merge <- JoinLayers(merge)
#error kicked - not enough memory. Move to GATTACA
saveRDS(merge, "D:/single cell stuff/Merging WM and GM/old.wm.gm.normalized.pre.merge.rds")


#note wm has the young group with it - so you need to separate that out for GM and WM merging
Idents(wm) <- "Group"
old <- subset(wm, idents= c("AD", "No AD", "AD + VBI", "VBI"))
saveRDS(old, "D:/single cell stuff/wm.only.dataset.and.cell.type.seurats.post.doublet.removal/wm.old.ols.doublet.removed.rds")
sum(table(old$Group))




md <- seurat[[]]
Idents(seurat) <- "Tissue"
seurat <- JoinLayers(seurat)
wm <- subset(seurat, idents="WM")
rm(seurat)
gc()
wm.counts <- as.data.frame(wm@assays$RNA@layers$counts.2.1[1:15,])
#confirm this is raw data

gm <- subset(seurat, idents="GM")
gm.counts <- as.data.frame(gm@assays$RNA@layers$counts.2[1:15,])
gm.data <- as.data.frame(gm@assays$RNA@layers$data.2[1:15,])
#confirm that both counts and data are SAME - they are both the normalized values
#to synchronize the two sets - need to normalize the wm first, then merge, then run as normal

wm <- subset(seurat, idents="WM")
wm <- JoinLayers(wm)
wm[["RNA"]] <- split(wm[["RNA"]], f=wm$X10x.sample.well.ID)
wm <- NormalizeData(wm)
wm[["RNA"]] <- JoinLayers(wm[["RNA"]])
seurat <- merge(wm, gm, merge.data=TRUE) #merge.data=TRUE should merge the normalized layers





