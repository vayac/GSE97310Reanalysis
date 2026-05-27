rm(list = ls()) # clear the environment 
library(dplyr)
library(Seurat)
library(xlsx)
setwd("~/Projects/2019:8:19_10X_Matrices_CircRes2018")
projectName <- "20250517ForGrant"

if(!dir.exists(projectName))
{
  dir.create(projectName)
}

#load data
Healthy <-CreateSeuratObject(counts = Read10X(data.dir = "Cochain_2018_healthy_aorta"),
                             project = "Healthy")
HFD_11 <- CreateSeuratObject(counts = Read10X(data.dir = "Cochain_2018_11weeks_HFD"), 
                             project = "HFD11")
HFD_20 <- CreateSeuratObject(counts = Read10X(data.dir = "Cochain_2018_20weeks_HFD"), 
                             project = "HFD20")

#Merge
firstTwo <- merge(x = Healthy, y = HFD_11, 
                  add.cell.ids = c("Healthy","11w"), project = "firstTwo")
com_data <- merge(x = Healthy, y = c(HFD_11,HFD_20), 
                  add.cell.ids = c("Healthy","11w","20w"),project = "ImmuCell")

toAnalyseSerObj <- com_data

#Check genes.tsv and find mitochondrial related Genes are begin with lower case mt-
toAnalyseSerObj[["percent.mt"]] <- PercentageFeatureSet(toAnalyseSerObj, pattern = "^mt-")

# Visualize QC metrics as a violin plot
VlnPlot(toAnalyseSerObj, features = c("nFeature_RNA","nCount_RNA","percent.mt"),ncol = 3)

#FeatureScatter used to visualize feature to feature relationship
#count_RNA has a nearly 0 Pearson Correlation with mt percent indicates not linearly related
#count_RNA has a nearly 1 Pearson Correaltion with feature_rna indicates positively linearly related
plot1 <- FeatureScatter(toAnalyseSerObj, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(toAnalyseSerObj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
CombinePlots(plots = list(plot1, plot2))

#Filter,2576 cells to 2156 cells
table(toAnalyseSerObj$orig.ident)
toAnalyseSerObj <- subset(toAnalyseSerObj, subset = nFeature_RNA > 200 & nFeature_RNA < 3500 & percent.mt<5)
table(toAnalyseSerObj$orig.ident)

#Normalize
toAnalyseSerObj <- NormalizeData(toAnalyseSerObj)

#find 2000 variable count
toAnalyseSerObj <- FindVariableFeatures(toAnalyseSerObj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(toAnalyseSerObj), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(toAnalyseSerObj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
# If error ocurrs,increse the size of viewport panel
CombinePlots(plots = list(plot1,plot2))

VlnPlot(toAnalyseSerObj,top10[1:9],ncol = 3)
VlnPlot(toAnalyseSerObj,c("Acadvl","Acadl","Sod2"))
#Scaling the data for PCA
all.genes <- rownames(toAnalyseSerObj)
toAnalyseSerObj <- ScaleData(toAnalyseSerObj, features = all.genes)

#Perform PCA
toAnalyseSerObj <- RunPCA(toAnalyseSerObj, features = VariableFeatures(toAnalyseSerObj))

toAnalyseSerObj <- JackStraw(toAnalyseSerObj, num.replicate = 100)
toAnalyseSerObj <- ScoreJackStraw(toAnalyseSerObj,dim = 1:20)
JackStrawPlot(toAnalyseSerObj, dims = 1:20)
ElbowPlot(toAnalyseSerObj)

toAnalyseSerObj <- FindNeighbors(toAnalyseSerObj, dims = 1:20)
toAnalyseSerObj <- FindClusters(toAnalyseSerObj,resolution =0.25)

head(Idents(toAnalyseSerObj),10)

#Run TSNE 
#toAnalyseSerObj <- RunTSNE(toAnalyseSerObj, dims= 1:20)
#DimPlot(toAnalyseSerObj, reduction = "tsne", label = TRUE)
#DimPlot(toAnalyseSerObj, reduction = "tsne", group.by = "orig.ident")

#UMap illustrate the culsters better
toAnalyseSerObj <- RunUMAP(toAnalyseSerObj, dims = 1:10)
DimPlot(toAnalyseSerObj, reduction = "umap", label = TRUE)
DimPlot(toAnalyseSerObj, reduction = "umap", group.by = "orig.ident")


saveRDS(toAnalyseSerObj, file = "CirRes2018.rds")

#Bcell Markers
VlnPlot(toAnalyseSerObj, features = c("Ms4a1", "Cd79a","Mzb1","Cd79b","Ly6d"),idents =c("7","6","2","13")) 
#TCell Markers
VlnPlot(toAnalyseSerObj, features = c("Cxcr6","Icos","Cd3g","Il7r","Cd4","Cd8b1","Cd8a","Nkg7","Rag1","Lck","Cd3d")) 
#Macrophage Markers
VlnPlot(toAnalyseSerObj, features = c("Cxcl2","Cd14","Tnf","Adgre1","Fcgr1","Csf1r","Ccr2","Ly6c2","Il1b","Cd209a","Flt3","Ly6c2"))
#Resident Macrophage Markers
VlnPlot(toAnalyseSerObj, features = c("F13a1","Lyve1","Gas6")) 
#Master Cells Marker
VlnPlot(toAnalyseSerObj, features = c("Furin","Il1rl1","Calca","Cd3d"),ncol = 2) 
#Granulocytes Marker
VlnPlot(toAnalyseSerObj, features = c("S100a8","S100a9","Ngp","Camp"), ncol = 2)
#NK cells
VlnPlot(toAnalyseSerObj, features = c("Klrb1c","Ncr1","Klra8","Klrc1"), ncol = 2)
#MoDCs/dendritic cells
VlnPlot(toAnalyseSerObj, features = c("Cd209a","Cd74","Flt3","H2-Eb1"), ncol = 2) 
#Resident Macrophage
VlnPlot(toAnalyseSerObj, features = c("Adgre1","Csf1r","Fcgr1","Cd68","F13a1","Lyve1","Gas6")) 
#CD8+ TCell
VlnPlot(toAnalyseSerObj, features = c("Cd8a","Cd8b1","Nkg7"))
#Monocyte Marker
VlnPlot(toAnalyseSerObj, features = c("Ly6c2","Ccr2","Csf1r","Adgre1","F10","Lilrb4a"), ncol = 2)

VlnPlot(toAnalyseSerObj, features = c("Trem2"))
VlnPlot(toAnalyseSerObj, features = c("Acadvl"))

FeaturePlot(toAnalyseSerObj, features = c("Ms4a1", "Gnly", "Cd3e", "Cd14", "Fcer1a","Fcgr3","Lyz1", "Lyz2", "Ppbp", "Cd8a"))
FeaturePlot(toAnalyseSerObj, features = c("Cd36","Acadvl"))
FeaturePlot(toAnalyseSerObj, features = c("Atp1a1"))
FeaturePlot(toAnalyseSerObj, features = c("Ccr2"))
FeaturePlot(toAnalyseSerObj, features = c("Acly"))
FeaturePlot(toAnalyseSerObj, features = c("Cpt1a","Cpt2"))
FeaturePlot(toAnalyseSerObj, features = c("Fabp4"))
FeaturePlot(toAnalyseSerObj, features = c("Sod2"))
VlnPlot(toAnalyseSerObj, features = c("Sod2"))
FeaturePlot(toAnalyseSerObj, features = c("Acsl1"))

VlnPlot(toAnalyseSerObj,features = c("Pkm","Gapdh","Akr1a1","Ldha","Eno1","Aldh2","Aldoa","Tpi1","Eno3","Pgam1","Dld","Adh5","Hk3"))

#Load RDS
toAnalyseSerObj <- readRDS("~/Projects/2019:8:19_10X_Matrices_CircRes2018/20230216Trem2Gsea/20230216Trem2Gsea.rds")

FeaturePlot(toAnalyseSerObj,c("Adgre1","Csf1r"),pt.size = 0.2, cols = c("gray","red"))
ggsave(paste(projectName,"/Fea_Adgre1.pdf", sep = ""))

projectName <- "20250909Pim1"#,"Pparg","Pim1","Ccl2","Cd36","Trem2"
FeaturePlot(toAnalyseSerObj,c("Pim1"),split.by = "orig.ident",ncol = 1, pt.size = 0.5)
ggsave(paste(projectName,"/FeaturePlot_Pim1.pdf",sep = ""))

VlnPlot(toAnalyseSerObj,c("Pim1","Cd36","Pparg"))
ggsave(paste(projectName,"/Vln_Pim1_cluster.pdf",sep = ""))

VlnPlot(toAnalyseSerObj,c("Pim1","Cd36","Pparg"),group.by = "lable")
ggsave(paste(projectName,"/Vln_Pim1_lable.pdf",sep = ""))

VlnPlot(toAnalyseSerObj,c("Pim1","Cd36","Pparg"),group.by = "lable",split.by = "orig.ident")
ggsave(paste(projectName,"/Vln_Pim1_lable_orig_ident.pdf",sep = ""))

VlnPlot(toAnalyseSerObj,c("Pim1"),group.by = "lable",split.by = "orig.ident",drop = FALSE)
ggsave(paste(projectName,"/Vln_Pim1_only_lable_orig_ident.pdf",sep = ""))

plot1 <- FeatureScatter(toAnalyseSerObj, feature1 = "Pim1", feature2 = "Cd36",group.by = "lable")
plot1

Macrophage_sub <- subset(toAnalyseSerObj, subset = lable == "Macrophages")
plot1 <- FeatureScatter(Macrophage_sub, feature1 = "Pim1", feature2 = "Cd36",group.by = "lable")
plot1
VlnPlot(Macrophage_sub,"Pim1",group.by = "orig.ident",cols = c("#FFCCCB","#2541CD","#FFB343"))
ggsave(paste(projectName,"/pim1InMacByOrigIdent.pdf",sep = ""))
DimPlot(`20250517ForGrant`, reduction = "umap",split.by = "orig.ident") + ggtitle("")
ggsave(paste(projectName,"/3conditionUmap.pdf",sep = ""))


ref <- ImmGenData()
pro1<-SingleR(toAnalyseSerObj[["RNA"]]$counts,ref,labels = ref$label.main)
toAnalyseSerObj$lable <- pro1$labels
DimPlot(toAnalyseSerObj, reduction = "umap", group.by = "lable")

FeaturePlot(toAnalyseSerObj,c("Cd68","Adgre1"),split.by = "orig.ident")
ggsave(paste(projectName,"/Cd68Adgre1_2condition.pdf",sep = ""))

FeaturePlot(toAnalyseSerObj,c("Pim1"),split.by = "orig.ident")

#Pim1 Analyse 20250909

#Load RDS
toAnalyseSerObj <- readRDS("~/Projects/2019:8:19_10X_Matrices_CircRes2018/20230216Trem2Gsea/20230216Trem2Gsea.rds")

#Lable
ref <- ImmGenData()
pro1<-SingleR(toAnalyseSerObj@assays$RNA@data,ref,labels = ref$label.main)
toAnalyseSerObj$lable <- pro1$labels

toAnalyseSerObj <- subset(toAnalyseSerObj, subset = lable != "Stromal cells" & lable != "Fibroblasts")

#Change Identity from Health to Chow
toAnalyseSerObj$orig.ident <- dplyr::recode(toAnalyseSerObj$orig.ident, "Healthy" = "Chow")

#Label Clusters
new.cluster.ids <- c("T Cell","ResMφ","Monocyte","InflaMφ","MoDC/DC","B-Cell","T Cell","CXCR6+ T Cell","T Cell","CXCR6+ T Cell","Trem2HighMφ", "Granulocytes", "Mixed Cell", "DC")
names(new.cluster.ids) <- levels(toAnalyseSerObj)
toAnalyseSerObj <- RenameIdents(toAnalyseSerObj, new.cluster.ids)

PimGeneList <- c("Pim1","Cd36","Pparg","Ccl2","Trem2","Cd68","Adgre1")
PimGeneList <- c("P4hb","Irg1","Nfe2l2")
for (sel_gene in PimGeneList) {
  FeaturePlot(toAnalyseSerObj,sel_gene,split.by = "orig.ident",cols =c("blue","red"),pt.size = 0.5)& theme(legend.position = "right")
  ggsave(paste(projectName,"/",sel_gene,"FeaPlot.pdf",sep = ""),width = 12, height = 5.8)
  
  VlnPlot(toAnalyseSerObj,sel_gene,idents = c("ResMφ","InflaMφ","Trem2HighMφ"))
  ggsave(paste(projectName,"/",sel_gene,"InMac2.pdf",sep = ""))
  
  VlnPlot(toAnalyseSerObj,sel_gene,group.by = "lable")
  ggsave(paste(projectName,"/",sel_gene,"InAllCellType.pdf",sep = ""))
}

DimPlot(toAnalyseSerObj, reduction = "umap",cols = brewer.pal(10,name = "Set3"),split.by = "orig.ident",group.by = "lable",pt.size = 0.5) + ggtitle("")
ggsave(paste(projectName,"/Umap_2conWithLable.pdf",sep = ""),width = 12, height = 5.8)

FeaturePlot(toAnalyseSerObj,c("Pim1"),split.by = "orig.ident",cols =c("blue","red"),pt.size = 0.5)& theme(legend.position = "right")



VlnPlot(toAnalyseSerObj,"Pim1",group.by = "lable")
VlnPlot(toAnalyseSerObj,"Pparg",group.by = "lable",split.by = "orig.ident")

cellDistri<-table(toAnalyseSerObj$lable)

#Pim1 in 3 samples
toAnalyseSerObj <- readRDS("~/Projects/2019:8:19_10X_Matrices_CircRes2018/20250517ForGrant.rds")
#Change Identity from Health to Chow
toAnalyseSerObj$orig.ident <- dplyr::recode(toAnalyseSerObj$orig.ident, "Healthy" = "Chow")
library(SingleR)
library(org.Mm.eg.db)
#Label the cells
ref <- ImmGenData()
pro1<-SingleR(toAnalyseSerObj[["RNA"]]$counts,ref,labels = ref$label.main)
toAnalyseSerObj$lable <- pro1$labels
DimPlot(toAnalyseSerObj, reduction = "umap", group.by = "lable")
#Macrophage subset
Macrophage_sub <- subset(toAnalyseSerObj, subset = lable == "Macrophages")
VlnPlot(Macrophage_sub,"Pim1",group.by = "orig.ident",cols = c("#FFCCCB","#305CDE","#FFB343"))
ggsave(paste(projectName,"/pim1InMacByOrigIdent.pdf",sep = ""))

library(ggplot2)
VlnPlot(Macrophage_sub,"P4hb",group.by = "orig.ident",cols = c("#FFCCCB","#305CDE","#FFB343"))
ggsave(paste(projectName,"/p4hbInMacByOrigIdent.pdf",sep = ""))

VlnPlot(Macrophage_sub,"Irg1",group.by = "orig.ident",cols = c("#FFCCCB","#305CDE","#FFB343"))
ggsave(paste(projectName,"/Irg1InMacByOrigIdent.pdf",sep = ""))

VlnPlot(Macrophage_sub,"Nfe2l2",group.by = "orig.ident",cols = c("#FFCCCB","#305CDE","#FFB343"))
ggsave(paste(projectName,"/Nfe2l2InMacByOrigIdent.pdf",sep = ""))

FeaturePlot(toAnalyseSerObj,c("P4hb","Irg1","Nfe2l2"),split.by = "orig.ident",cols =c("blue","red"),pt.size = 0.5)& theme(legend.position = "right")
FeaturePlot(toAnalyseSerObj,c("P4hb","Nfe2l2"),split.by = "orig.ident",cols =c("blue","red"),pt.size = 0.5)& theme(legend.position = "right")

toAnalyseSerObj <- subset(toAnalyseSerObj, subset = nFeature_RNA > lowFC & nFeature_RNA < highFC & percent.mt<mtPer)
P4h4HighMac <- subset(Macrophage_sub, subset = `P4hb`> 0)

projectName <- "20260519"

if(!dir.exists(projectName))
{
  dir.create(projectName)
}

genes <- c("Pdia3","Pdia4","Pdia5","Pdia6","Txndc5")

for (gene in genes) {
  FeaturePlot(toAnalyseSerObj,gene,split.by = "orig.ident",cols =c("blue","red"),pt.size = 0.5)& theme(legend.position = "right")
  ggsave(paste(projectName,"/",gene,".pdf",sep = ""))
}

genes <- c("Nfe2l2","P4hb","Pdia3","Pdia4","Pdia5","Hmox1","Pdia6")
for (gene in genes) {
  VlnPlot(toAnalyseSerObj,gene,group.by = "orig.ident",cols = c("red","blue"))
  ggsave(paste(projectName,"/Vln",gene,".pdf",sep = ""))
  VlnPlot(toAnalyseSerObj,gene)
  ggsave(paste(projectName,"/Vln",gene,"AmongCellType.pdf",sep = ""))
  FeaturePlot(toAnalyseSerObj,gene)
  ggsave(paste(projectName,"/Fea",gene,".pdf",sep = ""))
}

DimPlot(toAnalyseSerObj, reduction = "umap")
ggsave(paste(projectName,"/UmapForCellType.pdf",sep = ""))

