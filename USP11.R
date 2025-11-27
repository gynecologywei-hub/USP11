###############fig1A####################
library(Seurat)
library(SeuratObject)
library(tidyverse)
library(harmony)
library(patchwork)
library(dplyr)
setwd("Source_Data/")
sce<-readRDS("sce.rds")
#########QC##########
sce[["percent.mt"]] <- PercentageFeatureSet(sce,pattern = "^mt-")
sce[["percent.rb"]] <- PercentageFeatureSet(sce, pattern = "^rp")
sce<- subset(sce, subset = nFeature_RNA > 200 & nCount_RNA< 5000& percent.mt < 30 & percent.rb<40 )
sce<- NormalizeData(sce)
sce<- FindVariableFeatures(sce,nfeatures = 2000)
sce<- ScaleData(sce,
                vars.to.regress = c("percent.mt", "nFeature_RNA","nCount_RNA","percent.rb"),
                verbose = FALSE)
sce<- RunPCA(sce,dims = 1:40, verbose = FALSE)
sce<- RunHarmony(sce,group.by.vars="orig.ident", reduction.save="harmony")
ElbowPlot(sce)
sce<- FindNeighbors(sce,  dims = 1:40)
sce<- FindClusters(sce,resolution = 1)
sce<-RunUMAP(sce,  reduction = "harmony", dims = 1:40)
######DEGs#########
logFCfilter=1
adjPvalFilter=0.05
Idents(sce)<-"seurat_clusters"
all.markers<- FindAllMarkers(sce,
                               only.pos =T, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.25)
sig.markers=all.markers[(abs(as.numeric(as.vector(all.markers$avg_log2FC)))>logFCfilter & as.numeric(as.vector(all.markers$p_val_adj))<adjPvalFilter),]
##########Tcell ann########
Tcell<-subset(sce,celltype="Tcell")
Tcell<- NormalizeData(Tcell)
Tcell<- FindVariableFeatures(Tcell,nfeatures = 2000)
Tcell<- ScaleData(Tcell,
                vars.to.regress = c("percent.mt", "nFeature_RNA","nCount_RNA","percent.rb"),
                verbose = FALSE)
Tcell<- RunPCA(Tcell,dims = 1:40, verbose = FALSE)
Tcell<-RunHarmony(Tcell,group.by.vars="orig.ident", reduction.save="harmony")
ElbowPlot(Tcell)
Tcell<- FindNeighbors(Tcell,  dims = 1:40)
Tcell<- FindClusters(Tcell,  resolution = 1)
saverds("Tell.rds")
##########CD4 or CD8Tcell ann########
######CD4#########
CD4Tcell<-subset(Tcell,celltype="CD4Tcell")
CD4Tcell<- NormalizeData(CD4Tcell)
CD4Tcell<- FindVariableFeatures(CD4Tcell,nfeatures = 2000)
CD4Tcell<- ScaleData(CD4Tcell,
                vars.to.regress = c("percent.mt", "nFeature_RNA","nCount_RNA","percent.rb"),
                verbose = FALSE)
CD4Tcell<- RunPCA(CD4Tcell,dims = 1:40, verbose = FALSE)
CD4Tcell<-RunHarmony(CD4Tcell,group.by.vars="orig.ident", reduction.save="harmony")
ElbowPlot(Tcell)
CD4Tcell<- FindNeighbors(CD4Tcell,  dims = 1:40)
CD4Tcell<- FindClusters(CD4Tcell,  resolution = 0.6)
saverds("CD4Tell.rds")
#####CD8########
CD8Tcell<-subset(Tcell,celltype="CD8Tcell")
CD8Tcell<- NormalizeData(CD8Tcell)
CD8Tcell<- FindVariableFeatures(CD8Tcell,nfeatures = 2000)
CD8Tcell<- ScaleData(CD4Tcell,
                vars.to.regress = c("percent.mt", "nFeature_RNA","nCount_RNA","percent.rb"),
                verbose = FALSE)
CD8Tcell<- RunPCA(sce,dims = 1:40, verbose = FALSE)
CD8Tcell<-RunHarmony(CD8Tcell,group.by.vars="orig.ident", reduction.save="harmony")
ElbowPlot(Tcell)
CD8Tcell<- FindNeighbors(CD8Tcell,  dims = 1:40)
CD8Tcell<- FindClusters(CD8Tcell,  resolution = 0.6)
saverds("CD8Tell.rds")
###########figB##########
markers<-c('Foxp3','Tigit','Tnfrsf4','Tnfrsf9','Stat1','Ikzf4','Rora',
           'Ctla4','Il17a','Dkk3','Il23r','Cd28','Rorc','Il22','Ifng',
           'Ccr7','Nkg7','Prf1','Gzmb','Gzmk','Layn','Eomes','Cd44','Gzma',
           'Tk1','Mki67','Stmn1')
gene_cell_exp <- AverageExpression(Tcell,
                                   features =markers,
                                   group.by = 'subcelltype',
                                   slot = 'data') 
gene_cell_exp <- as.data.frame(gene_cell_exp$RNA)
library(ComplexHeatmap)
df <- data.frame(colnames(gene_cell_exp))
colnames(df) <- 'celltype'
colnames(df) <- 'celltype'
top_anno = HeatmapAnnotation(df = df,                             border = T,
                             show_annotation_name = F,
                             gp = gpar(col = 'black'),
                             col = list(celltype = c("CD4+Treg"="#8DD3C7",
                                                     "CD4+Th17"="#FB8072",
                                                     "CD8+TCM"="#FFE0E0",
                                                     "CD8+CTL"="#C8DEF9",
                                                     "CD8+TEX"="#F8F398",
                                                     "CD8+ProT"="#CAFFCA"
                             )))
library(scales)
marker_exp <- t(scale(t(gene_cell_exp), scale = T, center = T))
marker_exp <- rescale(marker_exp, to = c(-1, 1))
col_palette <- colorRampPalette(c("#313695", "#4575B4", "#74ADD1", 
                                  "#ABD9E9", "#FFFFBF", 
                                  "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"))(100)
Heatmap(marker_exp,
        cluster_rows = F,
        cluster_columns = F,
        show_column_names = F,
        show_row_names = T,
        column_title = NULL,
        heatmap_legend_param = list(
          title=' '),
        col = col_palette,
        border = 'white',
        rect_gp = gpar(col = "white", lwd = 2),
        row_names_gp = gpar(fontsize = 6),
        column_names_gp = gpar(fontsize = 10),
        top_annotation = top_anno
)
############Fig1C or Sfig1A
library(ggplot2)
library(ggstatsplot)
library(ggthemes)
library(ggsci)
library(WRS2) # for data
library(afex) # to run ANOVA
df<- read.table("Tcell_ratio.txt",header = T,sep = "\t")
#####CD4 and CD8 Tcell proportion###########
plot<-ggbetweenstats(
  data    = df, 
  x       = group,
  y       = Proportion, 
  p.adjust.method = "bonferroni",
  pairwise.display = "significant",
  type="nonparametric",
  ggstatsplot.layer=T,
  title   = "",)+
scale_color_manual(values = c("WT"="#1F77B4","KO"="#D52728"))+theme_bw()
ggsave("cell_proportion.pdf", plot,
       width = 6,         
       height = 6,
       device = cairo_pdf)  

###########Fig1D or SFig.1B,C
library(Seurat)
library(dplyr)
library(monocle)
##eg###
counts_matrix <- LayerData(CD8 Tcell, 
                           assay = "RNA", layer = "counts")
CD8_expr <- as.sparse(counts_matrix)
CD8Tcell_idents<-CD8Tcell@meta.data
CD8_features <-as.matrix(CD8_expr[,1])
CD8_features [,1] <-row.names(CD8_features )
colnames(CD8_features )[1] <-c("gene_short_name")
CD8_features <-data.frame(CD8_features)
CD8Tcell_idents <- new("AnnotatedDataFrame", data =CD8Tcell_idents)
CD8_features<- new("AnnotatedDataFrame", data =CD8_features)
CD8_monocle <- newCellDataSet(as.matrix(CD8_expr),
                                phenoData =CD8_features, 
                                featureData = mouse_features, 
                                expressionFamily=negbinomial.size())

CD8_monocle <- estimateSizeFactors(CD8_monocle)
CD8_monocle <- estimateDispersions(CD8_monocle)
CD8_monocle <- detectGenes(CD8_monocle, min_expr = 0.1)
print(head(fData(CD8_monocle)))
print(head(pData(CD8_monocle)))
expressed_genes <- row.names(subset(fData(CD8_monocle), num_cells_expressed >= 10))
pData(CD8_monocle)$Total_mRNAs <- Matrix::colSums(exprs(CD8_monocle))#将UMI加入cds
CD8_monocle <-CD8_monocle[,pData(CD8_monocle)$Total_mRNAs < 1e6]

#differentialGeneTest
CD8_monocle  <-CD8_monocle 
diff_test_res_CD8_monocle <- differentialGeneTest(CD8_monocle ,
                                                          fullModelFormulaStr = "~celltype")
ordering_genes <- row.names(diff_test_res_CD8_monocle )[order(diff_test_res_CD8_monocle $qval)][1:2000]#或者选择前多少的基因
cds_DGT_CD8_monocle<- setOrderingFilter(cds_DGT_CD8_monocle , ordering_genes)
plot_ordering_genes(cds_DGT_CD8_monocle)

CD8_monocle_cds<- reduceDimension(
cds_DGT_CD8_monocle,
max_components = 2,
reduction_method = "DDRTree")
CD8_monocle2<-orderCells(CD8_monocle_cds)
saverds("CD8_monocle2.rds")
pseudotime<-CD8_monocle2$pseudotime
state<-CD8_monocle2$state
pseudotime_state<-as.data.frame(cbind(pseudotime_state))
CD8Tcell<-readrds("CD8Tcell.rds")
CD8_metadata<-CD8Tcell@metadata
CD8_metadata<-cbind(pseudotime_state,CD8_metadata)
write.csv(CD8_metadata,file="CD8_metadata.csv")
df <- read.delim("CD8Tcell_pseudotime.txt", sep = "\t", header = TRUE)
mean_values <- aggregate(pseudotime ~  group+celltype, data = df, FUN = mean)
print(mean_values)
ggplot(mean_values, aes(x = celltype, y = pseudotime, 
                        color = group, group = group)) +  
  geom_point(size = 2, alpha = 0.8) +  
  geom_smooth(method = "loess", se = FALSE, linewidth = 1, span = 0.5) +  theme_minimal() +
  labs(
    title = "Average Pseudotime by Treatment and Cluster",
    x = "celltype",
    y = "Average Pseudotime",
    color = "Group"
  ) +
  scale_x_discrete(breaks = unique(mean_values$celltype)) +
  scale_color_manual(values = c(WT" = "#1F77B4", "KO" = "#D52728")) +
  coord_cartesian(ylim = c(0, 30))  
library(ggplot2)
library(ggstatsplot)
library(ggthemes)
library(ggsci)
library(WRS2) # for data
library(afex) # to run ANOVA
plot<-ggbetweenstats(
  data    = df, 
  x       = group,
  y       = pseudotime, 
  p.adjust.method = "bonferroni",
  pairwise.display = "significant",
  type="nonparametric",
  ggstatsplot.layer=T,
  title   = "",)+
scale_color_manual(values = c("WT"="#1F77B4","KO"="#D52728"))+theme_bw()
ggsave("CD8Tcell_pseudotime.pdf", plot,
       width = 6,         
       height = 6,
       device = cairo_pdf)  

###########Fig1E and SFig.1C
######eg#########
library(tidyverse)
library(fgsea)
library(msigdbr)
Tcell<-subset(CD8Tcell,celltype="CD8Tcell_KO")
Idents(CD8Tcell_KO)<-"State"
all.markers<- FindAllMarkers(CD8Tcell_KO,
                               only.pos =T, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.25)
sig_genes <- all.markers %>% 
  filter(p_val<0.05) %>%
  arrange(cluster,p_val<0.05)
table(sig_genes$cluster)
hallmark_gene_sets <- msigdbr(species = "Mus musculus", category = "H")
pathways <- split(hallmark_gene_sets$gene_symbol,
                  hallmark_gene_sets$gs_name)
  results_list <- list()
  
  clusters <- unique(sig_genes$cluster)
  
  for(clust in clusters) {
    cluster_data <- sig_genes %>% filter(cluster == clust)
    
    ranked_genes <- cluster_data$avg_log2FC
    names(ranked_genes) <- cluster_data$gene
    

    ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]
    

    set.seed(42)     fgsea_res <- fgsea(pathways = pathways, 
                       stats = ranked_genes,
                       minSize = 5,
                       maxSize = 5000)
    

    results_list[[as.character(clust)]] <- fgsea_res %>%
      as_tibble() %>%
      arrange(pval) %>%
      mutate(cluster = clust)
  }
  
all_results <- bind_rows(results_list)
all_results_df <- as.data.frame(all_results)
sig_results <- all_results %>% filter(pval < 0.05)
write.csv(sig_results,file="CD8_KO_state_hallmark.csv")
#############Fig1F or SFig.1D###################
####eg########
CD8Tcell_SCENIC <- open_loom("CD8Tcell_SCENIC.loom")
regulons_incidMat <- get_regulons(sce_SCENIC, column.attr.name="Regulons")
regulons <- regulonsToGeneLists(regulons_incidMat)
class(regulons)
regulonAUC <- get_regulons_AUC(sce_SCENIC, column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(sce_SCENIC)
CD8T<- readRDS("CD8T.rds")
next_regulonAUC <- regulonAUC[,match(colnames(CD8T),colnames(regulonAUC))]
dim(next_regulonAUC)
regulon_AUC <- regulonAUC@NAMES
CD8T@meta.data = cbind(CD8T@meta.data ,t(assay(next_regulonAUC[regulon_AUC,])))
metadata<-CD8T@metadata
wrtie.csv(metadata,file="CD8T_metadata.csv")
tf_columns <- 3:ncol(metadata)
keep_columns <- sapply(tf_columns, function(col) any(metadata[, col] >= 0.2, na.rm = TRUE))
filtered_data <- metadata[, c(1:3, tf_columns[keep_columns])]
result <- filtered_data %>%
  group_by(celltype,group) %>%
  summarise(across(everything(), mean, na.rm = TRUE), .groups = "drop")
tf_data <- as.matrix(result[, -(1:3)])
tf_data_scaled <- scale(tf_data)
rownames(tf_data) <- paste(result$celltype,result$group)
anno_col <- data.frame(
  celltype = result$celltype,
  group = result$group,
  row.names = rownames(tf_data)
)

ann_colors <- list(
  group = c(
    'KO'="#D52728",
    "WT"="#1F77B4"
  ),
 celltype = c(
"CD8+TCM"="#FFE0E0",
"CD8+CTL"="#C8DEF9",
"CD8+TEX"="#F8F398",
"CD8+ProT"="#CAFFCA"
  )

)
pheatmap(
  t(tf_data),
  color = colorRampPalette(c("#1F77B4", "white", "#D52728"))(100),
  annotation_col = anno_col,
  show_colnames = F,
  show_rownames = T,
  cluster_cols = F,
  cluster_rows = T,
  fontsize_row = 6,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  annotation_colors = ann_colors,
  scale = "row"
)