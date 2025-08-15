table(all_mt20$group)
library(ggplot2)

# wt acute
wt_acute <- subset(all_mt20, subset = all_mt20$group == "WT_control_acute")
table(wt_acute$group)

wt_acute <- FindClusters(wt_acute, resolution = 0.5)
DimPlot(wt_acute, group.by = "seurat_clusters", reduction = "umap", label = TRUE, repel = TRUE) + 
  ggtitle("unlabeled UMAP: WT (acute)") # 1100 600

wt_acute <- JoinLayers(wt_acute)
wt_acute_marker <- FindAllMarkers(
  wt_acute, only.pos = TRUE,
  min.pct = 0.2, logfc.threshold = 0.25, test.use = "t"
)
write.csv(wt_acute_marker, file = "wt_acute_marker_genes.csv")

library(dplyr)
install.packages("readr")
library(readr)

clusters <- unique(wt_acute_marker$cluster)

for (cl in clusters) {
  top_markers <- wt_acute_marker %>%
    filter(cluster == cl) %>%
    arrange(desc(avg_log2FC)) %>%   # or the relevant statistic column
    slice_head(n = 50)
  
  write_csv(top_markers, paste0("wt_acute_cluster_", cl, "_top50.csv"))
}

wt_acute_marker %>% filter(cluster == 0) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 1) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 2) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 3) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 4) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 5) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 6) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 7) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 8) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 9) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 10) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 11) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 12) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 13) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 14) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 15) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 16) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 17) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 18) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 19) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 20) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 21) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 12) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 23) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 24) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)

FeaturePlot(wt_acute, features = c("Omp", "Gnal", "Adcy3", "Gng13", "Cnga2", "Nqo1", "Cartpt", "Slc1a2"))
DotPlot(wt_acute, features = c("Omp", "Adcy3", "Gnal", "Slc1a2")) + RotatedAxis()
FeaturePlot(wt_acute, features = c("Ascl1", "Neurog1", "Lhx2", "Prom1", "Scgn", "Omp", "Mgmt"))


new_label <- c("mOSNs", "mOSNs", "mOSNs", "mOSNs", "iOSNs", "iOSNs", "iOSNs",
               "mOSNs", "Fibroblasts", "SUS cells",
               "Macrophages", "Neurogenic progenitors", "Bowman’s gland cells", "iOSNs",
               "OECs", "HBCs", "mOSNs", "Olfactory gland secretory cells",
               "T cells", "GBCs", "MCCs", "Club / Airway secretory cells",
               "B cells", "Ionocytes", "Necklace OSNs")

names(new_label) <- levels(wt_acute)
wt_acute<- RenameIdents(wt_acute, new_label)
wt_acute$celltype <- Idents(wt_acute)

DimPlot(wt_acute, group.by = "celltype", reduction = "umap", label = TRUE, repel = TRUE) + 
  ggtitle("UMAP: WT (acute)") # 1100 600
DimPlot(wt_acute, group.by = "mt20_only", reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("High percent_mito - WT acute")





# COV acute
cov_acute <- subset(all_mt20, subset = all_mt20$group == "WT_infected_acute")
table(cov_acute$group)

cov_acute <- FindClusters(cov_acute, resolution = 0.5)
DimPlot(cov_acute, group.by = "seurat_clusters", reduction = "umap", label = TRUE, repel = TRUE)

cov_acute_marker <- FindAllMarkers(
  cov_acute, only.pos = TRUE,
  min.pct = 0.2, logfc.threshold = 0.25, test.use = "t"
)
wt_acute_marker %>% filter(cluster == 0) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 1) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 2) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 3) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 4) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 5) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 6) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 7) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 8) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 9) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 10) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 11) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 12) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 13) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 14) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 15) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 16) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 17) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 18) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 19) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 20) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)
wt_acute_marker %>% filter(cluster == 21) %>% arrange(desc(avg_log2FC)) %>% slice_head(n = 20)











#mt20
DimPlot(all_mt20, group.by = "seurat_clusters", reduction = "umap", label = TRUE, repel = TRUE)

new_label <- c("mOSNs", "mOSNs", "mOSNs", "mOSNs", "iOSNs", "iOSNs", "iOSNs",
               "mOSNs", "Fibroblasts", "SUS cells",
               "Macrophages", "Neurogenic progenitors", "Bowman’s gland cells", "iOSNs",
               "OECs", "HBCs", "mOSNs", "Olfactory gland secretory cells",
               "T cells", "GBCs", "MCCs", "Club / Airway secretory cells",
               "B cells", "Ionocytes", "Necklace OSNs")

names(new_label) <- levels(all_mt20)
all_mt20<- RenameIdents(all_mt20, new_label)
all_mt20$celltype <- Idents(all_mt20)

DimPlot(all_mt20, group.by = "celltype", reduction = "umap", label = TRUE, repel = TRUE) + 
  ggtitle("UMAP: all samples") # 1100 600
DimPlot(all_mt20, group.by = "mt20_only", reduction = "umap", label = TRUE, repel = TRUE) +
  ggtitle("High percent_mito")
