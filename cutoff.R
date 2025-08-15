#cutoff PCA--------------------
library(harmony)
all_cutoff <- NormalizeData(all_cutoff)
all_cutoff <- FindVariableFeatures(all_cutoff, selection.method = "vst", nfeatures = 2000)
all_cutoff <- ScaleData(all_cutoff)
all_cutoff <- RunPCA(all_cutoff)

ElbowPlot(all_cutoff)

ref_cells <- WhichCells(all_cutoff, expression = condition_group == "WT_control")
ref_samples <- unique(all_cutoff$sample[ref_cells])
all_cutoff <- RunHarmony(all_cutoff, group.by.vars = "sample", reference_value = ref_samples)

all_cutoff@reductions$pca <- all_cutoff@reductions$harmony
all_cutoff <- RunUMAP(all_cutoff, dims = 1:20, reduction = "harmony")
all_cutoff <- FindNeighbors(all_cutoff, dims = 1:20, reduction = "harmony")
all_cutoff <- FindClusters(all_cutoff, resolution = 0.5)

all_cutoff$cutoff <- ifelse(grepl("^mt10_", colnames(all_cutoff)), "mt10", "mt20")
table(all_cutoff$cutoff)
head(colnames(all_cutoff))

DimPlot(all_cutoff, group.by = "group", split.by = "cutoff") + ggtitle("UMAP: cutoff comparison")



#DEA
mt10_pca <- subset(all_cutoff, subset = cutoff == "mt10")
mt10_pca <- JoinLayers(mt10_pca)
mt20_pca <- subset(all_cutoff, subset = cutoff == "mt20")
mt20_pca <- JoinLayers(mt20_pca)
Idents(mt10_pca) <- mt10_pca$time
Idents(mt20_pca) <- mt20_pca$time
mt10_marker_time <- FindMarkers(mt10_pca, ident.1 = "acute", ident.2 = "long")
mt20_marker_time <- FindMarkers(mt20_pca, ident.1 = "acute", ident.2 = "long")

mt10_unique_deg <- setdiff(rownames(mt10_marker_time), rownames(mt20_marker_time))
mt20_unique_deg <- setdiff(rownames(mt20_marker_time), rownames(mt10_marker_time))

mt10_only_marker <- mt10_marker_time[mt10_unique_deg, ]
mt20_only_marker <- mt20_marker_time[mt20_unique_deg, ]

write.csv(mt10_only_marker, file = "mt10_only_marker.csv")
write.csv(mt20_only_marker, file = "mt20_only_marker.csv")





#find mt20 only cells--------------------------
mt10_cells <- gsub("^mt10_", "", colnames(mt10_pca))
mt20_cells <- gsub("^mt20_", "", colnames(mt20_pca))

mt20_only_barcodes <- setdiff(mt20_cells, mt10_cells)

mt20_only_cells <- colnames(mt20_pca)[gsub("^mt20_", "", colnames(mt20_pca)) %in% mt20_only_barcodes]

mt20_pca$mt20_only <- ifelse(colnames(mt20_pca) %in% mt20_only_cells, "mt20_only", "shared")
mt20_only_cells_seurat <- subset(mt20_pca, subset = mt20_pca$mt20_only == "mt20_only")
table(mt20_only_cells_seurat$gender)

DimPlot(mt20_pca, group.by = "mt20_only", reduction = "umap") + ggtitle("UMAP: Mito 20% cutoff") # 750 500

mt20_pca <- FindClusters(mt20_pca, resolution = 0.2)

DimPlot(mt20_pca, group.by = "seurat_clusters", reduction = "umap", label = TRUE)

mt20_all_markers <- FindAllMarkers(mt20_pca, only.pos = TRUE, 
                                   min.pct = 0.2, logfc.threshold = 0.25,
                                   test.use = "t")


Idents(mt20_pca) <- "seurat_clusters"
table(Idents(mt20_pca))
levels(Idents(mt20_pca))

markers_cluster11 <- FindMarkers(object = mt20_pca, 
                                 ident.1 = "11",
                                 group.by = "seurat_clusters",
                                 min.pct = 0.2,
                                 logfc.threshold = 0.25,
                                 test.use = "t",
                                 only.pos = TRUE)
head(markers_cluster11[order(markers_cluster11$avg_log2FC, decreasing = TRUE), ], 20)

mt20_8_11 <- subset(mt20_pca, idents = c("11", "8"))

mt20_8_11 <- NormalizeData(mt20_8_11)
mt20_8_11 <- FindVariableFeatures(mt20_8_11, selection.method = "vst", nfeatures = 2000)
mt20_8_11 <- ScaleData(mt20_8_11)

mt20_8_11 <- RunPCA(mt20_8_11)
ElbowPlot(mt20_8_11)
mt20_8_11 <- RunUMAP(mt20_8_11, dims = 1:20, reduction = "pca")
mt20_8_11 <- FindNeighbors(mt20_8_11, dims = 1:20, reduction = "pca")
mt20_8_11 <- FindClusters(mt20_8_11, resolution = 0.5)

DimPlot(mt20_8_11, group.by = "seurat_clusters", reduction = "umap", label = TRUE, repel = TRUE)
DimPlot(mt20_8_11, group.by = "mt20_only", reduction = "umap", label = TRUE, repel = TRUE)




#save
saveRDS(mt20_only_cells_seurat, file = "mt20_only_cells_seurat.rds")
write.csv(markers_cluster11, file = "mt20_only_cluster11_marker.csv")

saveRDS(mt10_pca, file = "mt10_pca.rds")
saveRDS(mt20_pca, file = "mt20_pca.rds")
saveRDS(all_cutoff, file = "all_cutoff.rds")

mt20_pca <- readRDS("mt20_pca.rds")

write.csv(mt20_all_markers, file = "mt20_all_markers.csv")
clusters <- unique(mt20_all_markers$cluster)
for(cl in clusters){
  df <- mt20_all_markers[mt20_all_markers$cluster == cl, ]
  df <- df[order(df$avg_log2FC, decreasing = TRUE), ]
  df <- head(df, 50)
  write.csv(df, file = paste0("mt20_markers_", cl, "_top50.csv"),
            row.names = FALSE)
}
