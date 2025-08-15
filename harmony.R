library(ggrepel)
all_mt20 <- readRDS("all_mt20.rds")
all_mt20 <- readRDS("all_mt20_umap.rds")
#mt20 pca
all_mt20 <- NormalizeData(all_mt20)
all_mt20 <- FindVariableFeatures(all_mt20, selection.method = "vst", nfeatures = 2000)
all_mt20 <- ScaleData(all_mt20)
all_mt20 <- RunPCA(all_mt20)

DimPlot(all_mt20, reduction = "pca", group.by = "condition_group")
pca_by_sample

ElbowPlot(all_mt20)

ref_cells <- WhichCells(all_mt20, expression = condition_group == "WT_control")
ref_samples <- unique(all_mt20$sample[ref_cells])

table(all_mt20$sample)
ref_samples
all_mt20$sample <- factor(all_mt20$sample)
ref_samples %in% levels(all_mt20$sample)
table(all_mt20$sample[all_mt20$condition_group == "WT_control"],
      all_mt20$time[all_mt20$condition_group == "WT_control"])

all_mt20 <- RunHarmony(all_mt20, 
                       group.by.vars = "sample",
                       dims.use = 1:20,
                       reduction.use = "pca",
                       reference_value = ref_samples,
                       theta = 1,
                       verbose = TRUE)

all_mt20 <- RunUMAP(all_mt20, dims = 1:20, reduction = "harmony")
all_mt20 <- FindNeighbors(all_mt20, dims = 1:20, reduction = "harmony")
all_mt20 <- FindClusters(all_mt20, resolution = 0.5)
saveRDS(all_mt20, file = "all_mt20_umap.rds")

umap_before <- DimPlot(all_mt20, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE)
umap_before
umap_after <- DimPlot(all_mt20, reduction = "umap", group.by = "group", label = TRUE, repel = TRUE)
umap_after

all_mt20_wt <- subset(all_mt20, subset = all_mt20$condition_group == "WT_control")
all_mt20_wt_after <- subset(all_mt20, subset = all_mt20$condition_group == "WT_control")
umap_before_wt <- DimPlot(all_mt20_wt, reduction = "umap", group.by = "group", label = TRUE, repel = TRUE)
umap_before_wt
umap_after_wt <- DimPlot(all_mt20_wt_after, reduction = "umap", group.by = "group", label = TRUE, repel = TRUE)
umap_after_wt



#color & order
cond_levels <- c("WT_control", "WT_infected", "AD_control", "AD_infected")
cond_cols <- c(
  WT_control = "#4DBBD5",
  WT_infected = "#E64B35",
  AD_control = "#3C5488",
  AD_infected = "#F39B7F"
)

# 1.Before vs After PCA (sample-level)
sample_level_from_reduction <- function(obj, reduction = "pca", ndims = 20,
                                        group_col = "condition_group",
                                        label_col = "sample",
                                        shape_col = "time") {
  emb <- Embeddings(obj, reduction)[, 1:ndims, drop = FALSE] |> as.data.frame()
  emb[[label_col]] <- obj[[label_col]][, 1]
  emb[[group_col]] <- obj[[group_col]][, 1]
  emb[[shape_col]] <- obj[[shape_col]][, 1]
  
  agg <- emb |>
    group_by(.data[[label_col]], .data[[group_col]], .data[[shape_col]]) |>
    summarise(across(where(is.numeric), median), .groups = "drop")
  
  pc <- prcomp(as.matrix(agg |> select(where(is.numeric))), scale. = TRUE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  
  df <- cbind(agg[, 1:3], as.data.frame(pc$x[, 1:2]))
  names(df)[(ncol(df) - 1):ncol(df)] <- c("PC1", "PC2")
  df[[group_col]] <- factor(df[[group_col]], levels = cond_levels)
  list(df = df, ve = ve)
}

before <- sample_level_from_reduction(all_mt20, reduction = "pca", ndims = 20)
after  <- sample_level_from_reduction(all_mt20, reduction = "harmony", ndims = 20)
xlim12 <- range(c(before$df$PC1, after$df$PC1))
ylim12 <- range(c(before$df$PC2, after$df$PC2))

p_before <- ggplot(before$df, aes(PC1, PC2, color = condition_group, shape = time, label = sample)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3) +
  scale_color_manual(values = cond_cols, drop = FALSE) +
  xlim(xlim12) + ylim(ylim12) +
  theme_minimal() +
  labs(title = "Before: PCA (sample-level)",
       x = paste0("PC1 (", before$ve[1], "%)"),
       y = paste0("PC2 (", before$ve[2], "%)"))

p_after <- ggplot(after$df, aes(PC1, PC2, color = condition_group, shape = time, label = sample)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3) +
  scale_color_manual(values = cond_cols, drop = FALSE) +
  xlim(xlim12) + ylim(ylim12) +
  theme_minimal() +
  labs(title = "After: Harmony (sample-level)",
       x = paste0("PC1 (", after$ve[1], "%)"),
       y = paste0("PC2 (", after$ve[2], "%)"))

plot_pca_comparison <- p_before | p_after

#2. Sample-level Harmony plot (no PCA)
harmony_df <- Embeddings(all_mt20, "harmony")[, 1:2] %>% as.data.frame()
colnames(harmony_df) <- c("Harmony1", "Harmony2")
harmony_df$sample <- all_mt20$sample
harmony_df$condition_group <- all_mt20$condition_group
harmony_df$time <- all_mt20$time

harmony_sample <- harmony_df %>%
  group_by(sample, condition_group, time) %>%
  summarise(Harmony1 = median(Harmony1), Harmony2 = median(Harmony2), .groups = "drop")

harmony_sample$condition_group <- factor(harmony_sample$condition_group, levels = cond_levels)

plot_harmony_sample <- ggplot(harmony_sample, aes(Harmony1, Harmony2, color = condition_group, shape = time, label = sample)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3, max.overlaps = Inf) +
  scale_color_manual(values = cond_cols, drop = FALSE) +
  theme_minimal() +
  labs(title = "Sample-level Harmony Embedding (no PCA)",
       x = "Harmony 1", y = "Harmony 2")



#display all 2 together
plot_pca_comparison / plot_harmony_sample + plot_layout(heights = c(1, 1))







library(dplyr)
library(tidyr)
library(ggplot2)

#sample-level medians for a reduction
sample_medians <- function(obj, red, dims = 1:20) {
  emb <- Embeddings(obj, red)[, dims, drop = FALSE]
  df  <- as.data.frame(emb)
  df$sample <- obj$sample
  df$time   <- obj$time
  df$condition_group <- obj$condition_group
  df %>%
    group_by(sample, condition_group, time) %>%
    summarise(across(where(is.numeric), median), .groups = "drop")
}

wt_pca   <- sample_medians(all_mt20, "pca",     1:20) %>% filter(condition_group == "WT_control")
wt_harm  <- sample_medians(all_mt20, "harmony", 1:20) %>% filter(condition_group == "WT_control")

# centroid per timepoint
centroid <- function(df) df %>% group_by(time) %>% summarise(across(where(is.numeric), mean), .groups = "drop")

pc_cent  <- centroid(wt_pca)
hm_cent  <- centroid(wt_harm)

# Euclidean distance between acute and long centroids
dist_pc <- sqrt(sum((pc_cent[pc_cent$time=="acute", -1] - pc_cent[pc_cent$time=="long", -1])^2))
dist_hm <- sqrt(sum((hm_cent[hm_cent$time=="acute", -1] - hm_cent[hm_cent$time=="long", -1])^2))

cat("WT_control centroid distance (acute vs long):\n",
    "PCA   =", round(dist_pc, 3), "\n",
    "Harmony =", round(dist_hm, 3), "\n")
