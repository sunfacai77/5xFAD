install.packages("scCustomize")
library(scCustomize)
library(ggplot2)

#try acute---------------------
acute_combined <- JoinLayers(acute_combined, assay = "RNA")
saveRDS(acute_combined, file = "acute_combined_raw_layers.rds")
acute_combined <- readRDS("acute_combined_raw_layers.rds")


class(acute_combined)
class(acute_combined@assays$RNA)
dim(acute_combined@assays$RNA$counts)
head(acute_combined$percent.mt)

#cut percent.mt is na
all_cellnames <- colnames(acute_combined[["RNA"]])
valid_index <- colnames(acute_combined)[!is.na(acute_combined$percent.mt)]
cells_to_keep <- all_cellnames[valid_index]

colnames(acute_combined) <- colnames(acute_combined[["RNA"]])

cells_to_keep <- rownames(acute_combined[["RNA"]][!is.na(acute_combined$percent.mt), ])
length(intersect(cells_to_keep, colnames(acute_combined[["RNA"]])))

cells_to_keep <- trimws(cells_to_keep)
sum(cells_to_keep %in% colnames())

DefaultAssay(acute_combined)
Assays(acute_combined)
head(valid_index)
head(cells_to_keep)
head(colnames(acute_combined))
head(colnames(acute_combined[["RNA"]]))

acute_combined_mt <- subset(acute_combined, cells = cells_to_keep)
ncol(acute_combined_mt)

acute_combined_mt$percent_mito <- acute_combined_mt$percent.mt
saveRDS(acute_combined_mt, file = "acute_all_mt.rds")

acute_combined_mt <- readRDS("acute_all_mt.rds")
#graphs
p1 <- QC_Plots_Genes(seurat_object = acute_combined_mt, low_cutoff = 600, high_cutoff = 5500)
p2 <- QC_Plots_UMIs(seurat_object = acute_combined_mt, low_cutoff = 1200, high_cutoff = 45000)
p3 <- QC_Plots_Mito(seurat_object = acute_combined_mt, high_cutoff = 20)
p4 <- QC_Plots_Complexity(seurat_object = acute_combined_mt, high_cutoff = 0.8)
wrap_plots(p1, p2, p3, ncol = 2)





#all_combined-------------------------
#cut percent.mt is na
all_combined_mt <- subset(all_combined, subset = !is.na(percent.mt))
ncol(all_combined_mt)
table(all_combined$time)


all_combined_mt$percent_mito <- all_combined_mt$percent.mt
saveRDS(all_combined_mt, file = "all_mt.rds")

all_combined_mt <- readRDS("all_mt.rds")

Idents(all_combined) <- "time"
Idents(all_combined_mt) <- "time"
table(all_combined_mt$time)
Idents(all_combined_mt) <- "gender"

p1 <- QC_Plots_Genes(seurat_object = all_combined_mt, low_cutoff = 600, high_cutoff = 5500)
p2 <- QC_Plots_UMIs(seurat_object = all_combined_mt, low_cutoff = 1200, high_cutoff = 45000)
p3 <- QC_Plots_Mito(seurat_object = all_combined_mt, high_cutoff = 20)


p5 <- QC_Plot_GenevsFeature(seurat_object = all_combined_mt, feature1 = "percent_mito", low_cutoff_gene = 200,
                      high_cutoff_gene = 5500, high_cutoff_feature = 20) + ggtitle("Gene vs. Percent Mito per Cell")
p5

summary(all_combined_mt$nFeature_RNA)

print(p3)
print(p1)
print(p2)




# see conditions----------------------------------------
# in acute
#gender
Idents(acute_combined_mt) <- "gender"
p_acute_gender <- QC_Plots_Mito(seurat_object = acute_combined_mt, high_cutoff = 20)
p_acute_gender





#filter--------------------------------
# 10 & 20
all_combined_mt$group <- paste(all_combined_mt$condition_group, all_combined_mt$time, sep = "_")
table(all_combined_mt$group)

VlnPlot(all_combined_mt, features = "nFeature_RNA", group.by = "group")
FeatureScatter(all_combined_mt, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

all_mt10 <- subset(all_combined_mt, 
                   subset = percent_mito < 10 & 
                     nFeature_RNA > 200 &
                     nFeature_RNA < 6500)
table(all_mt10$group)

all_mt20 <- subset(all_combined_mt, 
                   subset = percent_mito < 20 & 
                     nFeature_RNA > 200 &
                     nFeature_RNA < 6500)

table(all_mt20$group)

meta <- all_combined_mt@meta.data
total <- nrow(meta)
cat(total)
cat(sum(meta$percent.mt >= 20))
cat(sum(meta$nFeature_RNA <= 200))
cat(sum(meta$nFeature_RNA >= 6500))
hist(all_combined_mt$nFeature_RNA, breaks = 200, main = "nFeature_RNA Distribution")

all_cutoff <- merge(all_mt10, y = all_mt20, add.cell.ids = c("mt10", "mt20"))





#picture for pre
library(Seurat)
library(dplyr)
library(ggplot2)


pic_mt <- subset(all_combined_mt, subset = all_combined_mt$percent_mito > 10)

# 取出作图所需元数据
df <- FetchData(
  pic_mt,
  vars = c("percent_mito", "gender", "time")
) %>% na.omit()

df$group <- paste(df$gender, df$time, sep = "_")

high_mito_counts <- df %>%
  group_by(group) %>%
  summarise(n_high_mito = n())

ggplot(high_mito_counts, aes(x = group, y = n_high_mito, fill = group)) +
  geom_bar(stat = "identity") +
  labs(
    title = "Number of Cells with >10% Mitochondrial Content",
    x = "Group",
    y = "Number of High-Mito Cells"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none"
  ) # 700 500

