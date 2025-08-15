saveRDS(acute_seurat_list, file = "acute_all_seurat_list.rds")
acute_seurat_list <- readRDS("acute_all_seurat_list.rds")
library(Seurat)
install.packages("scCustomize")
library(scCustomize)
library(dplyr)
library(stringr)
library(patchwork)

#acute------------------------
data_dir <- "C:/Users/Lab/Desktop/5xFAD analysis-Yunlu/data/acute"
acute_h5 <- list.files(data_dir, pattern = "\\.h5$", full.names = TRUE)
print(acute_h5)

acute_seurat_list <- list()
for(file in acute_h5){
  sample_name <- str_remove(basename(file), "sample_raw_feature_bc_matrix\\.h5$")
  counts <- Read10X_h5(file)
  seurat_object <- CreateSeuratObject(counts = counts,
                                      project = sample_name,
                                      min.cells = 0,
                                      min.features = 0)
  seurat_object$sample <- sample_name
  
  seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, pattern = "^mt-")
  
  acute_seurat_list[[sample_name]] <- seurat_object
}
names(acute_seurat_list) <- paste0("s", names(acute_seurat_list))
names(acute_seurat_list)

#combine
acute_combined <- merge(
  acute_seurat_list[[1]],
  y = acute_seurat_list[-1],
  add.cell.ids = names(acute_seurat_list)
)

saveRDS(acute_combined, file = "acute_combined_raw.rds")  
acute_combined <- readRDS("acute_combined_raw.rds")  
  
#meta data of condition labels
meta_info <- read.csv("C:/Users/Lab/Desktop/5xFAD analysis-Yunlu/condition label.csv")
str(meta_info)
meta_info$sample_number <- as.character(meta_info$sample_number)

acute_combined$sample_number <- acute_combined$sample

cell_names <- rownames(acute_combined@meta.data)
head(cell_names)

new_meta <- left_join(acute_combined@meta.data, meta_info, by = "sample_number")
rownames(new_meta) <- cell_names
head(new_meta)
acute_combined@meta.data <- new_meta

head(acute_combined@meta.data)
head(colnames(acute_combined))
table(acute_combined$virus)

#add condition group
acute_combined@meta.data$condition_group <- NA
acute_combined@meta.data$condition_group <- with(acute_combined@meta.data, case_when(
  AD == "FALSE" & virus == "10e5/Cov1710" ~ "WT_infected",    #2164166
  AD == "TRUE" & virus == "10e5/Cov1710" ~ "AD_infected",     #1907014
  AD == "FALSE" & virus %in% c("DPBS", "PBS") ~ "WT_control", #2144583
  AD == "TRUE" & virus %in% c("DPBS", "PBS") ~ "AD_control",  #2011731
  TRUE ~ NA_character_
))
table(acute_combined$condition_group)
meta_backup <- acute_combined@meta.data

saveRDS(acute_combined, file = "acute_combined_labeled.rds")



#long----------------------------------
data_dir <- "C:/Users/Lab/Desktop/5xFAD analysis-Yunlu/data/long"
long_h5 <- list.files(data_dir, pattern = "\\.h5$", full.names = TRUE)
print(long_h5)

long_seurat_list <- list()
for(file in long_h5){
  sample_name <- str_remove(basename(file), "sample_raw_feature_bc_matrix\\.h5$")
  counts <- Read10X_h5(file)
  seurat_object <- CreateSeuratObject(counts = counts,
                                      project = sample_name,
                                      min.cells = 0,
                                      min.features = 0)
  seurat_object$sample <- sample_name
  
  seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, pattern = "^mt-")
  
  long_seurat_list[[sample_name]] <- seurat_object
}
names(long_seurat_list) <- paste0("s", names(long_seurat_list))
names(long_seurat_list)

#combine
long_combined <- merge(
  long_seurat_list[[1]],
  y = long_seurat_list[-1],
  add.cell.ids = names(long_seurat_list)
)
saveRDS(long_combined, file = "long_combined_raw.rds")
long_combined <- readRDS("long_combined_raw.rds")

#meta label
#meta data of condition labels
meta_info <- read.csv("C:/Users/Lab/Desktop/5xFAD analysis-Yunlu/condition label.csv")
str(meta_info)
meta_info$sample_number <- as.character(meta_info$sample_number)

long_combined$sample_number <- long_combined$sample

cell_names <- rownames(long_combined@meta.data)
head(cell_names)

new_meta <- left_join(long_combined@meta.data, meta_info, by = "sample_number")
rownames(new_meta) <- cell_names
head(new_meta)
long_combined@meta.data <- new_meta

head(long_combined@meta.data)
head(colnames(long_combined))
table(long_combined$virus)

#add condition group
long_combined@meta.data$condition_group <- NA
long_combined@meta.data$condition_group <- with(long_combined@meta.data, case_when(
  AD == "FALSE" & virus == "10e5/Cov1710" ~ "WT_infected",    #2055854
  AD == "TRUE" & virus == "10e5/Cov1710" ~ "AD_infected",     #1974549
  AD == "FALSE" & virus %in% c("DPBS", "PBS") ~ "WT_control", #2022754
  AD == "TRUE" & virus %in% c("DPBS", "PBS") ~ "AD_control",  #2086016
  TRUE ~ NA_character_
))
table(long_combined$condition_group)

saveRDS(long_combined, file = "long_combined_labeled.rds")



#combine all----------------------
acute_combined$time <- "acute"
long_combined$time <- "long"
all_combined <- merge(acute_combined, y = long_combined)

saveRDS(all_combined, file = "all_combined_labeled.rds")

head(colnames(all_combined@meta.data))
