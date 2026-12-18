in_path  <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Neighbor/NE cluster WL"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Neighbor"
data_scaled <- readRDS(file.path(in_path, "41G_scaled_integrated_L3_WL_30um_NEclusters.rds"))

data_scaled$NE_cluster[data_scaled$NE_cluster %in% c("5", "7")] <- "4"
saveRDS(data_scaled, file.path(out_path, "41G_scaled_integrated_L3_WL_30um_NEclusters_L2.rds"))
data_with_umap <- data_scaled
