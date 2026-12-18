library(uwot); library(dplyr); library(ggplot2); library(FastPG); library(cluster)

in_path  <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
data_scaled <- readRDS(file.path(in_path, "41G_scaled_integrated_L3_WL_30um.rds"))

markers <- c("Sample", "Region", "CX", "OS", "IM", "IS", "Object", "PosX", "PosY", 
             "DAPI_Nuc","GATA3_Nuc","pMLKL_Morph","Ki67_Nuc","SOX9_Nuc",
             "Ly6C_Morph","CD11c_Morph","PD-1_Morph","B220_Morph","CD74_Morph","F4/80_Morph",
             "VCAM-1_Morph","CD3_Morph","CD4_Morph","VWF_Morph","Ly6G_Morph","S1004A_Morph",
             "AQP2_Morph","CD8a_Morph","pNCC_Morph","Uromodulin_Morph","CPT1A_Morph",
             "Fibronectin_Morph","aSMA_Morph","CD153_Morph","Calbindin_Morph","E-cadherin_Morph",
             "Cystatin3_Morph","CD45_Morph","Nephrin_Morph","CD206_Morph","PROM1_Morph",
             "PLSCR1_Morph","CD31_Morph","LRP2_Morph",
             "Podoplanin_Morph","b-catenin_Morph","NaKATPase_Morph","O-GlcNAc_Morph","O-GlcNAc_Nuc",
             "AQP1_Morph","CD63_Morph","MCP1_Morph","COL1A1_Morph", "FastPG", "FastPG_L2", "FastPG_L3","n_neighbors", "cnt_L3_1", "cnt_L3_2", "cnt_L3_3", "cnt_L3_4", "cnt_L3_5", "cnt_L3_6", "cnt_L3_7", "cnt_L3_8", "cnt_L3_9", "cnt_L3_10", "cnt_L3_11", "cnt_L3_12", "cnt_L3_13", "cnt_L3_14", "cnt_L3_15", "cnt_L3_16", "cnt_L3_17", "cnt_L3_18", "cnt_L3_19", "cnt_L3_20", "cnt_L3_1_ave0","cnt_L3_2_ave0","cnt_L3_3_ave0","cnt_L3_4_ave0","cnt_L3_5_ave0","cnt_L3_6_ave0",
             "cnt_L3_7_ave0","cnt_L3_8_ave0","cnt_L3_9_ave0","cnt_L3_10_ave0","cnt_L3_11_ave0",
             "cnt_L3_12_ave0","cnt_L3_13_ave0","cnt_L3_14_ave0","cnt_L3_15_ave0","cnt_L3_16_ave0", "cnt_L3_17_ave0","cnt_L3_18_ave0","cnt_L3_19_ave0","cnt_L3_20_ave0")

scaled.subset <- data_scaled[, markers] 

use_cols <- c("cnt_L3_1_ave0","cnt_L3_2_ave0","cnt_L3_3_ave0","cnt_L3_4_ave0","cnt_L3_5_ave0","cnt_L3_6_ave0",
              "cnt_L3_7_ave0","cnt_L3_8_ave0","cnt_L3_9_ave0","cnt_L3_10_ave0","cnt_L3_11_ave0",
              "cnt_L3_12_ave0","cnt_L3_13_ave0","cnt_L3_14_ave0","cnt_L3_15_ave0","cnt_L3_16_ave0", "cnt_L3_17_ave0","cnt_L3_18_ave0","cnt_L3_19_ave0","cnt_L3_20_ave0")

data.mat <- as.matrix(scaled.subset[, use_cols])

system.time({clusters <- fastCluster(data.mat, k = 500, num_threads = 20)})
scaled.subset$NE_cluster <- as.factor(clusters$communities)
saveRDS(scaled.subset, file.path(out_path, "41G_scaled_integrated_L3_WL_30um_NEclusters.rds"))
data_with_umap <- scaled.subset
