obj <- readRDS(file.path(out_path,"glycan_codex_assign_WL_L2_1cell.rds"))
spot_keep <- as.data.table(obj$spot_keep)
meta_cols <- c("sample","spot","x","y","n_codex_cells","NE_cluster")
glycan_cols <- setdiff(names(spot_keep)[sapply(spot_keep, is.numeric)], meta_cols)

spot_count_wide <- dcast(spot_keep[, .(n_pixels = .N), by = .(sample, NE_cluster)], NE_cluster ~ sample, value.var = "n_pixels", fill = 0)
fwrite(spot_count_wide, file.path(out_path, "pure_niche_spot_count_WL_1cell.csv"))

