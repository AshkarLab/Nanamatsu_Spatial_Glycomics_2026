obj <- readRDS(file.path(out_path,"glycan_codex_cell_assign_WL_L2_1cell.rds"))
spot_keep <- as.data.table(obj$spot_keep)
meta_cols <- c("sample","spot","x","y","n_codex_cells","FastPG_L3")
glycan_cols <- setdiff(names(spot_keep)[sapply(spot_keep, is.numeric)], meta_cols)

spot_count_wide <- dcast(spot_keep[, .(n_pixels = .N), by = .(sample, FastPG_L3)], FastPG_L3 ~ sample, value.var = "n_pixels", fill = 0)
fwrite(spot_count_wide, file.path(out_path, "pure_cell_spot_count_WL_1cell.csv"))
