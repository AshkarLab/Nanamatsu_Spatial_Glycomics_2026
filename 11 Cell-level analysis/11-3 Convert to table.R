library(data.table)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"

res <- readRDS(file.path(in_path, "glycan_codex_cell_assign_WL_L2_1cell.rds"))
spot_keep <- as.data.table(res$spot_keep)
stopifnot(all(c("sample", "FastPG_L3") %in% names(spot_keep)))
saveRDS(spot_keep, file.path(out_path, "glycan_codex_cell_assign_table_WL_L2_1cell.rds"))
