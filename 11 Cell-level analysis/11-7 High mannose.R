library(data.table); library(openxlsx)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Cell lm WL 41G-44"
dt <- as.data.table(readRDS(file.path(in_path, "glycan_codex_cell_assign_table_WL_L2_1cell.rds")))
glycan_order <- c("Hex:10 HexNAc:2","Hex:9 HexNAc:2","Hex:8 HexNAc:2","Hex:7 HexNAc:2","Hex:6 HexNAc:2","Hex:5 HexNAc:2 dHex:2","Hex:5 HexNAc:2 dHex:1","Hex:5 HexNAc:2","Hex:4 HexNAc:2 dHex:1","Hex:4 HexNAc:2")
y_cols <- intersect(glycan_order, names(dt)); stopifnot(length(y_cols) > 0, all(c("sample","FastPG_L3") %in% names(dt)))

dt[, (y_cols) := lapply(.SD, as.numeric), .SDcols = y_cols]
dt[, (y_cols) := lapply(.SD, function(x) {s <- sd(x, na.rm = TRUE); if (is.na(s) || s == 0) rep(0, .N) else (x - mean(x, na.rm = TRUE))/s}), by = sample, .SDcols = y_cols]
cell_profile <- dt[!is.na(FastPG_L3), lapply(.SD, mean, na.rm = TRUE), by = FastPG_L3, .SDcols = y_cols]
setcolorder(cell_profile, c("FastPG_L3", y_cols))
cell_profile[, L3_num := as.integer(sub(".*_", "", FastPG_L3))]
setorder(cell_profile, L3_num)
cell_profile[, L3_num := NULL]
write.xlsx(cell_profile, file.path(in_path, "cell_glycan_profile_mean_scaled_WL_L2_1cell_HM.xlsx"), overwrite = TRUE)
