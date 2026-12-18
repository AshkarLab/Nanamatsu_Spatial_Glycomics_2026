library(data.table); library(openxlsx)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Niche Lm WL 41G-35"
dt <- as.data.table(readRDS(file.path(in_path, "glycan_codex_assign_table_WL_L2_1cell.rds")))

glycan_order <- c("PM","HM","Hybrid","Complex","Unknown","A1","A2/A1B","A3/A2B","A4/A3B","Polylactosamine","Fuc0","Fuc1","Fuc2","Fuc3","Fuc4","NeuAc0","NeuAc1","NeuAc2","NeuGc0","NeuGc1")
y_cols <- intersect(glycan_order, names(dt)); stopifnot(length(y_cols) > 0, all(c("sample","NE_cluster") %in% names(dt)))

dt[, (y_cols) := lapply(.SD, as.numeric), .SDcols = y_cols]
dt[, (y_cols) := lapply(.SD, function(x) {s <- sd(x, na.rm = TRUE); if (is.na(s) || s == 0) rep(0, .N) else (x - mean(x, na.rm = TRUE))/s}), by = sample, .SDcols = y_cols]

niche_profile <- dt[!is.na(NE_cluster), lapply(.SD, mean, na.rm = TRUE), by = NE_cluster, .SDcols = y_cols]
niche_profile[, NE_order := as.numeric(as.character(NE_cluster))]; setorder(niche_profile, NE_order); niche_profile[, NE_order := NULL]
setcolorder(niche_profile, c("NE_cluster", y_cols))
write.xlsx(niche_profile, file.path(in_path, "niche_glycan_profile_mean_scaled_WL_L2_1cell.xlsx"), overwrite = TRUE)
