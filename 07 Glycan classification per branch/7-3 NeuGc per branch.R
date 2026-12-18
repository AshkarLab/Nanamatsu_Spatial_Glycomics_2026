library(stringr); library(data.table)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
df <- as.data.table(readRDS(file.path(in_path, "glycan_6samples_percent_basic_branch_NeuAc_Fuc_NeuGc_BrNeuAc_BrFuc.rds")))

glycan_cols <- grep("^Hex:\\d+\\s+HexNAc:\\d+", names(df), value = TRUE)
m <- str_match(glycan_cols, "^Hex:(\\d+)\\s+HexNAc:(\\d+)")
hex_num <- as.integer(m[,2]); hexnac_num <- as.integer(m[,3])

complex_cols <- glycan_cols[(hexnac_num == 3 & hex_num %in% 3:4) | (hexnac_num >= 4 & hex_num >= 3)]
hex_c <- hex_num[match(complex_cols, glycan_cols)]
hexnac_c <- hexnac_num[match(complex_cols, glycan_cols)]

branch_list <- list(
  A1 = complex_cols[hexnac_c == 3 & hex_c %in% 3:4],
  `A2/A1B` = complex_cols[hexnac_c == 4],
  `A3/A2B` = complex_cols[hexnac_c == 5],
  `A4/A3B` = complex_cols[hexnac_c >= 6])

safe_div <- function(x, y) ifelse(is.finite(y) & y != 0, x / y * 100, 0)
get_neugc <- function(x) { m <- str_match(x, "NeuGc:(\\d+)"); n <- ifelse(is.na(m[,2]), 0L, as.integer(m[,2])); n[is.na(n)] <- 0L; n }

for (b in names(branch_list)) {
  bcols <- branch_list[[b]]
  if (!length(bcols)) { for (n in 0:4) df[, (paste0(b, "-NeuGc", n)) := 0]; next }
  btot <- rowSums(df[, ..bcols], na.rm = TRUE)
  neugc_num <- get_neugc(bcols)
  for (n in 0:4) {
    cols_n <- bcols[neugc_num == n]
    new_col <- paste0(b, "-NeuGc", n)
    if (length(cols_n)) df[, (new_col) := safe_div(rowSums(.SD, na.rm = TRUE), btot), .SDcols = cols_n] else df[, (new_col) := 0]}}

print(names(df)[grepl("^(A1|A2/A1B|A3/A2B|A4/A3B)-NeuGc[0-4]$", names(df))])
saveRDS(df, file.path(out_path, "glycan_6samples_percent_basic_branch_NeuAc_Fuc_NeuGc_BrNeuAc_BrFuc_BrNeuGc.rds"))

library(data.table)
branchs <- c("A1","A2/A1B","A3/A2B","A4/A3B")
neugcs <- 0:4

mean_dt <- rbindlist(lapply(branchs, function(b) {
  rbindlist(lapply(neugcs, function(n) {
    cn <- paste0(b, "-NeuGc", n)
    data.table(Branch = b, NeuGc = paste0("NeuGc", n), Mean = if (cn %in% names(df)) mean(df[[cn]], na.rm = TRUE) else NA_real_)}))}))
mean_wide <- dcast(mean_dt, Branch ~ NeuGc, value.var = "Mean")
print(mean_wide)
