library(stringr); library(data.table)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
df <- as.data.table(readRDS(file.path(in_path, "glycan_6samples_percent_basic_branch_NeuAc_Fuc.rds")))

glycan_cols <- grep("^Hex:\\d+\\s+HexNAc:\\d+", names(df), value=TRUE)
m <- str_match(glycan_cols, "^Hex:(\\d+)\\s+HexNAc:(\\d+)")
hex_num <- as.integer(m[,2]); hexnac_num <- as.integer(m[,3])
complex_cols <- glycan_cols[(hexnac_num==3 & hex_num%in%3:4) | (hexnac_num>=4 & hex_num>=3)]

neugc_num <- suppressWarnings(as.integer(str_match(complex_cols, "NeuGc:(\\d+)")[,2])); neugc_num[is.na(neugc_num)] <- 0
neugc0_cols <- complex_cols[neugc_num==0]; neugc1_cols <- complex_cols[neugc_num==1]; neugc2_cols <- complex_cols[neugc_num==2]; neugc3_cols <- complex_cols[neugc_num==3]; neugc4_cols <- complex_cols[neugc_num==4]

safe_div <- function(x,y) ifelse(is.finite(y) & y!=0, x/y*100, NA_real_)
if(length(neugc0_cols)) df[, NeuGc0 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neugc0_cols] else df[, NeuGc0 := 0]
if(length(neugc1_cols)) df[, NeuGc1 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neugc1_cols] else df[, NeuGc1 := 0]
if(length(neugc2_cols)) df[, NeuGc2 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neugc2_cols] else df[, NeuGc2 := 0]
if(length(neugc3_cols)) df[, NeuGc3 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neugc3_cols] else df[, NeuGc3 := 0]
if(length(neugc4_cols)) df[, NeuGc4 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neugc4_cols] else df[, NeuGc4 := 0]

neugc_sum <- df$NeuGc0 + df$NeuGc1 + df$NeuGc2 + df$NeuGc3 + df$NeuGc4
cat("NeuGc0:", length(neugc0_cols), " NeuGc1:", length(neugc1_cols), " NeuGc2:", length(neugc2_cols), " NeuGc3:", length(neugc3_cols), " NeuGc4:", length(neugc4_cols), "\n")
cat("NeuGc sum summary:\n"); print(summary(neugc_sum))
cat("\nNeuGc sum range:\n"); print(range(neugc_sum, na.rm=TRUE))
saveRDS(df, file.path(out_path, "glycan_6samples_percent_basic_branch_NeuAc_Fuc_NeuGc.rds"))

cat("\nNeuGc0 (", length(neugc0_cols), ")\n", paste(neugc0_cols, collapse="\n"), "\n", sep="")
cat("\nNeuGc1 (", length(neugc1_cols), ")\n", paste(neugc1_cols, collapse="\n"), "\n", sep="")
cat("\nNeuGc2 (", length(neugc2_cols), ")\n", paste(neugc2_cols, collapse="\n"), "\n", sep="")
cat("\nNeuGc3 (", length(neugc3_cols), ")\n", paste(neugc3_cols, collapse="\n"), "\n", sep="")
cat("\nNeuGc4 (", length(neugc4_cols), ")\n", paste(neugc4_cols, collapse="\n"), "\n", sep="")
