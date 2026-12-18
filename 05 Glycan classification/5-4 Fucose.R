library(stringr); library(data.table)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
df <- as.data.table(readRDS(file.path(in_path,"glycan_6samples_percent_basic_branch_NeuAc.rds")))

glycan_cols <- grep("^Hex:\\d+\\s+HexNAc:\\d+", names(df), value=TRUE)
m <- str_match(glycan_cols, "^Hex:(\\d+)\\s+HexNAc:(\\d+)")
hex_num <- as.integer(m[,2]); hexnac_num <- as.integer(m[,3])
complex_cols <- glycan_cols[(hexnac_num==3 & hex_num%in%3:4) | (hexnac_num>=4 & hex_num>=3)]

fuc_num <- suppressWarnings(as.integer(str_match(complex_cols, "dHex:(\\d+)")[,2]));fuc_num[is.na(fuc_num)] <- 0
fuc0_cols <- complex_cols[fuc_num==0]; fuc1_cols <- complex_cols[fuc_num==1]; fuc2_cols <- complex_cols[fuc_num==2]; fuc3_cols <- complex_cols[fuc_num==3]; fuc4_cols <- complex_cols[fuc_num==4]

safe_div <- function(x,y) ifelse(is.finite(y) & y!=0, x/y*100, NA_real_)
if(length(fuc0_cols)) df[,Fuc0 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=fuc0_cols] else df[,Fuc0 := 0]
if(length(fuc1_cols)) df[,Fuc1 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=fuc1_cols] else df[,Fuc1 := 0]
if(length(fuc2_cols)) df[,Fuc2 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=fuc2_cols] else df[,Fuc2 := 0]
if(length(fuc3_cols)) df[,Fuc3 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=fuc3_cols] else df[,Fuc3 := 0]
if(length(fuc4_cols)) df[,Fuc4 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=fuc4_cols] else df[,Fuc4 := 0]

fuc_sum <- df$Fuc0 + df$Fuc1 + df$Fuc2 + df$Fuc3 + df$Fuc4

cat("Fuc0:", length(fuc0_cols), " Fuc1:", length(fuc1_cols), " Fuc2:", length(fuc2_cols), " Fuc3:", length(fuc3_cols), " Fuc4:", length(fuc4_cols), "\n")
cat("Fuc sum summary:\n"); print(summary(fuc_sum))
cat("\nFuc sum range:\n"); print(range(fuc_sum, na.rm=TRUE))

saveRDS(df, file.path(out_path, "glycan_6samples_percent_basic_branch_NeuAc_Fuc.rds"))

cat("\nFuc0 (", length(fuc0_cols), ")\n", paste(fuc0_cols, collapse="\n"), "\n", sep="")
cat("\nFuc1 (", length(fuc1_cols), ")\n", paste(fuc1_cols, collapse="\n"), "\n", sep="")
cat("\nFuc2 (", length(fuc2_cols), ")\n", paste(fuc2_cols, collapse="\n"), "\n", sep="")
cat("\nFuc3 (", length(fuc3_cols), ")\n", paste(fuc3_cols, collapse="\n"), "\n", sep="")
cat("\nFuc4 (", length(fuc4_cols), ")\n", paste(fuc4_cols, collapse="\n"), "\n", sep="")
