library(stringr); library(data.table)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
df <- as.data.table(readRDS(file.path(in_path,"glycan_6samples_percent_basic_branch.rds")))

glycan_cols <- grep("^Hex:\\d+\\s+HexNAc:\\d+", names(df), value=TRUE)
m <- str_match(glycan_cols, "^Hex:(\\d+)\\s+HexNAc:(\\d+)")
hex_num <- as.integer(m[,2]); hexnac_num <- as.integer(m[,3])
complex_cols <- glycan_cols[(hexnac_num==3 & hex_num%in%3:4) | (hexnac_num>=4 & hex_num>=3)]

neuac_num <- suppressWarnings(as.integer(str_match(complex_cols,"NeuAc:(\\d+)")[,2])); neuac_num[is.na(neuac_num)] <- 0
neuac0_cols <- complex_cols[neuac_num==0]; neuac1_cols <- complex_cols[neuac_num==1]; neuac2_cols <- complex_cols[neuac_num==2]; neuac3_cols <- complex_cols[neuac_num==3]; neuac4_cols <- complex_cols[neuac_num==4]

safe_div <- function(x,y) ifelse(is.finite(y) & y!=0, x/y*100, NA_real_)
if(length(neuac0_cols)) df[,NeuAc0 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neuac0_cols] else df[,NeuAc0 := 0]
if(length(neuac1_cols)) df[,NeuAc1 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neuac1_cols] else df[,NeuAc1 := 0]
if(length(neuac2_cols)) df[,NeuAc2 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neuac2_cols] else df[,NeuAc2 := 0]
if(length(neuac3_cols)) df[,NeuAc3 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neuac3_cols] else df[,NeuAc3 := 0]
if(length(neuac4_cols)) df[,NeuAc4 := safe_div(rowSums(.SD, na.rm=TRUE), Complex), .SDcols=neuac4_cols] else df[,NeuAc4 := 0]

neuac_sum <- df$NeuAc0 + df$NeuAc1 + df$NeuAc2 + df$NeuAc3 + df$NeuAc4

cat("NeuAc0:", length(neuac0_cols), " NeuAc1:", length(neuac1_cols), " NeuAc2:", length(neuac2_cols), " NeuAc3:", length(neuac3_cols), " NeuAc4:", length(neuac4_cols), "\n")
cat("NeuAc sum summary:\n"); print(summary(neuac_sum))
cat("\nNeuAc sum range:\n"); print(range(neuac_sum, na.rm=TRUE))
saveRDS(df, file.path(out_path, "glycan_6samples_percent_basic_branch_NeuAc.rds"))

cat("\nNeuAc0 (", length(neuac0_cols), ")\n", paste(neuac0_cols, collapse="\n"), "\n", sep="")
cat("\nNeuAc1 (", length(neuac1_cols), ")\n", paste(neuac1_cols, collapse="\n"), "\n", sep="")
cat("\nNeuAc2 (", length(neuac2_cols), ")\n", paste(neuac2_cols, collapse="\n"), "\n", sep="")
cat("\nNeuAc3 (", length(neuac3_cols), ")\n", paste(neuac3_cols, collapse="\n"), "\n", sep="")
cat("\nNeuAc4 (", length(neuac4_cols), ")\n", paste(neuac4_cols, collapse="\n"), "\n", sep="")


