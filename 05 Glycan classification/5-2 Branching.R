library(stringr)
library(data.table)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
df <- as.data.table(readRDS(file.path(in_path,"glycan_6samples_percent_basic.rds")))

glycan_cols <- grep("^Hex:\\d+\\s+HexNAc:\\d+", names(df), value=TRUE)
m <- str_match(glycan_cols,"^Hex:(\\d+)\\s+HexNAc:(\\d+)")
hex_num <- as.integer(m[,2]); hexnac_num <- as.integer(m[,3])

complex_cols <- glycan_cols[(hexnac_num==3 & hex_num%in%3:4) | (hexnac_num>=4 & hex_num>=3)]
hex_c <- hex_num[match(complex_cols,glycan_cols)]
hexnac_c <- hexnac_num[match(complex_cols,glycan_cols)]

a1_cols <- complex_cols[hexnac_c==3 & hex_c%in%3:4]
a2_cols <- complex_cols[hexnac_c==4]
a3_cols <- complex_cols[hexnac_c==5]
a4_cols <- complex_cols[hexnac_c>=6]
poly_cols <- complex_cols[hexnac_c>=7 & hex_c>=8]

safe_div <- function(x,y) ifelse(is.finite(y) & y!=0, x/y*100, NA_real_)
if(length(a1_cols)) df[,A1:=safe_div(rowSums(.SD,na.rm=TRUE),Complex),.SDcols=a1_cols] else df[,A1:=NA_real_]
if(length(a2_cols)) df[,`A2/A1B`:=safe_div(rowSums(.SD,na.rm=TRUE),Complex),.SDcols=a2_cols] else df[,`A2/A1B`:=NA_real_]
if(length(a3_cols)) df[,`A3/A2B`:=safe_div(rowSums(.SD,na.rm=TRUE),Complex),.SDcols=a3_cols] else df[,`A3/A2B`:=NA_real_]
if(length(a4_cols)) df[,`A4/A3B`:=safe_div(rowSums(.SD,na.rm=TRUE),Complex),.SDcols=a4_cols] else df[,`A4/A3B`:=NA_real_]
if(length(poly_cols)) df[,Polylactosamine:=safe_div(rowSums(.SD,na.rm=TRUE),Complex),.SDcols=poly_cols] else df[,Polylactosamine:=NA_real_]

branch_sum <- df$A1 + df$`A2/A1B` + df$`A3/A2B` + df$`A4/A3B`

cat("A1:",length(a1_cols)," A2/A1B:",length(a2_cols)," A3/A2B:",length(a3_cols)," A4/A3B:",length(a4_cols)," Poly:",length(poly_cols),"\n\n")
cat("Branch sum summary:\n"); print(summary(branch_sum))
cat("\nBranch sum range:\n"); print(range(branch_sum,na.rm=TRUE))

saveRDS(df,file.path(out_path,"glycan_6samples_percent_basic_branch.rds"))

cat("\nA1 (",length(a1_cols),")\n",paste(a1_cols,collapse="\n"),"\n",sep="")
cat("\nA2/A1B (",length(a2_cols),")\n",paste(a2_cols,collapse="\n"),"\n",sep="")
cat("\nA3/A2B (",length(a3_cols),")\n",paste(a3_cols,collapse="\n"),"\n",sep="")
cat("\nA4/A3B (",length(a4_cols),")\n",paste(a4_cols,collapse="\n"),"\n",sep="")
cat("\nPolylactosamine (",length(poly_cols),")\n",paste(poly_cols,collapse="\n"),"\n",sep="")
