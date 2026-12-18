in_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"

df<-read.csv(file.path(in_path,"glycan_6samples_edited_filtered.csv"), check.names=FALSE,stringsAsFactors=FALSE)
hex_cols<-grep("^Hex",colnames(df),value=TRUE)
cat("Rows:",nrow(df),"\nColumns:",ncol(df),"\nHex columns:",length(hex_cols),"\n")

df[,hex_cols]<-df[,hex_cols]/df$total_glycan*100
saveRDS(df,file.path(out_path,"glycan_6samples_percent.rds"))
