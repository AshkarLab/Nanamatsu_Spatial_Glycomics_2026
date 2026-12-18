library(dplyr)
in_path<-"C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_BF"
out_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"

files<-list.files(in_path,pattern="^glycan_for_bigwarp_.*_affine_tps\\.csv$",full.names=TRUE)
merged_df<-lapply(files,function(f) read.csv(f,check.names=FALSE,stringsAsFactors=FALSE))%>%bind_rows()
write.csv(merged_df,file.path(out_path,"glycan_6samples.csv"),row.names=FALSE)
cat("Merged",length(files),"files\nRows:",nrow(merged_df),"\nColumns:",ncol(merged_df),"\n")
