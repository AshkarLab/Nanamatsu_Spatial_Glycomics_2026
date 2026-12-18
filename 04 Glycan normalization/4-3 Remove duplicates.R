in_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"

df<-read.csv(file.path(in_path,"glycan_6samples.csv"),check.names=FALSE,stringsAsFactors=FALSE)
df<-df[,!colnames(df)%in%c("1970.651935","spot_raw")]
write.csv(df,file.path(out_path,"glycan_6samples_edited.csv"),row.names=FALSE)
colnames(df)

