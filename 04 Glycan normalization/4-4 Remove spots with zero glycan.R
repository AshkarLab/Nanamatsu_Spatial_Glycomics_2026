in_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"

df<-read.csv(file.path(in_path,"glycan_6samples_edited.csv"),check.names=FALSE,stringsAsFactors=FALSE)

summary(df$total_glycan)
table(df$total_glycan==0)
hist(df$total_glycan,breaks=50,main="Distribution of total_glycan",xlab="total_glycan")

# Remove rows with total_glycan == 0
df_filtered<-df[df$total_glycan>0,]

cat("Original rows:",nrow(df),"\n")
cat("Filtered rows:",nrow(df_filtered),"\n")
cat("Removed rows:",sum(df$total_glycan==0),"\n")
write.csv(df_filtered, file.path(out_path,"glycan_6samples_edited_filtered.csv"), row.names=FALSE)
