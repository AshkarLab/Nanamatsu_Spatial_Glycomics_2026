library(stringr)

in_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path<-"C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
df <- readRDS(file.path(in_path, "glycan_6samples_percent.rds"))

glycan_cols<-grep("^Hex:\\d+\\s+HexNAc:\\d+",names(df),value=TRUE)
m<-str_match(glycan_cols,"^Hex:(\\d+)\\s+HexNAc:(\\d+)")
hex_num<-as.integer(m[,2]); hexnac_num<-as.integer(m[,3])

cat("Parsed glycan cols:",length(glycan_cols),"\n")
cat("Any NA in parsing:",any(is.na(hex_num)|is.na(hexnac_num)),"\n")

pm_cols<-glycan_cols[hexnac_num<=2 & hex_num<=3]
hm_cols<-glycan_cols[hexnac_num==2 & hex_num>=4 & hex_num<=10]
hybrid_cols<-glycan_cols[hexnac_num==3 & hex_num>=5]
complex_cols<-glycan_cols[(hexnac_num==3 & hex_num %in% 3:4) | (hexnac_num>=4 & hex_num>=3)]
unknown_cols<-setdiff(glycan_cols,c(pm_cols,hm_cols,hybrid_cols,complex_cols))

df$PM<-rowSums(df[,pm_cols,drop=FALSE],na.rm=TRUE)
df$HM<-rowSums(df[,hm_cols,drop=FALSE],na.rm=TRUE)
df$Hybrid<-rowSums(df[,hybrid_cols,drop=FALSE],na.rm=TRUE)
df$Complex<-rowSums(df[,complex_cols,drop=FALSE],na.rm=TRUE)
df$Unknown<-rowSums(df[,unknown_cols,drop=FALSE],na.rm=TRUE)

class_sum<-df$PM+df$HM+df$Hybrid+df$Complex+df$Unknown
glycan_sum<-rowSums(df[,glycan_cols,drop=FALSE],na.rm=TRUE)

tol<-0.01 
cat("Classification sum: Min =",min(class_sum)," Max =",max(class_sum),"\n")
cat("Glycan column sum: Min =",min(glycan_sum)," Max =",max(glycan_sum),"\n")
cat("Rows with glycan sum within tolerance of 100:",sum(abs(glycan_sum-100)<=tol),"/",nrow(df),"\n")
cat("Rows where classification matches glycan total within tolerance:",sum(abs(class_sum-glycan_sum)<=tol),"/",nrow(df),"\n")

if(any(abs(class_sum-glycan_sum)>tol)){
  idx<-which(abs(class_sum-glycan_sum)>tol)
  print(data.frame(Row=idx,GlycanTotal=glycan_sum[idx],ClassifiedTotal=class_sum[idx],Difference=class_sum[idx]-glycan_sum[idx]))}
saveRDS(df, file.path(out_path, "glycan_6samples_percent_basic.rds"))

cat("\nPM (",length(pm_cols),")\n",paste(pm_cols,collapse="\n"),"\n",sep="")
cat("\nHM (",length(hm_cols),")\n",paste(hm_cols,collapse="\n"),"\n",sep="")
cat("\nHybrid (",length(hybrid_cols),")\n",paste(hybrid_cols,collapse="\n"),"\n",sep="")
cat("\nComplex (",length(complex_cols),")\n",paste(complex_cols,collapse="\n"),"\n",sep="")
cat("\nUnknown (",length(unknown_cols),")\n",paste(unknown_cols,collapse="\n"),"\n",sep="")
