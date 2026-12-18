library(data.table); library(openxlsx)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
file <- file.path(in_path,"cell_glycan_profile_mean_scaled_WL_L2_1cell_all_directions_with_base.xlsx")
directions <- c("up","down","left","right")
glycan_order <- c("PM","HM","Hybrid","Complex","Unknown","A1","A2/A1B","A3/A2B","A4/A3B","Polylactosamine","Fuc0","Fuc1","Fuc2","Fuc3","Fuc4","NeuAc0","NeuAc1","NeuAc2","NeuGc0","NeuGc1")
calc_cor <- function(x,y){ok<-is.finite(x)&is.finite(y);x<-x[ok];y<-y[ok];if(length(x)<3||sd(x)==0||sd(y)==0) NA_real_ else cor(x,y,method="pearson")}
base <- as.data.table(read.xlsx(file,sheet="base")); base[,FastPG_L3:=as.character(FastPG_L3)]
results <- list(); k <- 0

for(dir in directions){
  shifted <- as.data.table(read.xlsx(file,sheet=dir)); shifted[,FastPG_L3:=as.character(FastPG_L3)]
  glycans <- intersect(glycan_order,intersect(names(base),names(shifted))); stopifnot(length(glycans)>0)
  m <- merge(base[,c("FastPG_L3",glycans),with=FALSE],shifted[,c("FastPG_L3",glycans),with=FALSE],by="FastPG_L3",suffixes=c("_base","_shift"),all=FALSE)
  x <- unlist(m[,paste0(glycans,"_base"),with=FALSE],use.names=FALSE); y <- unlist(m[,paste0(glycans,"_shift"),with=FALSE],use.names=FALSE)
  k <- k+1; results[[k]] <- data.table(level="overall",FastPG_L3=NA_character_,direction=dir,pearson=calc_cor(x,y))
  for(cl in unique(m$FastPG_L3)){
    z <- m[FastPG_L3==cl]
    x <- unlist(z[,paste0(glycans,"_base"),with=FALSE],use.names=FALSE); y <- unlist(z[,paste0(glycans,"_shift"),with=FALSE],use.names=FALSE)
    k <- k+1; results[[k]] <- data.table(level="FastPG_L3",FastPG_L3=cl,direction=dir,pearson=calc_cor(x,y))}}

cor_results <- rbindlist(results)
cor_wide <- dcast(cor_results,level+FastPG_L3~direction,value.var="pearson")
fwrite(cor_wide,file.path(in_path,"cell_pearson_base_vs_directions.csv"))

