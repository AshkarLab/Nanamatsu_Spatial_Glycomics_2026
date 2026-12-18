library(data.table); library(openxlsx)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
directions <- c("up","down","left","right")
glycan_order <- c("PM","HM","Hybrid","Complex","Unknown","A1","A2/A1B","A3/A2B","A4/A3B","Polylactosamine","Fuc0","Fuc1","Fuc2","Fuc3","Fuc4","NeuAc0","NeuAc1","NeuAc2","NeuGc0","NeuGc1")

profile_list <- setNames(lapply(directions,function(dir){
  dt <- as.data.table(readRDS(file.path(in_path,paste0("glycan_codex_cell_assign_table_WL_L2_1cell_",dir,".rds")))); stopifnot(all(c("sample","FastPG_L3") %in% names(dt)))
  y_cols <- intersect(glycan_order,names(dt)); stopifnot(length(y_cols)>0)
  dt[,(y_cols):=lapply(.SD,as.numeric),.SDcols=y_cols]
  dt[,(y_cols):=lapply(.SD,function(x){s<-sd(x,na.rm=TRUE);if(is.na(s)||s==0) rep(0,.N) else (x-mean(x,na.rm=TRUE))/s}),by=sample,.SDcols=y_cols]
  p <- dt[!is.na(FastPG_L3),lapply(.SD,mean,na.rm=TRUE),by=FastPG_L3,.SDcols=y_cols]
  p[,L3_num:=as.integer(sub(".*_","",FastPG_L3))]; setorder(p,L3_num); p[,L3_num:=NULL]; p
}),directions)

write.xlsx(profile_list,file.path(in_path,"cell_glycan_profile_mean_scaled_WL_L2_1cell_all_directions.xlsx"),overwrite=TRUE)
