library(data.table)
in_path1 <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Cell lm WL 41G-44"
in_path2 <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Cell glycan WL 41G-43"

reg <- as.data.table(readRDS(file.path(in_path2,"41G_glycan_within_kidneys_region.rds")))[,.(spot,Region)]
res <- rbindlist(lapply(1:5,function(i){x <- as.data.table(readRDS(file.path(in_path1,paste0("glycan_codex_cell_assign_table_WL_L2_",i,"cell.rds")))); merge(x,reg,by="spot",all.x=TRUE)[,.(Count=.N),by=Region][,Cell:=paste0("Cell_",i)]}))
res <- dcast(res,Region~Cell,value.var="Count",fill=0)
fwrite(res,file.path(out_path,"Region_distribution_L2_1-5cell.csv"))
