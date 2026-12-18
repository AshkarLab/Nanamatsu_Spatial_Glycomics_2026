library(data.table)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
directions <- c("up","down","left","right")

for(dir in directions){
  res <- readRDS(file.path(in_path,paste0("glycan_codex_cell_assign_WL_L2_1cell_",dir,".rds")))
  spot_keep <- as.data.table(res$spot_keep)
  stopifnot(all(c("sample","FastPG_L3") %in% names(spot_keep)))
  spot_keep[,direction:=dir]
  saveRDS(spot_keep,file.path(out_path,paste0("glycan_codex_cell_assign_table_WL_L2_1cell_",dir,".rds")))}
