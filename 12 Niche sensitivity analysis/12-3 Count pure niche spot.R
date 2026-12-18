directions <- c("up","down","left","right")
for(dir in directions){
  obj <- readRDS(file.path(out_path,paste0("glycan_codex_assign_WL_L2_1cell_",dir,".rds")))
  spot_keep <- as.data.table(obj$spot_keep)
  stopifnot(all(c("sample","NE_cluster") %in% names(spot_keep)))
  spot_count_wide <- dcast(spot_keep[,.(n_pixels=.N),by=.(sample,NE_cluster)],NE_cluster~sample,value.var="n_pixels",fill=0)
  fwrite(spot_count_wide,file.path(out_path,paste0("pure_niche_spot_count_WL_1cell_",dir,".csv")))}

