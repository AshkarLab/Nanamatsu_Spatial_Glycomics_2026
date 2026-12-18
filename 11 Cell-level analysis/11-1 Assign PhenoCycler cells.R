library(data.table)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly/Neighbor/NE cluster WL L2"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"

codex <- as.data.table(readRDS(file.path(in_path,"41G_scaled_integrated_L3_WL_30um_NEclusters_L2.rds")))
glycan <- as.data.table(readRDS(file.path(out_path,"41G_glycan_within_kidneys.rds")))
radius <- 19.614; r2 <- radius^2
glycan_cols <- setdiff(names(glycan), c("sample","x","y","spot"))
samples <- intersect(unique(codex$Sample), unique(glycan$sample))
spot_list <- assign_list <- fastpg_long <- ne_long <- vector("list", length(samples))

for(i in seq_along(samples)){
  s <- samples[i]; cat(sprintf("[%d/%d] %s\n", i, length(samples), s))
  cdt <- codex[Sample==s, .(Object,PosX,PosY,FastPG_L3,NE_cluster)]
  gdt <- glycan[sample==s, c("spot","x","y",glycan_cols), with=FALSE]
  if(!nrow(cdt) || !nrow(gdt)) next
  cxy <- as.matrix(cdt[,.(PosX,PosY)]); gxy <- as.matrix(gdt[,.(x,y)])
  hit <- lapply(seq_len(nrow(gdt)), \(j) which((cxy[,1]-gxy[j,1])^2 + (cxy[,2]-gxy[j,2])^2 <= r2))
  n_cells <- lengths(hit)
  keep0 <- which(n_cells >= 1)
  if(!length(keep0)) next
  
  fastpg_long[[i]] <- rbindlist(lapply(keep0, \(j){
    idx <- hit[[j]]
    data.table(sample=s, spot=gdt$spot[j], n_codex_cells=length(idx), n_fastpg_types=uniqueN(na.omit(cdt$FastPG_L3[idx])))
  }), fill=TRUE)
  ne_long[[i]] <- rbindlist(lapply(keep0, \(j){
    idx <- hit[[j]]
    data.table(sample=s, spot=gdt$spot[j], n_codex_cells=length(idx), n_ne_types=uniqueN(na.omit(cdt$NE_cluster[idx])))
  }), fill=TRUE)
  
  keep <- which(n_cells >= 1 & vapply(hit, \(idx) uniqueN(na.omit(cdt$FastPG_L3[idx])) == 1, logical(1)))
  if(!length(keep)) next
  spot_list[[i]] <- rbindlist(lapply(keep, \(j){
    idx <- hit[[j]]; fastpg <- unique(na.omit(cdt$FastPG_L3[idx]))
    cbind(data.table(sample=s, spot=gdt$spot[j], x=gdt$x[j], y=gdt$y[j], n_codex_cells=length(idx), FastPG_L3=if(length(fastpg)==1) fastpg else NA_character_), gdt[j, ..glycan_cols])
  }), fill=TRUE)
  
  assign_list[[i]] <- rbindlist(lapply(keep, \(j){
    idx <- hit[[j]]
    data.table(sample=s, spot=gdt$spot[j], x=gdt$x[j], y=gdt$y[j], Object=cdt$Object[idx], FastPG_L3=cdt$FastPG_L3[idx], NE_cluster=cdt$NE_cluster[idx])
  }), fill=TRUE)}

spot_keep <- rbindlist(spot_list, fill=TRUE)
cell_assignments <- rbindlist(assign_list, fill=TRUE)
fastpg_dt <- rbindlist(fastpg_long, fill=TRUE)
ne_dt <- rbindlist(ne_long, fill=TRUE)

fastpg_wide <- if(nrow(fastpg_dt)) dcast(fastpg_dt[, .N, by=.(n_codex_cells, n_fastpg_types)], n_codex_cells ~ n_fastpg_types, value.var="N", fill=0)[order(n_codex_cells)] else data.table()
necluster_wide <- if(nrow(ne_dt)) dcast(ne_dt[, .N, by=.(n_codex_cells, n_ne_types)], n_codex_cells ~ n_ne_types, value.var="N", fill=0)[order(n_codex_cells)] else data.table()
saveRDS(list(spot_keep = spot_keep, cell_assignments = cell_assignments, radius = radius), file.path(out_path,"glycan_codex_cell_assign_WL_L2_1cell.rds"))
fwrite(fastpg_wide, file.path(out_path,"cell_type_distribution.csv"))
fwrite(necluster_wide, file.path(out_path,"niche_distribution.csv"))
