library(data.table)
in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
codex <- as.data.table(readRDS(file.path(in_path, "41G_scaled_integrated_L3.rds")))
glycan <- as.data.table(readRDS(file.path(in_path, "41G_glycan_within_kidneys.rds")))

samples <- intersect(unique(codex$Sample), unique(glycan$sample))
out_all <- vector("list", length(samples)); names(out_all) <- samples

for (i in seq_along(samples)) {
  s <- samples[i]; cat(sprintf("\n[%d/%d] %s\n", i, length(samples), s))
  cdt <- codex[Sample == s, .(PosX, PosY, Region)]
  gdt <- glycan[sample == s]
  if (!nrow(cdt) || !nrow(gdt)) next
  cxy <- as.matrix(cdt[, .(PosX, PosY)])
  reg <- character(nrow(gdt))
  for (j in seq_len(nrow(gdt))) {
    d2 <- (cxy[,1] - gdt$x[j])^2 + (cxy[,2] - gdt$y[j])^2
    reg[j] <- cdt$Region[which.min(d2)]}
  gdt[, Region := reg]
  out_all[[s]] <- gdt}

glycan_region <- rbindlist(out_all, fill = TRUE)
saveRDS(glycan_region, file.path(out_path, "41G_glycan_within_kidneys_region.rds"))
