library(data.table)

in_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
out_path <- "C:/Users/ananamat/Desktop/N-glycomics/AnalysisGly"
glycan <- as.data.table(readRDS(file.path(in_path, "41G_glycan_within_kidneys.rds")))
sig_cols <- setdiff(names(glycan), c("sample","x","y","spot"))
sample_order <- c("0874-4","0875-6","0873-8","0873-9","1886-2","1887-5")
disease_map <- data.table(sample = sample_order, disease = c("Control","Control","IRI","IRI","AAN","AAN"))
disease_order <- c("Control","IRI","AAN")

sample_mean <- glycan[sample %in% sample_order, lapply(.SD, function(z) mean(as.numeric(z), na.rm = TRUE)), by = sample, .SDcols = sig_cols]
sample_mean[, sample := factor(sample, levels = sample_order)]
sample_mean <- sample_mean[order(sample)]

sample_wide <- dcast(melt(sample_mean, id.vars = "sample", variable.name = "signature", value.name = "value"), signature ~ sample, value.var = "value")

disease_mean <- merge(sample_mean, disease_map, by = "sample")[, lapply(.SD, mean, na.rm = TRUE), by = disease, .SDcols = sig_cols]
disease_mean[, disease := factor(disease, levels = disease_order)]
disease_mean <- disease_mean[order(disease)]
disease_wide <- dcast(melt(disease_mean, id.vars = "disease", variable.name = "signature", value.name = "value"), signature ~ disease, value.var = "value")

mean_out <- merge(disease_wide, sample_wide, by = "signature", all = TRUE)
setcolorder(mean_out, c("signature", disease_order, sample_order))
fwrite(mean_out, file.path(out_path, "disease_glycan_signature.csv"))

control_base <- colMeans(as.matrix(sample_mean[sample %in% c("0874-4","0875-6"), ..sig_cols]), na.rm = TRUE)
sample_delta <- copy(sample_mean)
sample_delta[, (sig_cols) := Map(function(z, b) z - b, .SD, as.list(control_base)), .SDcols = sig_cols]

sample_delta_wide <- dcast(melt(sample_delta, id.vars = "sample", variable.name = "signature", value.name = "value"), signature ~ sample, value.var = "value")
disease_delta <- merge(sample_delta, disease_map, by = "sample")[, lapply(.SD, mean, na.rm = TRUE), by = disease, .SDcols = sig_cols]
disease_delta[, disease := factor(disease, levels = disease_order)]
disease_delta <- disease_delta[order(disease)]
disease_delta_wide <- dcast(melt(disease_delta, id.vars = "disease", variable.name = "signature", value.name = "value"), signature ~ disease, value.var = "value")

delta_out <- merge(disease_delta_wide, sample_delta_wide, by = "signature", all = TRUE)
setcolorder(delta_out, c("signature", disease_order, sample_order))
fwrite(delta_out, file.path(out_path, "disease_glycan_signature_delta.csv"))
