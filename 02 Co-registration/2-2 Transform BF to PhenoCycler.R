library(data.table); library(fields); library(ggplot2); library(patchwork)

regdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_prep_glycan"; landdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_glycan"; landdir2 <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_BF"; segdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/codex"
in_csv <- file.path(landdir, "glycan_for_bigwarp_0873-8_affine.csv"); out_csv <- file.path(landdir2, "glycan_for_bigwarp_0873-8_affine_tps.csv"); land_bf <- file.path(landdir2, "landmarks_0873-8_BF.csv"); cell_csv <- file.path(segdir, "0873-8.csv"); out_png <- file.path(landdir2, "0873-8_BF_codex.png")

lm <- fread(land_bf, header=FALSE); setnames(lm, 1:6, c("id","active","moving_x","moving_y","fixed_x","fixed_y")); lm <- lm[as.character(active) %in% c("TRUE","true","True",1)]; moving <- as.matrix(lm[,.(moving_x,moving_y)]); fixed <- as.matrix(lm[,.(fixed_x,fixed_y)])
pts <- fread(in_csv); pts[,`:=`(x=as.numeric(x), y=as.numeric(y))]; tpsx <- Tps(moving, fixed[,1]); tpsy <- Tps(moving, fixed[,2]); xy <- as.matrix(pts[,.(x,y)]); pts[,`:=`(x=predict(tpsx, xy), y=predict(tpsy, xy))]; fwrite(pts, out_csv)

glycan <- copy(pts); hex_cols <- grep("^Hex", names(glycan), value=TRUE); glycan[, total_glycan := rowSums(.SD, na.rm=TRUE), .SDcols=hex_cols]; q99 <- quantile(glycan$total_glycan, 0.99, na.rm=TRUE)
cell <- fread(cell_csv); cell[,`:=`(x=as.numeric(PosX), y=as.numeric(PosY))]
xlim <- range(c(glycan$x, cell$x), na.rm=TRUE); ylim <- range(c(glycan$y, cell$y), na.rm=TRUE)

p_glycan <- ggplot(glycan) + geom_point(aes(x, y, color=pmin(total_glycan, q99)), size=0.22, alpha=0.85) + scale_color_viridis_c(limits=c(0, q99), option="D") + coord_fixed(xlim=xlim, ylim=ylim, expand=FALSE) + ggtitle("Glycan pixels") + theme_void() + theme(plot.title=element_text(hjust=0.5), legend.position="none")
p_cell <- ggplot(cell) + geom_point(aes(x, y), color="grey30", size=0.15, alpha=0.18) + coord_fixed(xlim=xlim, ylim=ylim, expand=FALSE) + ggtitle("Codex cells") + theme_void() + theme(plot.title=element_text(hjust=0.5))
p_merge <- ggplot() + geom_point(data=cell, aes(x, y), color="grey40", size=0.15, alpha=0.15) + geom_point(data=glycan, aes(x, y, color=pmin(total_glycan, q99)), size=0.22, alpha=0.85) + scale_color_viridis_c(limits=c(0, q99), option="D") + coord_fixed(xlim=xlim, ylim=ylim, expand=FALSE) + ggtitle("Merged") + theme_void() + theme(plot.title=element_text(hjust=0.5), legend.position="none")

p_all <- p_glycan + p_cell + p_merge + plot_layout(ncol=3); ggsave(out_png, p_all, width=18, height=6, dpi=300, bg="white")
