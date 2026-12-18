library(data.table); library(ggplot2); library(magick); library(patchwork)

regdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_prep_glycan"
landdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_glycan"
bf_img  <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/BF/BF_0873-8.tif"
in_csv  <- file.path(regdir, "glycan_for_bigwarp_0873-8.csv")
aff_csv <- file.path(landdir, "glycan_for_bigwarp_0873-8_affine.csv")
land_gly <- file.path(landdir, "landmarks_0873-8_gly.csv")
out_png  <- file.path(landdir, "0873-8_glycan_BF.png")

read_landmarks <- function(f){ lm <- fread(f, header=FALSE); setnames(lm, c("id","active","moving_x","moving_y","fixed_x","fixed_y")); lm[as.character(active) %in% c("TRUE","true","True","1")] }
fit_affine <- function(src, dst){ X <- cbind(1, src); solve(crossprod(X), crossprod(X, dst)) }
apply_affine <- function(pts, A) as.matrix(cbind(1, pts) %*% A)

pts <- fread(in_csv); stopifnot(all(c("x","y") %in% names(pts)))
lm <- read_landmarks(land_gly)
A <- fit_affine(as.matrix(lm[,.(moving_x,moving_y)]), as.matrix(lm[,.(fixed_x,fixed_y)]))
xy <- apply_affine(as.matrix(pts[,.(x,y)]), A)
pts[, c("x","y") := .(xy[,1], xy[,2])]
fwrite(pts, aff_csv)

glycan <- copy(pts)
hex_cols <- grep("^Hex", names(glycan), value=TRUE)
glycan[, total_glycan := rowSums(.SD, na.rm=TRUE), .SDcols=hex_cols]
q99 <- quantile(glycan$total_glycan, 0.99, na.rm=TRUE)

bf <- image_read(bf_img)
bf_info <- image_info(bf)
W <- bf_info$width[1]; H <- bf_info$height[1]
bf_raster <- as.raster(image_convert(bf, colorspace="gray"))
glycan_plot <- copy(glycan); glycan_plot[, y := (H - 1) - y]
glycan_plot <- glycan_plot[x >= 0 & x <= W - 1 & y >= 0 & y <= H - 1]

p_glycan <- ggplot() + geom_point(data=glycan_plot, aes(x, y, color=pmin(total_glycan, q99)), size=0.3, alpha=0.9) + scale_color_viridis_c(limits=c(0, q99), option="D") + coord_fixed(xlim=c(0, W-1), ylim=c(H-1, 0), expand=FALSE) + ggtitle("Glycan only") + theme_void() + theme(plot.title=element_text(hjust=0.5), legend.position="none")

p_bf <- ggplot() + annotation_raster(bf_raster, xmin=0, xmax=W-1, ymin=H-1, ymax=0) + coord_fixed(xlim=c(0, W-1), ylim=c(H-1, 0), expand=FALSE) + ggtitle("Bright field only") + theme_void() + theme(plot.title=element_text(hjust=0.5))

p_merge <- ggplot() + annotation_raster(bf_raster, xmin=0, xmax=W-1, ymin=H-1, ymax=0) + geom_point(data=glycan_plot, aes(x, y, color=pmin(total_glycan, q99)), size=0.3, alpha=0.9) + scale_color_viridis_c(limits=c(0, q99), option="D") + coord_fixed(xlim=c(0, W-1), ylim=c(H-1, 0), expand=FALSE) + ggtitle("Merged") + theme_void() + theme(plot.title=element_text(hjust=0.5), legend.position="none")

p_all <- p_glycan + p_bf + p_merge + plot_layout(ncol=3)
ggsave(out_png, p_all, width=15, height=5, dpi=600, bg="white", limitsize=FALSE)

