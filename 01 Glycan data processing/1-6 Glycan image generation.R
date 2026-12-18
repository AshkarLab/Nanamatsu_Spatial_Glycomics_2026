library(data.table); library(png)

csv_dir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration/bigwarp_prep_glycan"
sample_files <- list.files(csv_dir, pattern="^samples_merged_coordinates_intensities_filtered_.*\\.csv$", full.names=TRUE)

make_exact_png <- function(df, out_png, out_csv, W=3600L, r=5L){
  df <- as.data.table(df)
  hex_cols <- grep("^Hex", names(df), value=TRUE); stopifnot(length(hex_cols)>0)
  df[, total_glycan := rowSums(.SD, na.rm=TRUE), .SDcols=hex_cols]
  q99 <- quantile(df$total_glycan, 0.99, na.rm=TRUE)
  xr <- range(df$x, na.rm=TRUE); yr <- range(df$y, na.rm=TRUE); H <- max(1L, round(W*diff(yr)/diff(xr)))
  df[, x := as.integer(round((x-xr[1])/diff(xr)*(W-1)))]; df[, y := as.integer(round((yr[2]-y)/diff(yr)*(H-1)))]
  df[, x := pmin(W-1L,pmax(0L,x))]; df[, y := pmin(H-1L,pmax(0L,y))]
  den <- max(q99, .Machine$double.eps)
  idx <- pmax(1L, pmin(256L, 1L+floor(pmin(df$total_glycan,q99)/den*255L)))
  pal <- grDevices::colorRampPalette(c("#440154","#3B528B","#21908C","#5EC962","#FDE725"))(256)
  img <- array(0, dim=c(H,W,4)); img[,,4] <- 1
  for(i in seq_len(nrow(df))){
    col <- as.numeric(grDevices::col2rgb(pal[idx[i]])/255)
    x1 <- max(1L, df$x[i]+1L-r); x2 <- min(W, df$x[i]+1L+r)
    y1 <- max(1L, df$y[i]+1L-r); y2 <- min(H, df$y[i]+1L+r)
    img[y1:y2, x1:x2, 1] <- col[1]; img[y1:y2, x1:x2, 2] <- col[2]; img[y1:y2, x1:x2, 3] <- col[3]}
  writePNG(img, out_png); fwrite(df, out_csv)}

for(f in sample_files){
  sample <- sub("^samples_merged_coordinates_intensities_filtered_(.*)\\.csv$", "\\1", basename(f))
  make_exact_png(fread(f), file.path(csv_dir, paste0("glycan_for_bigwarp_", sample, ".png")), file.path(csv_dir, paste0("glycan_for_bigwarp_", sample, ".csv")), W=3600L, r=5L)
  cat("Done:", sample, "\n")}
cat("Finished:", length(sample_files), "samples\n")
