library(data.table); library(fields)

sample_id <- "0873-8"
qcdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration2/QC"
landdir <- "C:/Users/ananamat/Desktop/N-glycomics/Registration2/bigwarp_glycan"
landdir2 <- "C:/Users/ananamat/Desktop/N-glycomics/Registration2/bigwarp_BF"
qc_csv <- file.path(qcdir, paste0(sample_id, ".csv"))
land_gly <- file.path(landdir, paste0("landmarks_", sample_id, "_gly.csv"))
land_bf <- file.path(landdir2, paste0("landmarks_", sample_id, "_BF.csv"))
out_csv <- file.path(qcdir, paste0(sample_id, "_two_step_registration_QC.csv"))

read_landmarks <- function(f) {
  z <- fread(f, header=FALSE)
  setnames(z, 1:6, c("id","active","moving_x","moving_y","fixed_x","fixed_y"))
  z[as.character(active) %in% c("TRUE","true","True","1")]}
fit_affine <- function(src, dst) {
  X <- cbind(1, src)
  solve(crossprod(X), crossprod(X, dst))}
apply_affine <- function(pts, A) as.matrix(cbind(1, pts) %*% A)

qc0 <- fread(qc_csv, header=FALSE, fill=TRUE)
stopifnot(ncol(qc0) == 6)
stopifnot(all(tolower(as.character(qc0[[2]])) %in% c("true","1")))
qc <- qc0[, .(id=as.character(V1), Gly_x=as.numeric(V3), Gly_y=as.numeric(V4), CODEX_x=as.numeric(V5), CODEX_y=as.numeric(V6))]
stopifnot(nrow(qc) > 0, all(is.finite(as.matrix(qc[, .(Gly_x,Gly_y,CODEX_x,CODEX_y)]))))

lm_gly <- read_landmarks(land_gly)
gly_src <- as.matrix(lm_gly[, .(moving_x,moving_y)])
bf_dst <- as.matrix(lm_gly[, .(fixed_x,fixed_y)])
A <- fit_affine(gly_src, bf_dst)
bf_xy <- apply_affine(as.matrix(qc[, .(Gly_x,Gly_y)]), A)

lm_bf <- read_landmarks(land_bf)
bf_moving <- as.matrix(lm_bf[, .(moving_x,moving_y)])
codex_fixed <- as.matrix(lm_bf[, .(fixed_x,fixed_y)])
tpsx <- Tps(bf_moving, codex_fixed[, 1])
tpsy <- Tps(bf_moving, codex_fixed[, 2])
pred_x <- predict(tpsx, bf_xy)
pred_y <- predict(tpsy, bf_xy)

qc[, `:=`(BF_x=bf_xy[, 1], BF_y=bf_xy[, 2], Pred_CODEX_x=pred_x, Pred_CODEX_y=pred_y)]
qc[, `:=`(dx_px=Pred_CODEX_x-CODEX_x, dy_px=Pred_CODEX_y-CODEX_y)]
qc[, TRE_px := sqrt(dx_px^2+dy_px^2)]

q <- quantile(qc$TRE_px, c(0.25,0.75), names=FALSE)
cat(sprintf("Sample = %s\n", sample_id))
cat(sprintf("Independent landmarks = %d\n", nrow(qc)))
cat(sprintf("Mean TRE = %.2f pixels\n", mean(qc$TRE_px)))
print(qc[, .(id,TRE_px,dx_px,dy_px)])
fwrite(qc, out_csv)
