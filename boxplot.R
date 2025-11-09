# boxplot 

library(colorspace) 

col = qualitative_hcl(6, palette = "Set 2")


src <- "C:/Users/ayumi/Downloads/gp-prior/csv"

# hig uni 
hig_uni <- read.csv(file.path(src, "higdon_u=2.csv"))
# hig normal 
hig_normal <- read.csv(file.path(src, "higdon_normal.csv"))
# colville 
col_uni <- read.csv(file.path(src, "colville_uni.csv"))
col_normal <- read.csv(file.path(src, "colville_normal.csv"))

# hart 
hart_uni <- read.csv(file.path(src, "hart3d_uni.csv"))
hart_normal <- read.csv(file.path(src, "hart3d_normal.csv"))
# borehole
bore_uni <- read.csv(file.path(src, "Borehole_uni.csv"))
bore_normal <- read.csv(file.path(src, "Borehole_normal.csv"))

elec_normal <- read.csv(file.path(src, "Electrostatic_normal.csv"))
elec_uni <- read.csv(file.path(src, "Electrostatic_uni_2.csv"))

n <- 6  
spacing <- 0.14

x_positions <- c(1 + spacing * (-3:2), 2 + spacing * (-3:2), 3 + spacing * (-3:2), 
                 4 + spacing * (-3:2))

width <- 0.23
# rmse 
# spacing = 0.15

pdf("rmse_uniform.pdf", width = 7, height = 6.5)
par(mar = c(4.5, 4.5, 2, 1) + 0.1)
plot(x=1:4,
     y = rep(NA, 4),
     axes = F,
     cex.lab=1.4,
     log="y",
     xlab="",
     ylab="",
     ylim = c(0.0045, 1.59),
     xlim = range(x_positions))
boxplot(hig_uni$inv.rmse, at=x_positions[1], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hig_uni$beta.rmse, at=x_positions[2], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hig_uni$cauchy.rmse, at=x_positions[3], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hig_uni$gamma.rmse, at=x_positions[4],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hig_uni$log.rmse, at=x_positions[5], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)

boxplot(hig_uni$ref.rmse, at=x_positions[6], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=1.44, col="gray", lty=2, lwd=2)

boxplot(hart_uni$inv.rmse, at=x_positions[7], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hart_uni$beta.rmse, at=x_positions[8], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hart_uni$cauchy.rmse, at=x_positions[9], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hart_uni$gamma.rmse, at=x_positions[10],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hart_uni$log.rmse, at=x_positions[11], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hart_uni$ref.rmse, at=x_positions[12], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=2.44, col="gray", lty=2, lwd=2)

boxplot(col_uni$inv.rmse, at=x_positions[13], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(col_uni$beta.rmse, at=x_positions[14], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(col_uni$cauchy.rmse, at=x_positions[15], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(col_uni$gamma.rmse, at=x_positions[16],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(col_uni$log.rmse, at=x_positions[17], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(col_uni$ref.rmse, at=x_positions[18], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=3.44, col="gray", lty=2, lwd=2)
boxplot(bore_uni$inv.rmse, at=x_positions[19], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(bore_uni$beta.rmse, at=x_positions[20], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(bore_uni$cauchy.rmse, at=x_positions[21], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(bore_uni$gamma.rmse, at=x_positions[22],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(bore_uni$log.rmse, at=x_positions[23], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(bore_uni$ref.rmse, at=x_positions[24], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v = max(x_positions) + 0.146, lwd = 1)
axis(2,cex.axis=1.4,cex.lab=1.4)
axis(1,at=1:4,lab=c("Higdon","Hartmann", "Colville", "Borehole"), cex.axis=1.4,cex.lab=1.)
# legend("topright", inset=c(0,0.05), xpd=TRUE, legend=c("Gamma", "Beta", "Cauchy", "Log Normal", "Invese Gamma", "Jeffreys"), fill=col, cex=1)
mtext("RMSE in log scale", side = 2, line = 2.5, cex = 1.4)
# Add downward arrow below the y-axis label
arrows(x0 = par("usr")[1]-0.44, y0 = 0.023,
       x1 = par("usr")[1]-0.44, y1 = 0.015,
       col = "red", lwd = 2, length = 0.1, code = 2, xpd = TRUE)
dev.off()


label <- c("Inverse-Gamma", "Beta", "Half-Cauchy", "Gamma", "Log-Normal", "Jeffreys")

pdf("crps_uniform.pdf", width = 7, height = 6.5)
par(mar = c(4.5, 4.5, 2, 1) + 0.1)
# crps 
plot(x=1:4,
     y = rep(NA, 4),
     axes = F,
     cex.lab=1.4,
     log="y",
     xlab="",
     ylab="",
     ylim = c(0.002, 0.8),
     xlim = range(x_positions))
boxplot(hig_uni$inv.crps, at=x_positions[1], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hig_uni$beta.crps, at=x_positions[2], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hig_uni$cauchy.crps, at=x_positions[3], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hig_uni$gamma.crps, at=x_positions[4],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hig_uni$log.crps, at=x_positions[5], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hig_uni$ref.crps, at=x_positions[6], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v=1.44, col="gray", lty=2, lwd=2)

boxplot(hart_uni$inv.crps, at=x_positions[7], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hart_uni$beta.crps, at=x_positions[8], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hart_uni$cauchy.crps, at=x_positions[9], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hart_uni$gamma.crps, at=x_positions[10],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hart_uni$log.crps, at=x_positions[11], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hart_uni$ref.crps, at=x_positions[12], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=2.44, col="gray", lty=2, lwd=2)

boxplot(col_uni$inv.crps, at=x_positions[13], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(col_uni$beta.crps, at=x_positions[14], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(col_uni$cauchy.crps, at=x_positions[15], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(col_uni$gamma.crps, at=x_positions[16],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(col_uni$log.crps, at=x_positions[17], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(col_uni$ref.crps, at=x_positions[18], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v=3.44, col="gray", lty=2, lwd=2)

boxplot(bore_uni$inv.crps, at=x_positions[19], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(bore_uni$beta.crps, at=x_positions[20], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(bore_uni$cauchy.crps, at=x_positions[21], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(bore_uni$gamma.crps, at=x_positions[22],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(bore_uni$log.crps, at=x_positions[23], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(bore_uni$ref.crps, at=x_positions[24], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v = max(x_positions) + 0.146, lwd = 1)
axis(2,cex.axis=1.4,cex.lab=1.4)
axis(1,at=1:4,lab=c("Higdon","Hartmann", "Colville", "Borehole"), cex.axis=1.4,cex.lab=1.4)
legend("bottomleft", inset=c(0,0), xpd=TRUE, legend=label, fill=col, cex=1.2, bty = "o", 
       bg = "white")

mtext("CRPS in log scale", side = 2, line = 2.5, cex = 1.4)

# Add downward arrow below the y-axis label
arrows(x0 = par("usr")[1] - 0.44, y0 = 0.0115,
       x1 = par("usr")[1] - 0.44, y1 = 0.007,
       col = "red", lwd = 2, length = 0.1, code = 2, xpd = TRUE)
dev.off()


# coverage 

pdf("picr_uniform.pdf", width = 7, height = 6.5)
par(mar = c(4.5, 4.5, 2, 1) + 0.1)
plot(x=1:4,
     y = rep(NA, 4),
     axes = F,
     cex.lab=1.4,
     # log="y",
     xlab="",
     ylab="",
     ylim = c(0.2, 1),
     xlim = range(x_positions))

boxplot(hig_uni$inv.coverage, at=x_positions[1], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hig_uni$beta.coverage, at=x_positions[2], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hig_uni$cauchy.coverage, at=x_positions[3], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hig_uni$gamma.coverage, at=x_positions[4],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hig_uni$log.coverage, at=x_positions[5], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hig_uni$ref.coverage, at=x_positions[6], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=1.44, col="gray", lty=2, lwd=2)
boxplot(hart_uni$inv.coverage, at=x_positions[7], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hart_uni$beta.coverage, at=x_positions[8], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hart_uni$cauchy.coverage, at=x_positions[9], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hart_uni$gamma.coverage, at=x_positions[10],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hart_uni$log.coverage, at=x_positions[11], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hart_uni$ref.coverage, at=x_positions[12], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=2.44, col="gray", lty=2, lwd=2)

boxplot(col_uni$inv.coverage, at=x_positions[13], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(col_uni$beta.coverage, at=x_positions[14], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(col_uni$cauchy.coverage, at=x_positions[15], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(col_uni$gamma.coverage, at=x_positions[16],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(col_uni$log.coverage, at=x_positions[17], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(col_uni$ref.coverage, at=x_positions[18], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v=3.44, col="gray", lty=2, lwd=2)


boxplot(bore_uni$inv.coverage, at=x_positions[19], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(bore_uni$beta.coverage, at=x_positions[20], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(bore_uni$cauchy.coverage, at=x_positions[21], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(bore_uni$gamma.coverage, at=x_positions[22],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(bore_uni$log.coverage, at=x_positions[23], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(bore_uni$ref.coverage, at=x_positions[24], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v = max(x_positions) + 0.146, lwd = 1)
ticks <- c(0.2, 0.4, 0.6, 0.8, 0.95, 1.0)
axis(2,cex.axis=1.4,cex.lab=1.4, ticks)
axis(1,at=1:4,lab=c("Higdon","Hartmann", "Colville", "Borehole"), cex.axis=1.4,cex.lab=1.4)
# legend("bottomright", inset=c(0,0.07), xpd=TRUE, legend=c("Gamma", "Beta", "Cauchy", "Log Normal", "Invese Gamma", "Jeffreys"), fill=col, cex=1)
mtext("PICR", side = 2, line = 2.5, cex = 1.5)

abline(h=0.95, col="red", lty=2, lwd=3.5)
# Add downward arrow below the y-axis label
# arrows(x0 = par("usr")[1] - 0.27, y0 = 0.9,
#        x1 = par("usr")[1] - 0.27, y1 = 0.945,
#        col = "red", lwd = 2, length = 0.1, code = 2, xpd = TRUE)
# 
# arrows(x0 = par("usr")[1] - 0.27, y0 = 1,
#        x1 = par("usr")[1] - 0.27, y1 = 0.955,
#        col = "red", lwd = 2, length = 0.1, code = 2, xpd = TRUE)
dev.off()


# normal 

pdf("rmse_normal.pdf", width = 7, height = 6.5)
par(mar = c(4.5, 4.5, 2, 1) + 0.1)
plot(x=1:4,
     y = rep(NA, 4),
     axes = F,
     cex.lab=1.4,
     log="y",
     xlab="",
     ylab="",
     ylim = c(0.003, 1.6),
     xlim = range(x_positions))
boxplot(hig_normal$inv.rmse, at=x_positions[1], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hig_normal$beta.rmse, at=x_positions[2], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hig_normal$cauchy.rmse, at=x_positions[3], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hig_normal$gamma.rmse, at=x_positions[4],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hig_normal$log.rmse, at=x_positions[5], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)

boxplot(hig_normal$ref.rmse, at=x_positions[6], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=1.44, col="gray", lty=2, lwd=2)

boxplot(hart_normal$inv.rmse, at=x_positions[7], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hart_normal$beta.rmse, at=x_positions[8], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hart_normal$cauchy.rmse, at=x_positions[9], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hart_normal$gamma.rmse, at=x_positions[10],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hart_normal$log.rmse, at=x_positions[11], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hart_normal$ref.rmse, at=x_positions[12], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=2.44, col="gray", lty=2, lwd=2)

boxplot(col_normal$inv.rmse, at=x_positions[13], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(col_normal$beta.rmse, at=x_positions[14], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(col_normal$cauchy.rmse, at=x_positions[15], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(col_normal$gamma.rmse, at=x_positions[16],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(col_normal$log.rmse, at=x_positions[17], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(col_normal$ref.rmse, at=x_positions[18], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=3.44, col="gray", lty=2, lwd=2)
boxplot(bore_normal$inv.rmse, at=x_positions[19], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(bore_normal$beta.rmse, at=x_positions[20], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(bore_normal$cauchy.rmse, at=x_positions[21], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(bore_normal$gamma.rmse, at=x_positions[22],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(bore_normal$log.rmse, at=x_positions[23], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(bore_normal$ref.rmse, at=x_positions[24], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v = max(x_positions) + 0.146, lwd = 1)
axis(2,cex.axis=1.4,cex.lab=1.4)
axis(1,at=1:4,lab=c("Higdon","Hartmann", "Colville", "Borehole"), cex.axis=1.4,cex.lab=1.4)
# legend("topright", inset=c(0,0), xpd=TRUE, legend=c("Gamma", "Beta", "Cauchy", "Log Normal", "Invese Gamma", "Jeffreys"), fill=col, cex=1)
mtext("RMSE in log scale", side = 2, line = 2.5, cex = 1.4)

# Add downward arrow below the y-axis label
arrows(x0 = par("usr")[1] - 0.44, y0 = 0.018,
       x1 = par("usr")[1] - 0.44, y1 = 0.011,
       col = "red", lwd = 2, length = 0.1, code = 2, xpd = TRUE)
dev.off()


# crps 

pdf("crps_normal.pdf", width = 7, height = 6.5)
par(mar = c(4.5, 4.5, 2, 1) + 0.1)
plot(x=1:4,
     y = rep(NA, 4),
     axes = F,
     cex.lab=1.4,
     log="y",
     xlab="",
     ylab="",
     ylim = c(0.002, 1.1),
     xlim = range(x_positions))
boxplot(hig_normal$inv.crps, at=x_positions[1], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hig_normal$beta.crps, at=x_positions[2], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hig_normal$cauchy.crps, at=x_positions[3], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hig_normal$gamma.crps, at=x_positions[4],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hig_normal$log.crps, at=x_positions[5], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hig_normal$ref.crps, at=x_positions[6], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v=1.44, col="gray", lty=2, lwd=2)

boxplot(hart_normal$inv.crps, at=x_positions[7], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hart_normal$beta.crps, at=x_positions[8], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hart_normal$cauchy.crps, at=x_positions[9], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hart_normal$gamma.crps, at=x_positions[10],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hart_normal$log.crps, at=x_positions[11], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hart_normal$ref.crps, at=x_positions[12], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=2.44, col="gray", lty=2, lwd=2)

boxplot(col_normal$inv.crps, at=x_positions[13], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(col_normal$beta.crps, at=x_positions[14], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(col_normal$cauchy.crps, at=x_positions[15], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(col_normal$gamma.crps, at=x_positions[16],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(col_normal$log.crps, at=x_positions[17], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(col_normal$ref.crps, at=x_positions[18], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v=3.44, col="gray", lty=2, lwd=2)

boxplot(bore_normal$inv.crps, at=x_positions[19], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(bore_normal$beta.crps, at=x_positions[20], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(bore_normal$cauchy.crps, at=x_positions[21], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(bore_normal$gamma.crps, at=x_positions[22],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(bore_normal$log.crps, at=x_positions[23], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(bore_normal$ref.crps, at=x_positions[24], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v = max(x_positions) + 0.146, lwd = 1)
axis(2,cex.axis=1.4,cex.lab=1.4)
axis(1,at=1:4,lab=c("Higdon","Hartmann", "Colville", "Borehole"), cex.axis=1.4,cex.lab=1.4)
legend("bottomleft", inset=c(0,0), xpd=TRUE, legend=label, fill=col, cex=1.2, bty = "o", 
       bg = "white")
mtext("CRPS in log scale", side = 2, line = 2.5, cex = 1.4)

# Add downward arrow below the y-axis label
arrows(x0 = par("usr")[1] - 0.44, y0 = 0.013,
       x1 = par("usr")[1] - 0.44, y1 = 0.008,
       col = "red", lwd = 2, length = 0.1, code = 2, xpd = TRUE)
dev.off()



# coverage 
pdf("picr_normal.pdf", width = 7, height = 6.5)
par(mar = c(4.5, 4.5, 2, 1) + 0.1)
plot(x=1:4,
     y = rep(NA, 4),
     axes = F,
     cex.lab=1.4,
     # log="y",
     xlab="",
     ylab="",
     ylim = c(0.2, 1),
     xlim = range(x_positions))
boxplot(hig_normal$inv.coverage, at=x_positions[1], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hig_normal$beta.coverage, at=x_positions[2], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hig_normal$cauchy.coverage, at=x_positions[3], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hig_normal$gamma.coverage, at=x_positions[4],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hig_normal$log.coverage, at=x_positions[5], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hig_normal$ref.coverage, at=x_positions[6], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=1.44, col="gray", lty=2, lwd=2)
boxplot(hart_normal$inv.coverage, at=x_positions[7], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(hart_normal$beta.coverage, at=x_positions[8], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(hart_normal$cauchy.coverage, at=x_positions[9], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(hart_normal$gamma.coverage, at=x_positions[10],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(hart_normal$log.coverage, at=x_positions[11], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(hart_normal$ref.coverage, at=x_positions[12], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)

abline(v=2.44, col="gray", lty=2, lwd=2)

boxplot(col_normal$inv.coverage, at=x_positions[13], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(col_normal$beta.coverage, at=x_positions[14], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(col_normal$cauchy.coverage, at=x_positions[15], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(col_normal$gamma.coverage, at=x_positions[16],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(col_normal$log.coverage, at=x_positions[17], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(col_normal$ref.coverage, at=x_positions[18], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v=3.44, col="gray", lty=2, lwd=2)


boxplot(bore_normal$inv.coverage, at=x_positions[19], add=TRUE, axes=F, boxwex=width, col=col[1], outline = T)
boxplot(bore_normal$beta.coverage, at=x_positions[20], add=TRUE, axes=F, boxwex=width, col=col[2], outline = T)
boxplot(bore_normal$cauchy.coverage, at=x_positions[21], add=TRUE, axes=F, boxwex=width, col=col[3], outline = T)
boxplot(bore_normal$gamma.coverage, at=x_positions[22],  add=TRUE, axes=F, boxwex=width, col=col[4], outline = T)
boxplot(bore_normal$log.coverage, at=x_positions[23], add=TRUE, axes=F, boxwex=width, col=col[5], outline = T)
boxplot(bore_normal$ref.coverage, at=x_positions[24], add=TRUE, axes=F, boxwex=width, col=col[6], outline = T)
abline(v = max(x_positions) + 0.146, lwd = 1)
ticks <- c(0.2, 0.4, 0.6, 0.8, 0.95, 1.0)
axis(2,cex.axis=1.4,cex.lab=1.4, ticks)
# axis(2,cex.axis=1.4,cex.lab=1.4)
axis(1,at=1:4,lab=c("Higdon","Hartmann", "Colville", "Borehole"), cex.axis=1.4,cex.lab=1.4)
# legend("bottomright", inset=c(0,0.07), xpd=TRUE, legend=c("Gamma", "Beta", "Cauchy", "Log Normal", "Invese Gamma", "Jeffreys"), fill=col, cex=1)
mtext("PICR", side = 2, line = 2.5, cex = 1.4)
abline(h=0.95, col="red", lty=2, lwd=3.5)
dev.off()




############ Electrostatic Potential ##################
col = qualitative_hcl(6, palette = "Set 2")
label <-  c("Inverse-Gamma", "Beta", "Half-Cauchy", "Gamma", "Log-Normal", "Jeffreys")


# rmse 
pdf("electro_rmse_uniform.pdf", width = 9, height = 8.5)
par(mar = c(4.5, 4.5, 1, 1) + 0.1)
boxplot(elec_uni$inv.rmse, elec_uni$beta.rmse, elec_uni$cauchy.rmse, elec_uni$gamma.rmse, elec_uni$log.rmse, xaxt="n",
        elec_uni$ref.rmse, col = col, names=label, cex.axis=1.6, cex.lab=1.5, log="y", ylab="RMSE in log scale")
arrows(x0 = par("usr")[1] -0.6 , y0 = 0.017,
       x1 = par("usr")[1]-0.6, y1 = 0.014,
       col = "red", lwd = 3, length = 0.1, code = 2, xpd = TRUE)
dev.off()


# crps 
pdf("electro_crps_uniform.pdf", width = 9, height = 8.5)
par(mar = c(4.5, 4.5, 1, 1) + 0.1)
boxplot(elec_uni$inv.crps, elec_uni$beta.crps, elec_uni$cauchy.crps, elec_uni$gamma.crps, elec_uni$log.crps,xaxt="n",
        elec_uni$ref.crps, col = col, names=label, cex.axis=1.6, cex.lab=1.5, log="y", ylab="CRPS in log scale")
arrows(x0 = par("usr")[1] -0.6 , y0 = 0.010,
       x1 = par("usr")[1]-0.6, y1 = 0.0085,
       col = "red", lwd = 3, length = 0.1, code = 2, xpd = TRUE)
legend("topright", inset=c(0,0), xpd=TRUE, legend=label, fill=col, cex=1.8)
dev.off()


# coverage 
pdf("electro_picr_uniform.pdf", width = 9, height = 8.5)
par(mar = c(4.5, 4.5, 1, 1) + 0.1)
boxplot(elec_uni$inv.coverage, elec_uni$beta.coverage, elec_uni$cauchy.coverage, elec_uni$gamma.coverage, elec_uni$log.coverage, xaxt="n",
        elec_uni$ref.coverage, col = col, names=label, cex.axis=1.6, cex.lab=1.5, ylab="PICR", yaxt="n")
ticks <- c(0.2, 0.4, 0.6, 0.8, 0.95, 1.0)
axis(2,cex.axis=1.4,cex.lab=1.25, ticks)
abline(h=0.95, col="red", lty=2, lwd=4)
dev.off()

# rmse 

pdf("electro_rmse_normal.pdf", width = 9, height = 8.5)
par(mar = c(4.5, 4.5, 1, 1) + 0.1)
boxplot(elec_normal$inv.rmse, elec_normal$beta.rmse, elec_normal$cauchy.rmse, elec_normal$gamma.rmse, elec_normal$log.rmse, xaxt="n",
        elec_normal$ref.rmse, col = col, names=label, cex.axis=1.6, cex.lab=1.5, log="y", ylab="RMSE in log scale")
arrows(x0 = par("usr")[1] -0.6 , y0 = 0.033,
       x1 = par("usr")[1]-0.6, y1 = 0.025,
       col = "red", lwd = 3, length = 0.1, code = 2, xpd = TRUE)
dev.off()

# crps 
pdf("electro_crps_normal.pdf", width = 9, height = 8.5)
par(mar = c(4.5, 4.5, 1, 1) + 0.1)
boxplot(elec_normal$inv.crps, elec_normal$beta.crps, elec_normal$cauchy.crps, elec_normal$gamma.crps, elec_normal$log.crps,xaxt="n",
        elec_normal$ref.crps, col = col, names=label, cex.axis=1.6, cex.lab=1.5, log="y", ylab="CRPS in log scale")
arrows(x0 = par("usr")[1] -0.6 , y0 = 0.0175,
       x1 = par("usr")[1]-0.6, y1 = 0.0135,
       col = "red", lwd = 3, length = 0.1, code = 2, xpd = TRUE)
# legend("topleft", inset=c(0,0), xpd=TRUE, legend=label, fill=col, cex=1.7)
dev.off()

# coverage 
pdf("electro_picr_normal.pdf", width = 9, height = 8.5)
par(mar = c(4.5, 4.5, 1, 1) + 0.1)
boxplot(elec_normal$gamma.coverage, elec_normal$beta.coverage, elec_normal$cauchy.coverage, elec_normal$log.coverage, elec_normal$inv.coverage,
        elec_normal$ref.coverage, col = col, names=label, cex.axis=1.6, cex.lab=1.5, ylab="PICR", yaxt="n", xaxt="n")
ticks <- c(0.2, 0.4, 0.6, 0.8, 0.95, 1.0)
axis(2,cex.axis=1.25,cex.lab=1.2, ticks)
abline(h=0.95, col="red", lty=2, lwd=4)
dev.off()




#-----------------------------------------------------
# by function 
n <- 3 
spacing <- 0.11

x_positions <- c(1 + spacing * (-1:1), 2 + spacing * (-1:1), 3 + spacing * (-1:1),
                 4 + spacing * (-1:1), 5 + spacing * (-1:1), 6 + spacing * (-1:1))


plot(x=1:6,
     y = rep(NA, 6),
     axes = F,
     cex.lab=1.5,
     log="y",
     xlab="",
     ylab="RMSE in log",
     ylim = c(0.003, 1.5),
     xlim = range(x_positions))
boxplot(hig_uni$gamma.rmse, at=x_positions[1],  add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$gamma.rmse, at=x_positions[2],  add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$gamma.rmse, at=x_positions[3],  add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)

boxplot(hig_uni$beta.rmse, at=x_positions[4], add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$beta.rmse, at=x_positions[5], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$beta.rmse, at=x_positions[6], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)

boxplot(hig_uni$cauchy.rmse, at=x_positions[7], add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$cauchy.rmse, at=x_positions[8], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$cauchy.rmse, at=x_positions[9], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)

boxplot(hig_uni$log.rmse, at=x_positions[10], add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$log.rmse, at=x_positions[11], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$log.rmse, at=x_positions[12], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)

boxplot(hig_uni$inv.rmse, at=x_positions[13], add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$inv.rmse, at=x_positions[14], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$inv.rmse, at=x_positions[15], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)


boxplot(hig_uni$ref.rmse, at=x_positions[16], add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$ref.rmse, at=x_positions[17], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$ref.rmse, at=x_positions[18], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)

axis(2,cex.axis=1.25,cex.lab=1.25)
axis(1,at=1:6,lab=c("Gamma", "Beta", "Cauchy", "Log Normal", "Invese Gamma", "Jeffrey"), cex.axis=1.25,cex.lab=1.25)
legend("topright", inset=c(0,-0.02), xpd=TRUE, legend=c("Higdon","Colville", "Borehole"), fill=col[1:3], cex=1)


