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
# borehole
bore_uni <- read.csv(file.path(src, "Borehole_uni.csv"))
bore_normal <- read.csv(file.path(src, "Borehole_normal.csv"))


n <- 6  
spacing <- 0.13

x_positions <- c(1 + spacing * (-3:2), 2 + spacing * (-3:2), 3 + spacing * (-3:2))

# rmse 
# spacing = 0.15
plot(x=1:3,
     y = rep(NA, 3),
     axes = F,
     cex.lab=1.5,
     log="y",
     xlab="",
     ylab="RMSE in log",
     ylim = c(0.003, 1.5),
     xlim = range(x_positions))
boxplot(hig_uni$gamma.rmse, at=x_positions[1],  add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(hig_uni$beta.rmse, at=x_positions[2], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(hig_uni$cauchy.rmse, at=x_positions[3], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)
boxplot(hig_uni$log.rmse, at=x_positions[4], add=TRUE, axes=F, boxwex=.2, col=col[4], outline = T)
boxplot(hig_uni$inv.rmse, at=x_positions[5], add=TRUE, axes=F, boxwex=.2, col=col[5], outline = T)
boxplot(hig_uni$ref.rmse, at=x_positions[6], add=TRUE, axes=F, boxwex=.2, col=col[6], outline = T)


boxplot(col_uni$gamma.rmse, at=x_positions[7],  add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(col_uni$beta.rmse, at=x_positions[8], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(col_uni$cauchy.rmse, at=x_positions[9], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)
boxplot(col_uni$log.rmse, at=x_positions[10], add=TRUE, axes=F, boxwex=.2, col=col[4], outline = T)
boxplot(col_uni$inv.rmse, at=x_positions[11], add=TRUE, axes=F, boxwex=.2, col=col[5], outline = T)
boxplot(col_uni$ref.rmse, at=x_positions[12], add=TRUE, axes=F, boxwex=.2, col=col[6], outline = T)

boxplot(bore_uni$gamma.rmse, at=x_positions[13],  add=TRUE, axes=F, boxwex=.2, col=col[1], outline = T)
boxplot(bore_uni$beta.rmse, at=x_positions[14], add=TRUE, axes=F, boxwex=.2, col=col[2], outline = T)
boxplot(bore_uni$cauchy.rmse, at=x_positions[15], add=TRUE, axes=F, boxwex=.2, col=col[3], outline = T)
boxplot(bore_uni$log.rmse, at=x_positions[16], add=TRUE, axes=F, boxwex=.2, col=col[4], outline = T)
boxplot(bore_uni$inv.rmse, at=x_positions[17], add=TRUE, axes=F, boxwex=.2, col=col[5], outline = T)
boxplot(bore_uni$ref.rmse, at=x_positions[18], add=TRUE, axes=F, boxwex=.2, col=col[6], outline = T)

axis(2,cex.axis=1.25,cex.lab=1.25)
axis(1,at=1:3,lab=c("Higdon","Colville", "Borehole"), cex.axis=1.25,cex.lab=1.25)
legend("topright", inset=c(0,0.09), xpd=TRUE, legend=c("Gamma", "Beta", "Cauchy", "Log Normal", "Invese Gamma", "Jeffrey"), fill=col, cex=1)



# by function 
n <- 3 
spacing <- 0.13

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


