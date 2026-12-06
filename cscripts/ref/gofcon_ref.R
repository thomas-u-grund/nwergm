suppressMessages(library(ergm))
A <- as.matrix(read.csv("tta_A.csv")); g <- read.csv("tta_g.csv")$g
Au <- A; Au[lower.tri(Au)] <- t(Au)[lower.tri(Au)]
y <- network(Au, directed=FALSE); y %v% "g" <- g
f <- ergm(y ~ triangle + nodematch("g"), constraints=~edges, control=control.ergm(seed=5, MCMC.samplesize=4000))
print(round(summary(f)$coefficients[,1:2],4))
gg <- gof(f, GOF=~degree, control=control.gof.ergm(nsim=400, seed=6, MCMC.burnin=20000, MCMC.interval=2000), constraints=~edges)
print(round(gg$summary.deg[,c("obs","mean")],4))
write.csv(round(gg$summary.deg[,c("obs","mean")],4),"gofc_deg.csv")
m <- gg$summary.model; print(round(m[,c("obs","mean")],3))
