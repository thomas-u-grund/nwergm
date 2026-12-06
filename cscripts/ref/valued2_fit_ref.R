# Reference fits for the second part of nwergm valued: R ergm 4.12.0 / ergm.count 4.1.3 MCMLE with a large sample on data simulated from the stated
# model: a larger network, binary terms of the nonzero network, an operator term, the continuous references StdNormal and Unif(0,3), and the
# blockdiag constraint. Writes cscripts/ref/valued/fit2_<name>.csv (network), x2.csv (node variables), fits2.csv (name, term, coef, se) and
# gof2_<name>.csv (R gof(): observed and simulated mean of the model statistics and of the cdf, for two of the fits).
suppressMessages(library(ergm)); suppressMessages(library(ergm.count))
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "valued"))
set.seed(2027)
nmax <- 36
x2 <- c(read.csv("xfit.csv")$x, sample(1:4, nmax - 12, replace=TRUE)); g2 <- c(read.csv("xfit.csv")$g, sample(1:2, nmax - 12, replace=TRUE))
b2 <- rep(1:2, each=8, length.out=nmax)  # contiguous blocks for blockdiag
write.csv(data.frame(x=x2, g=g2, b=b2), "x2.csv", row.names=FALSE)
res <- NULL
run <- function(name, n, form, ref, coef, dir, nsamp=10000, cons=~., burn=300000) {
  nw <- network.initialize(n, directed=dir); set.vertex.attribute(nw, "x", x2[1:n]); set.vertex.attribute(nw, "g", g2[1:n]); set.vertex.attribute(nw, "b", b2[1:n])
  f0 <- as.formula(paste("nw ~", form))
  sim <- simulate(f0, coef=coef, response="w", reference=ref, constraints=cons, nsim=1, basis=nw, control=control.simulate.formula(MCMC.burnin=burn))
  A <- as.matrix(sim, attrname="w")
  write.csv(A, paste0("fit2_", name, ".csv"), row.names=FALSE)
  nw2 <- as.network(A, directed=dir, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); set.vertex.attribute(nw2, "x", x2[1:n]); set.vertex.attribute(nw2, "g", g2[1:n]); set.vertex.attribute(nw2, "b", b2[1:n])
  t0 <- Sys.time()
  fit <- ergm(as.formula(paste("nw2 ~", form)), response="w", reference=ref, constraints=cons, control=control.ergm(MCMC.samplesize=nsamp, MCMLE.maxit=40, seed=1))
  cat(name, "R time", format(Sys.time() - t0), "\n")
  cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  print(summary(fit))
  if (name %in% c("big", "std")) {
    gf <- gof(fit, control=control.gof.ergm(nsim=400, seed=3))
    gm <- as.data.frame(gf$summary.model); gm$name <- rownames(gm)
    gc <- as.data.frame(gf$summary.cdf); gc$name <- rownames(gc)
    write.csv(rbind(cbind(kind="model", gm[, c("name", "obs", "mean")]), cbind(kind="cdf", gc[, c("name", "obs", "mean")])), paste0("gof2_", name, ".csv"), row.names=FALSE)
  }
  res <<- rbind(res, data.frame(name=name, term=names(cf), coef=as.numeric(cf), se=as.numeric(se)))
  write.csv(res, "fits2.csv", row.names=FALSE)
}
run("big", 36, "sum + nonzero + mutual + nodeocov('x')", ~Poisson, c(0.2, -0.3, 0.15, 0.03), TRUE)
run("bnon", 14, "sum + B(~mutual,'nonzero') + B(~ttriple,'nonzero')", ~Poisson, c(0.2, 0.3, -0.02), TRUE)
run("std", 12, "sum + mutual(form='product') + nodecov('x')", ~StdNormal, c(0.3, 0.15, 0.1), TRUE)
run("unif", 12, "sum + mutual(form='product')", ~Unif(0, 3), c(0.4, 0.2), TRUE)
run("blk", 16, "sum + nonzero", ~Poisson, c(0.1, -0.3), FALSE, cons=~blockdiag("b"))
run("op", 12, "sum + Sum('sum'~nonzero+atleast(threshold=3),'tot')", ~Poisson, c(0.1, -0.25), TRUE)
