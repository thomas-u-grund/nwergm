# Reference fits for nwergm valued: R ergm 4.12.0 / ergm.count 4.1.3 MCMLE with a large sample. Data are simulated from the stated model.
# Writes cscripts/ref/valued/fit_<name>.csv (network), x.csv covariates are reused, and fits.csv (name, term, coef, se).
suppressMessages(library(ergm)); suppressMessages(library(ergm.count))
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "valued"))
xx <- read.csv("x.csv"); n <- 12
set.seed(2026)
x <- c(xx$x, 2, 3, 1, 4, 2)[1:n]; g <- c(xx$g, 1, 2, 2, 1, 2)[1:n]
write.csv(data.frame(x=x, g=g), "xfit.csv", row.names=FALSE)
Cc <- as.matrix(read.csv("cov.csv"))[1:7,1:7]; Cc <- matrix(Cc, 7, 7); Cc <- rbind(cbind(Cc, matrix(0.3, 7, 5)), matrix(0.3, 5, 12)); Cc <- (Cc + t(Cc))/2; write.csv(Cc, "covfit.csv", row.names=FALSE)
res <- NULL
run <- function(name, form, ref, coef, dir, nsamp=12000) {
  nw <- network.initialize(n, directed=dir); set.vertex.attribute(nw, "x", x); set.vertex.attribute(nw, "g", g)
  f0 <- as.formula(paste("nw ~", form))
  sim <- simulate(f0, coef=coef, response="w", reference=ref, nsim=1, basis=nw, control=control.simulate.formula(MCMC.burnin=200000))
  A <- as.matrix(sim, attrname="w")
  write.csv(A, paste0("fit_", name, ".csv"), row.names=FALSE)
  nw2 <- as.network(A, directed=dir, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); set.vertex.attribute(nw2, "x", x); set.vertex.attribute(nw2, "g", g)
  fit <- ergm(as.formula(paste("nw2 ~", form)), response="w", reference=ref, control=control.ergm(MCMC.samplesize=nsamp, MCMLE.maxit=40, seed=1))
  cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  print(summary(fit))
  res <<- rbind(res, data.frame(name=name, term=names(cf), coef=as.numeric(cf), se=as.numeric(se)))
  write.csv(res, "fits.csv", row.names=FALSE)
}
run("pois", "sum + nonzero + mutual", ~Poisson, c(0.2, -0.3, 0.15), TRUE)
run("binom", "sum + nodecov('x') + nodematch('g')", ~Binomial(5), c(-0.9, 0.05, 0.4), FALSE)
run("geom", "sum + nodeocov('x') + mutual", ~Geometric, c(-1.0, 0.05, 0.1), TRUE)
run("tw", "sum + transitiveweights + nodeicovar", ~Poisson, c(0.1, 0.05, 0.01), TRUE)
run("ucov", "sum + nodecovar + edgecov(Cc)", ~Poisson, c(0.2, 0.01, 0.3), FALSE)
run("unif", "sum + nonzero + atleast(threshold=3)", ~DiscUnif(0,4), c(0.1, -0.2, 0.3), TRUE)
