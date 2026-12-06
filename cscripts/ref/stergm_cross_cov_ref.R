# reference results for nwergm stergm with edgecov(), hamming() in the term lists of cross() and change() (R tergm 4.2.2, CMLE); run in cscripts/ref/
# the fixture stergm/st_wu.csv (symmetric) and stergm/st_wd.csv (directed) hold the dyadic covariates
.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages({library(tergm); library(network)})
n <- 25; Tn <- 5
xz <- read.csv("stergm/st_x.csv")
if (!file.exists("stergm/st_wu.csv")) {
  set.seed(77)
  W <- matrix(round(runif(n * n, 0, 3)), n, n); Wu <- W; Wu[lower.tri(Wu)] <- t(Wu)[lower.tri(Wu)]; diag(Wu) <- 0; diag(W) <- 0
  write.csv(data.frame(row = rep(1:n, n), col = rep(1:n, each = n), w = as.vector(Wu)), "stergm/st_wu.csv", row.names = FALSE)
  write.csv(data.frame(row = rep(1:n, n), col = rep(1:n, each = n), w = as.vector(W)), "stergm/st_wd.csv", row.names = FALSE)
}
rdw <- function(f) { d <- read.csv(f); M <- matrix(0, n, n); M[cbind(d$row, d$col)] <- d$w; M }
Wu <- rdw("stergm/st_wu.csv"); Wd <- rdw("stergm/st_wd.csv")
rd <- function(pref, directed) lapply(1:Tn, function(t) { e <- read.csv(sprintf("stergm/%s_net%d.csv", pref, t)); A <- matrix(0, n, n); A[cbind(e$row, e$col)] <- 1
  g <- network(A, directed=directed); set.vertex.attribute(g, "x", xz$x); set.vertex.attribute(g, "z", xz$z); g })
nu <- rd("su", FALSE); nd <- rd("sd", TRUE)
show <- function(lbl, f) { cat("==", lbl, "\n"); s <- summary(f)$coefficients; print(round(s[, 1:2], 5)); cat("logLik", format(as.numeric(logLik(f))), "\n") }
H1 <- as.matrix(nu[[1]])
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Cross(~edgecov(Wu)), estimate="CMLE"); show("E1 Form edges; Persist edges; Cross edgecov", f)
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Change(~edgecov(Wu) + nodematch("x")), estimate="CMLE"); show("E2 Form edges; Persist edges; Change edgecov nodematch(x)", f)
f <- tergm(nu ~ Cross(~edges + edgecov(Wu)) + Change(~hamming(H1)), estimate="CMLE"); show("E3 Cross edges edgecov; Change hamming", f)
f <- tergm(nu ~ Form(~edges + edgecov(Wu)) + Persist(~edges) + Cross(~edgecov(Wu)), estimate="CMLE"); show("E4 Form edges edgecov; Persist edges; Cross edgecov", f)
f <- tergm(nd ~ Form(~edges) + Persist(~edges + edgecov(Wd)) + Change(~edgecov(Wd)), estimate="CMLE"); show("E5 directed Form edges; Persist edges edgecov; Change edgecov", f)
f <- tergm(nd ~ Form(~edges) + Persist(~edges) + Cross(~mutual + edgecov(Wd)), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=1))); show("E6 MCMLE directed Form edges; Persist edges; Cross mutual edgecov", f)
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Change(~triangle + edgecov(Wu)), estimate="CMLE", control=control.tergm(seed=3, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=3))); show("E7 MCMLE undirected Form edges; Persist edges; Change triangle edgecov", f)
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Cross(~edges), estimate="CMLE"); show("C1 collinear Form edges; Persist edges; Cross edges (NA)", f)
f <- tergm(nd ~ Form(~edges) + Persist(~edges) + Cross(~edges + mutual), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=1))); show("C2 MCMLE collinear Form edges; Persist edges; Cross edges mutual", f)
f <- tergm(nd ~ Form(~edges) + Persist(~edges) + Cross(~twopath), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=8000, MCMC.interval=1000, seed=1))); show("S1 MCMLE directed Form edges; Persist edges; Cross twopath", f)
f <- tergm(nd ~ Form(~edges) + Persist(~edges) + Change(~transitive), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=8000, MCMC.interval=1000, seed=1))); show("S2 MCMLE directed Form edges; Persist edges; Change transitive", f)
f <- tergm(nd ~ Form(~edges) + Persist(~edges) + Cross(~edges), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=2000, MCMC.interval=500, seed=1))); show("S3 dyad-independent directed collinear Cross edges", f)
