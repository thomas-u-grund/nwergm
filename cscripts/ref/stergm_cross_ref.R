# reference results for nwergm stergm with cross() and change() against R tergm (CMLE); run in cscripts/ref/ (reads the fixture of stergm_ref.R)
.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages({library(tergm); library(network)})
n <- 25; Tn <- 5
xz <- read.csv("stergm/st_x.csv")
rd <- function(pref, directed) lapply(1:Tn, function(t) { e <- read.csv(sprintf("stergm/%s_net%d.csv", pref, t)); A <- matrix(0, n, n); A[cbind(e$row, e$col)] <- 1
  g <- network(A, directed=directed); set.vertex.attribute(g, "x", xz$x); set.vertex.attribute(g, "z", xz$z); g })
nu <- rd("su", FALSE); nd <- rd("sd", TRUE)
show <- function(lbl, f) { cat("==", lbl, "\n"); s <- summary(f)$coefficients; print(round(s[, 1:2], 5)); cat("logLik", format(as.numeric(logLik(f))), "\n") }
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Cross(~nodematch("x")), estimate="CMLE"); show("C1 Form edges; Persist edges; Cross nodematch(x)", f)
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Change(~nodematch("x")), estimate="CMLE"); show("C2 Form edges; Persist edges; Change nodematch(x)", f)
f <- tergm(nu ~ Cross(~edges + nodematch("x") + nodecov("z")), estimate="CMLE"); show("C3 Cross edges nodematch nodecov", f)
f <- tergm(nu ~ Form(~edges + nodematch("x")) + Persist(~edges) + Change(~nodecov("z")) + Cross(~nodecov("z")), estimate="CMLE"); show("C4 Form edges nodematch; Persist edges; Change nodecov; Cross nodecov", f)
f <- tergm(nu ~ Change(~edges), estimate="CMLE"); show("C5 Change edges", f)
set.seed(1)
f <- tergm(nd ~ Form(~edges) + Persist(~edges) + Cross(~mutual), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=1))); show("C6 MCMLE directed Form edges; Persist edges; Cross mutual", f)
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Cross(~triangle), estimate="CMLE", control=control.tergm(seed=2, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=2))); show("C7 MCMLE undirected Form edges; Persist edges; Cross triangle", f)
f <- tergm(nu ~ Form(~edges) + Persist(~edges) + Change(~triangle), estimate="CMLE", control=control.tergm(seed=3, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=3))); show("C8 MCMLE undirected Form edges; Persist edges; Change triangle", f)
