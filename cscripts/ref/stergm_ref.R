# fixture and reference results for nwergm stergm against R tergm (CMLE); run in cscripts/ref/stergm/
.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages({library(tergm); library(network)})
set.seed(11)
n <- 25; Tn <- 5
x <- sample(1:2, n, TRUE); z <- round(rnorm(n), 3)
write.csv(data.frame(id=1:n, x=x, z=z), "st_x.csv", row.names=FALSE)
mk <- function(directed) {
  nets <- list(); A <- matrix(rbinom(n*n,1,.12),n); diag(A) <- 0
  if (!directed) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  nets[[1]] <- A
  for (t in 2:Tn) { P <- nets[[t-1]]; B <- P
    flip <- matrix(runif(n*n) < ifelse(P==1, .25, .05 + .2*(outer(x,x,"==")*1) * .5), n)
    if (!directed) flip[lower.tri(flip)] <- t(flip)[lower.tri(flip)]
    B[flip] <- 1 - B[flip]; diag(B) <- 0; nets[[t]] <- B }
  nets }
U <- mk(FALSE); D <- mk(TRUE)
for (t in 1:Tn) { write.csv(which(U[[t]]==1, arr.ind=TRUE), sprintf("su_net%d.csv", t), row.names=FALSE)
                  write.csv(which(D[[t]]==1, arr.ind=TRUE), sprintf("sd_net%d.csv", t), row.names=FALSE) }
mkn <- function(L, directed) lapply(L, function(a) { g <- network(a, directed=directed); set.vertex.attribute(g, "x", x); set.vertex.attribute(g, "z", z); g })
nu <- mkn(U, FALSE); nd <- mkn(D, TRUE)
show <- function(lbl, f) { cat("==", lbl, "\n"); s <- summary(f)$coefficients; print(round(s[, 1:2], 5)) }
f <- tergm(nu ~ Form(~edges) + Diss(~edges), estimate="CMLE"); show("U1 Form edges, Diss edges", f)
f <- tergm(nu ~ Form(~edges + nodematch("x") + nodecov("z")) + Persist(~edges + nodematch("x")), estimate="CMLE"); show("U2 Form edges nodematch nodecov; Persist edges nodematch", f)
f <- tergm(nd ~ Form(~edges + mutual + nodeocov("z")) + Diss(~edges + mutual), estimate="CMLE"); show("D1 directed Form edges mutual nodeocov; Diss edges mutual", f)
set.seed(1)
f <- tergm(nu ~ Form(~edges + triangle) + Persist(~edges), estimate="CMLE", control=control.tergm(seed=1, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=1))); show("U3 MCMLE Form edges triangle; Persist edges", f)
f <- tergm(nu ~ Form(~edges + gwesp(0.5, fixed=TRUE)) + Persist(~edges + triangle), estimate="CMLE", control=control.tergm(seed=2, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=2))); show("U4 MCMLE Form edges gwesp(.5); Persist edges triangle", f)
f <- tergm(nd ~ Form(~edges + mutual + gwesp(0.5, fixed=TRUE)) + Persist(~edges + mutual), estimate="CMLE", control=control.tergm(seed=3, CMLE.ergm=control.ergm(MCMC.samplesize=20000, MCMC.interval=2000, seed=3))); show("D2 MCMLE directed Form edges mutual gwesp; Persist edges mutual", f)
# dyadic covariate (the same in every transition)
set.seed(21); Cm <- matrix(rnorm(n*n), n); Cm <- (Cm + t(Cm))/2; diag(Cm) <- 0
write.csv(as.data.frame(Cm), "st_cov.csv", row.names=FALSE)
f <- tergm(nu ~ Form(~edges + edgecov(Cm)) + Persist(~edges + edgecov(Cm)), estimate="CMLE"); show("U5 Form edges edgecov; Persist edges edgecov", f)
