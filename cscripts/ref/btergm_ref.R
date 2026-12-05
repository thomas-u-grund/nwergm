suppressMessages({library(btergm); library(network)})
set.seed(5)
# five directed networks on 25 nodes with persistence, simulated by flipping ties
n <- 25; nets <- list(); A <- matrix(rbinom(n*n,1,.12),n); diag(A) <- 0; nets[[1]] <- A
for (t in 2:6) { P <- nets[[t-1]]; B <- P
  flip <- matrix(runif(n*n) < ifelse(P==1, .25, .04 + .15*(t(P)==1)), n); B[flip] <- 1 - B[flip]; diag(B) <- 0; nets[[t]] <- B }
for (t in 1:6) write.csv(which(nets[[t]]==1, arr.ind=TRUE), sprintf("bt_net%d.csv", t), row.names=FALSE)
cov <- rnorm(n); write.csv(data.frame(id=1:n, x=cov), "bt_x.csv", row.names=FALSE)
ns <- lapply(nets, function(a) { g <- network(a, directed=TRUE); set.vertex.attribute(g, "x", cov); g })
cat("== model 1: edges mutual memory(stability)\n")
f1 <- btergm(ns ~ edges + mutual + memory(type="stability"), R=300, verbose=FALSE)
print(round(coef(f1), 6)); print(round(btergm.se(f1)[,2],4))
cat("== model 2: + nodecov x + delrecip + triangle\n")
f2 <- btergm(ns ~ edges + mutual + nodeocov("x") + delrecip + ttriple + memory(type="autoregression"), R=300, verbose=FALSE)
print(round(coef(f2), 6)); print(round(btergm.se(f2)[,2],4))
cat("== model 3: no memory, all 6 steps\n")
f3 <- btergm(ns ~ edges + mutual + istar(2), R=300, verbose=FALSE)
print(round(coef(f3), 6)); print(round(btergm.se(f3)[,2],4))
print(round(confint(f1), 4))
n <- 20; T <- 5; nets <- list(); covs <- list()
A <- matrix(rbinom(n*n,1,.15),n); A[lower.tri(A)] <- t(A)[lower.tri(A)]; diag(A) <- 0; nets[[1]] <- A
for (t in 2:T) { P <- nets[[t-1]]; B <- P
  flip <- matrix(runif(n*n) < ifelse(P==1, .3, .05), n); flip[lower.tri(flip)] <- t(flip)[lower.tri(flip)]; B[flip] <- 1 - B[flip]; diag(B) <- 0; nets[[t]] <- B }
for (t in 1:T) { C <- matrix(rnorm(n*n),n); C <- (C+t(C))/2; diag(C) <- 0; covs[[t]] <- C }
for (t in 1:T) { write.csv(which(nets[[t]]==1, arr.ind=TRUE), sprintf("bu_net%d.csv", t), row.names=FALSE)
  write.csv(as.data.frame(covs[[t]]), sprintf("bu_cov%d.csv", t), row.names=FALSE) }
ns <- lapply(nets, function(a) network(a, directed=FALSE))
cat("== U1: edges triangle memory(loss, lag 2) edgecov(covs)\n")
f <- btergm(ns ~ edges + triangle + memory(type="loss", lag=2) + edgecov(covs), R=200, verbose=FALSE)
print(round(coef(f),6)); print(f@time.steps)
cat("== U2: edges memory(innovation) gwesp(0.5,fixed=TRUE)\n")
f <- btergm(ns ~ edges + memory(type="innovation") + gwesp(0.5, fixed=TRUE), R=200, verbose=FALSE)
print(round(coef(f),6)); print(f@time.steps)
