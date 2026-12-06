# exact ML for a sample of 20 random directed 4-node networks with edges + mutual (computed by full enumeration, as ergmito does)
suppressMessages(library(ergm))
set.seed(5); nets <- list(); n <- 4
for (k in 1:20) { M <- matrix(rbinom(n*n,1,0.35),n,n); diag(M) <- 0; nets[[k]] <- M }
for (k in 1:20) write.csv(nets[[k]], sprintf("cscripts/ref/ergmito/ito_%d.csv", k), row.names=FALSE)
d <- which(row(nets[[1]]) != col(nets[[1]]), arr.ind=TRUE)
stat <- function(M) c(sum(M), sum(M*t(M))/2)
allM <- lapply(0:(2^12-1), function(z){M<-matrix(0,n,n); M[d] <- bitwAnd(z, 2^(0:11))>0; M})
S <- t(sapply(allM, stat)); O <- t(sapply(nets, stat))
ll <- function(th) sum(O %*% th) - 20*log(sum(exp(S %*% th)))
o <- optim(c(0,0), function(th) -ll(th), method="BFGS", hessian=TRUE, control=list(reltol=1e-14))
print(o$par); print(sqrt(diag(solve(o$hessian)))); print(-o$value)
