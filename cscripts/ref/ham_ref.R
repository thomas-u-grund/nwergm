suppressMessages(library(ergm))
set.seed(21); n <- 30
A <- matrix(rbinom(n*n,1,.15),n); A[lower.tri(A)] <- t(A)[lower.tri(A)]; diag(A) <- 0
X <- matrix(rbinom(n*n,1,.2),n); X[lower.tri(X)] <- t(X)[lower.tri(X)]; diag(X) <- 0
W <- matrix(round(runif(n*n,.5,3),2),n); W[lower.tri(W)] <- t(W)[lower.tri(W)]; diag(W) <- 0
write.csv(A,"ham_A.csv",row.names=FALSE); write.csv(X,"ham_X.csv",row.names=FALSE); write.csv(W,"ham_W.csv",row.names=FALSE)
y <- network(A,directed=FALSE); x <- network(X,directed=FALSE)
wn <- network(W>0, directed=FALSE, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); wn <- network(W, directed=FALSE, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w")
f <- ergm(y ~ edges + hamming(x, cov=wn, attrname="w"), estimate="MPLE")
print(round(coef(f),6)); print(round(summary(f)$coefficients[,2],6))
print(summary(y ~ hamming(x, cov=wn, attrname="w")))
