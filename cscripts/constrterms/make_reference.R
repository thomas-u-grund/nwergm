# reference values of cscripts/test_nwergm_constrterms.do (R ergm 4.12.0); run from this folder
suppressMessages(library(ergm))
rd <- function(f) { m <- as.matrix(read.csv(f)); dimnames(m) <- NULL; m }
A <- rd("A.csv"); B <- rd("B.csv")
mk <- function(M) { g <- network(M, directed=TRUE); g %v% "g" <- rep(1:2, each=15); g }
free <- matrix(0,30,30); free[1:4,] <- 1; diag(free) <- 0; freenet <- network(free, directed=TRUE)
for (m in c("triangle","twopath","mutual","ctriple")) {
  f <- as.formula(paste("g ~ edges +", m))
  g <- mk(B); print(coef(ergm(f, constraints=~blockdiag("g"), estimate="MPLE")), digits=10)
  g <- mk(A); print(coef(ergm(f, constraints=~fixallbut(freenet), estimate="MPLE")), digits=10)
}
