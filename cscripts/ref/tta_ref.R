suppressMessages(library(ergm))
set.seed(31); n <- 30
A <- matrix(rbinom(n*n,1,.14),n); diag(A) <- 0
g <- sample(1:3, n, TRUE)
write.csv(A,"tta_A.csv",row.names=FALSE); write.csv(data.frame(g=g),"tta_g.csv",row.names=FALSE)
y <- network(A, directed=TRUE); y %v% "g" <- g
s <- summary(y ~ transitiveties + transitiveties(attr="g") + cyclicalties + cyclicalties(attr="g"))
print(s)
f <- ergm(y ~ edges + mutual + transitiveties(attr="g") + cyclicalties(attr="g"), control=control.ergm(seed=3, MCMC.samplesize=4000))
print(round(summary(f)$coefficients[,1:2],4))

# levels=: nodes outside levels form one class
print(summary(y ~ transitiveties(attr="g", levels=1) + transitiveties(attr="g", levels=c(1,2)) + transitiveties(attr="g", levels=3) + cyclicalties(attr="g", levels=2)))
