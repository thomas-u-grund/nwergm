suppressMessages(library(ergm))
A <- as.matrix(read.csv("tta_A.csv")); g <- read.csv("tta_g.csv")$g; n <- nrow(A)
y <- network(A, directed=TRUE); y %v% "g" <- g
s <- summary(y ~ gwodegree(0.7, fixed=TRUE, attr="g") + gwidegree(0.4, fixed=TRUE, attr="g"))
print(s)
Au <- A; Au[lower.tri(Au)] <- t(Au)[lower.tri(Au)]; yu <- network(Au, directed=FALSE); yu %v% "g" <- g
print(summary(yu ~ gwdegree(0.5, fixed=TRUE, attr="g")))
