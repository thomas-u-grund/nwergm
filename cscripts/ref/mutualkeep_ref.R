suppressMessages(library(ergm))
A <- as.matrix(read.csv("tta_A.csv")); g <- read.csv("tta_g.csv")$g
y <- network(A, directed=TRUE); y %v% "g" <- g
print(summary(y ~ mutual(by="g")))
print(summary(y ~ mutual(by="g", levels=c(1,3))))
print(summary(y ~ mutual(by="g", keep=c(2,3))))
print(summary(y ~ mutual(same="g", diff=TRUE, levels=2:3)))
print(summary(y ~ mutual(same="g", diff=TRUE, keep=c(1,3))))
print(summary(y ~ mutual(same="g")))
