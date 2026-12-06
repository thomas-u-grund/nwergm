# Reference statistics for nwergm valued: summary() of valued ergm terms (R ergm 4.12.0) on a directed and an undirected
# network with count ties. Writes cscripts/ref/valued/{dir,und,cov,x}.csv and stats.csv (model, term, R statistic).
suppressMessages(library(ergm)); suppressMessages(library(ergm.count))
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "valued"))
set.seed(11)
n <- 7
W <- matrix(rpois(n*n, 1.3), n, n); diag(W) <- 0
U <- matrix(0, n, n); U[upper.tri(U)] <- rpois(n*(n-1)/2, 1.6); U <- U + t(U)
C <- matrix(round(runif(n*n), 3), n, n); C <- (C + t(C))/2
x <- c(1,2,3,1,2,5,4); g <- c(1,1,2,2,1,2,1)
write.csv(W, "dir.csv", row.names=FALSE); write.csv(U, "und.csv", row.names=FALSE); write.csv(C, "cov.csv", row.names=FALSE)
write.csv(data.frame(x=x, g=g), "x.csv", row.names=FALSE)
mk <- function(A, d) { nw <- as.network(A, directed=d, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); set.vertex.attribute(nw, "x", x); set.vertex.attribute(nw, "g", g); nw }
nwd <- mk(W, TRUE); nwu <- mk(U, FALSE)
Cc <- C
dterms <- list(
 c("sum", "sum"), c("sum(2)", "sum(pow=2)"), c("sum(.5)", "sum(pow=.5)"), c("nonzero", "nonzero"), c("atleast(2)", "atleast(threshold=2)"),
 c("atmost(1)", "atmost(threshold=1)"), c("greaterthan(1 2)", "greaterthan(threshold=c(1,2))"), c("smallerthan(2)", "smallerthan(threshold=2)"),
 c("equalto(2)", "equalto(value=2)"), c("ininterval(1 3 0 1)", "ininterval(lower=1,upper=3,open=c(FALSE,TRUE))"), c("cmp", "CMP"),
 c("mutual", "mutual"), c("mutual(nabsdiff)", "mutual(form='nabsdiff')"), c("mutual(product)", "mutual(form='product')"), c("mutual(geometric)", "mutual(form='geometric')"),
 c("nodeicovar", "nodeicovar"), c("nodeocovar", "nodeocovar"), c("nodeicovar(center sqrt)", "nodeicovar(transform='sqrt',center=TRUE)"), c("nodeocovar(center)", "nodeocovar(center=TRUE)"),
 c("transitiveweights", "transitiveweights"), c("transitiveweights(geomean sum geomean)", "transitiveweights('geomean','sum','geomean')"),
 c("cyclicalweights", "cyclicalweights"), c("cyclicalweights(geomean sum geomean)", "cyclicalweights('geomean','sum','geomean')"),
 c("nodecov(x)", "nodecov('x')"), c("nodeicov(x)", "nodeicov('x')"), c("nodeocov(x)", "nodeocov('x')"), c("nodecov(x nonzero)", "nodecov('x',form='nonzero')"),
 c("edgecov(cov)", "edgecov(Cc)"), c("edgecov(cov nonzero)", "edgecov(Cc,form='nonzero')"), c("absdiff(x)", "absdiff('x')"), c("absdiff(x 2 nonzero)", "absdiff('x',pow=2,form='nonzero')"),
 c("nodematch(g)", "nodematch('g')"), c("nodematch(g diff)", "nodematch('g',diff=TRUE)"), c("nodefactor(g)", "nodefactor('g')"), c("sender", "sender"), c("receiver", "receiver"),
 c("diff(x)", "diff('x')"), c("diff(x 2)", "diff('x',pow=2)"))
uterms <- list(
 c("sum", "sum"), c("nonzero", "nonzero"), c("atleast(2)", "atleast(threshold=2)"), c("nodecovar", "nodecovar"), c("nodecovar(center)", "nodecovar(center=TRUE)"),
 c("nodecovar(sqrt)", "nodecovar(transform='sqrt')"), c("nodecovar(center sqrt)", "nodecovar(center=TRUE,transform='sqrt')"),
 c("nodecov(x)", "nodecov('x')"), c("edgecov(cov)", "edgecov(Cc)"), c("absdiff(x 2)", "absdiff('x',pow=2)"), c("nodematch(g diff)", "nodematch('g',diff=TRUE)"),
 c("nodefactor(g)", "nodefactor('g')"), c("cmp", "CMP"))
out <- NULL
for (m in list(list("dir", nwd, dterms), list("und", nwu, uterms))) for (t in m[[3]]) {
  r <- summary(as.formula(paste("m[[2]] ~", t[2])), response="w")
  out <- rbind(out, data.frame(model=m[[1]], term=t[1], rname=names(r), value=as.numeric(r)))
}
write.csv(out, "stats.csv", row.names=FALSE)
