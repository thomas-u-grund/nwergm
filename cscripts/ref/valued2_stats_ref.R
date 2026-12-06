# Reference statistics for the operator terms of nwergm valued (R ergm 4.12.0 / ergm.count 4.1.3): B, Sum, Prod, Exp, Log, cdf, on the
# directed and undirected networks of valued_stats_ref.R. Writes cscripts/ref/valued/stats2.csv (model, term, R name, R statistic).
suppressMessages(library(ergm)); suppressMessages(library(ergm.count))
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "valued"))
W <- as.matrix(read.csv("dir.csv")); U <- as.matrix(read.csv("und.csv")); xx <- read.csv("x.csv"); x <- xx$x; g <- xx$g
Cc <- as.matrix(read.csv("cov.csv")); colnames(W) <- colnames(U) <- NULL
mk <- function(A, d) { nw <- as.network(A, directed=d, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); set.vertex.attribute(nw, "x", x); set.vertex.attribute(nw, "g", g); nw }
nwd <- mk(W, TRUE); nwu <- mk(U, FALSE)
dterms <- list(
 c("B(edges, nonzero)", "B(~edges,'nonzero')"), c("B(edges)", "B(~edges)"), c("B(mutual, nonzero)", "B(~mutual,'nonzero')"),
 c("B(ttriple, nonzero)", "B(~ttriple,'nonzero')"), c("B(ctriple, nonzero)", "B(~ctriple,'nonzero')"), c("B(twopath, nonzero)", "B(~twopath,'nonzero')"),
 c("B(istar(2), nonzero)", "B(~istar(2),'nonzero')"), c("B(ostar(2), nonzero)", "B(~ostar(2),'nonzero')"), c("B(istar(3), nonzero)", "B(~istar(3),'nonzero')"),
 c("B(idegree(0 1 2), nonzero)", "B(~idegree(0:2),'nonzero')"), c("B(odegree(1 2), nonzero)", "B(~odegree(1:2),'nonzero')"), c("B(isolates, nonzero)", "B(~isolates,'nonzero')"),
 c("B(nodematch(g), nonzero)", "B(~nodematch('g'),'nonzero')"), c("B(nodecov(x))", "B(~nodecov('x'))"), c("B(nodeicov(x))", "B(~nodeicov('x'))"), c("B(nodeocov(x), nonzero)", "B(~nodeocov('x'),'nonzero')"),
 c("B(absdiff(x))", "B(~absdiff('x'))"), c("B(nodefactor(g), nonzero)", "B(~nodefactor('g'),'nonzero')"), c("B(sender, nonzero)", "B(~sender,'nonzero')"),
 c("B(edges nodematch(g), nonzero)", "B(~edges+nodematch('g'),'nonzero')"),
 c("Sum(sum nonzero, tot)", "Sum(~sum+nonzero,'tot')"), c("Sum(sum nonzero, tot, sum)", "Sum('sum'~sum+nonzero,'tot')"), c("Sum(sum nonzero, tot, mean)", "Sum('mean'~sum+nonzero,'tot')"),
 c("Sum(sum nonzero, w, 2 3)", "Sum(c(2,3)~sum+nonzero,'w')"), c("Sum(sum | nonzero, tot)", "Sum(list(~sum,~nonzero),'tot')"),
 c("Sum(atleast(1) atleast(2) atleast(3), a b c)", "Sum(~atleast(1)+atleast(2)+atleast(3),c('a','b','c'))"),
 c("Exp(sum)", "Exp(~sum)"), c("Exp(nonzero mutual)", "Exp(~nonzero+mutual)"), c("Log(sum nonzero)", "Log(~sum+nonzero)"), c("Log(atleast(7))", "Log(~atleast(7))"),
 c("Log(atleast(7), -5)", "Log(~atleast(7),-5)"), c("Prod(sum nonzero, p)", "Prod(~sum+nonzero,'p')"), c("Prod(sum nonzero, p, prod)", "Prod('prod'~sum+nonzero,'p')"),
 c("Prod(sum nonzero, p, geomean)", "Prod('geomean'~sum+nonzero,'p')"), c("Exp(Sum(Log(sum nonzero), s, sum))", "Exp(~Sum('sum'~Log(~sum+nonzero),'s'))"),
 c("Sum(Exp(sum) nonzero, mix, sum)", "Sum('sum'~Exp(~sum)+nonzero,'mix')"),
 c("cdf", "cdf"), c("cdf(0 6 2)", "cdf(0,6,2)"))
uterms <- list(
 c("B(edges, nonzero)", "B(~edges,'nonzero')"), c("B(triangle, nonzero)", "B(~triangle,'nonzero')"), c("B(twopath, nonzero)", "B(~twopath,'nonzero')"),
 c("B(kstar(2), nonzero)", "B(~kstar(2),'nonzero')"), c("B(kstar(3), nonzero)", "B(~kstar(3),'nonzero')"), c("B(degree(0 1 2 3), nonzero)", "B(~degree(0:3),'nonzero')"),
 c("B(isolates, nonzero)", "B(~isolates,'nonzero')"), c("B(concurrent, nonzero)", "B(~concurrent,'nonzero')"), c("B(nodematch(g diff), nonzero)", "B(~nodematch('g',diff=TRUE),'nonzero')"),
 c("B(nodecov(x))", "B(~nodecov('x'))"), c("B(edgecov(cov), nonzero)", "B(~edgecov(Cc),'nonzero')"),
 c("Sum(sum nonzero, tot)", "Sum(~sum+nonzero,'tot')"), c("Exp(nodecovar)", "Exp(~nodecovar)"), c("Log(sum)", "Log(~sum)"), c("cdf", "cdf"))
out <- NULL
for (m in list(list("dir", nwd, dterms), list("und", nwu, uterms))) for (t in m[[3]]) {
  r <- try(summary(as.formula(paste("m[[2]] ~", t[2])), response="w"), silent=TRUE)
  if (inherits(r, "try-error")) { cat("FAILED", m[[1]], t[2], conditionMessage(attr(r, "condition")), "\n"); next }
  out <- rbind(out, data.frame(model=m[[1]], term=t[1], rname=names(r), value=as.numeric(r)))
}
write.csv(out, "stats2.csv", row.names=FALSE)
print(out)
