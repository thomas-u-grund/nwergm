# Reference values for nwergm valued: undirected transitiveweights/cyclicalweights, two-mode (bipartite) networks, missing ties and offsets.
# R ergm 4.12.0 / ergm.count 4.1.3. Writes cscripts/ref/valued/y1_stats.csv (model, term, R name, R statistic; run first), y1_bip.csv (the
# n1 x n2 two-mode network), y1_xb.csv (node variables of the two-mode network) and, with the argument "fit", the networks y1_fit_<name>.csv
# (with missing ties as NA) and y1_fits_<name>.csv (name, term, coef, se) of the reference fits.
suppressMessages(library(ergm)); suppressMessages(library(ergm.count))
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "valued"))
args <- commandArgs(TRUE)
U <- as.matrix(read.csv("und.csv")); xx <- read.csv("x.csv"); x <- xx$x; g <- xx$g; colnames(U) <- NULL
nwu <- as.network(U, directed=FALSE, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); set.vertex.attribute(nwu, "x", x); set.vertex.attribute(nwu, "g", g)
set.seed(11)
n1 <- 8; n2 <- 6
B <- matrix(rpois(n1 * n2, 1.4), n1); B[sample(length(B), 10)] <- 0
write.csv(B, "y1_bip.csv", row.names=FALSE)
xb <- data.frame(x=sample(1:4, n1 + n2, replace=TRUE), g=c(sample(1:2, n1, replace=TRUE), sample(1:3, n2, replace=TRUE)))
write.csv(xb, "y1_xb.csv", row.names=FALSE)
nwb <- as.network(B, directed=FALSE, bipartite=n1, matrix.type="bipartite", ignore.eval=FALSE, names.eval="w")
set.vertex.attribute(nwb, "x", xb$x); set.vertex.attribute(nwb, "g", xb$g)
uterms <- list()
for (tp in c("min", "geomean")) for (cb in c("max", "sum")) for (af in c("min", "geomean")) {
  uterms[[length(uterms) + 1]] <- c(sprintf("transitiveweights(%s %s %s)", tp, cb, af), sprintf("transitiveweights('%s','%s','%s')", tp, cb, af))
  uterms[[length(uterms) + 1]] <- c(sprintf("cyclicalweights(%s %s %s)", tp, cb, af), sprintf("cyclicalweights('%s','%s','%s')", tp, cb, af))
}
uterms <- c(uterms, list(c("transitiveweights", "transitiveweights"), c("cyclicalweights", "cyclicalweights"),
  c("sum transitiveweights", "sum+transitiveweights"), c("sociality", "sociality"), c("sociality(nonzero)", "sociality(form='nonzero')")))
bterms <- list(
 c("sum", "sum"), c("nonzero", "nonzero"), c("atmost(0)", "atmost(0)"), c("atleast(2)", "atleast(2)"), c("equalto(0)", "equalto(0)"), c("smallerthan(2)", "smallerthan(2)"),
 c("greaterthan(1 3)", "greaterthan(c(1,3))"), c("cmp", "cmp"), c("nodecov(x)", "nodecov('x')"), c("nodecov(x nonzero)", "nodecov('x',form='nonzero')"),
 c("b1cov(x)", "b1cov('x')"), c("b2cov(x)", "b2cov('x')"), c("b1cov(x nonzero)", "b1cov('x',form='nonzero')"), c("b2cov(x nonzero)", "b2cov('x',form='nonzero')"),
 c("b1factor(g)", "b1factor('g')"), c("b2factor(g)", "b2factor('g')"), c("b1factor(g nonzero)", "b1factor('g',form='nonzero')"), c("b2factor(g nonzero)", "b2factor('g',form='nonzero')"),
 c("nodemix(g)", "nodemix('g')"), c("nodemix(g nonzero)", "nodemix('g',form='nonzero')"), c("nodefactor(g)", "nodefactor('g')"), c("nodematch(g)", "nodematch('g')"),
 c("absdiff(x)", "absdiff('x')"), c("b1sociality", "b1sociality"), c("b2sociality", "b2sociality"), c("b2sociality(nonzero)", "b2sociality(form='nonzero')"),
 c("B(edges, nonzero)", "B(~edges,'nonzero')"), c("B(kstar(2), nonzero)", "B(~kstar(2),'nonzero')"), c("B(b1degree(0 1 2), nonzero)", "B(~b1degree(0:2),'nonzero')"),
 c("B(b2degree(1 2), nonzero)", "B(~b2degree(1:2),'nonzero')"), c("B(b1star(2), nonzero)", "B(~b1star(2),'nonzero')"), c("B(b2star(3), nonzero)", "B(~b2star(3),'nonzero')"),
 c("Sum(sum nonzero, tot)", "Sum(~sum+nonzero,'tot')"), c("cdf", "cdf"))
out <- NULL
for (m in list(list("und", nwu, uterms), list("bip", nwb, bterms))) for (t in m[[3]]) {
  r <- try(summary(as.formula(paste("m[[2]] ~", t[2])), response="w"), silent=TRUE)
  if (inherits(r, "try-error")) { cat("FAILED", m[[1]], t[2], conditionMessage(attr(r, "condition")), "\n"); next }
  out <- rbind(out, data.frame(model=m[[1]], term=t[1], rname=names(r), value=as.numeric(r)))
}
write.csv(out, "y1_stats.csv", row.names=FALSE)
print(out)
if (!("fit" %in% args)) quit(save="no")
cases <- setdiff(args, "fit")   # cases to fit (default: all); each writes y1_fits_<case>.csv
# ---- reference fits: data simulated from the model, MCMLE with a large sample (one case per call: Rscript valued_y1_ref.R fit <case>) ----
set.seed(2028)
nmax <- 30
x2 <- sample(1:4, nmax, replace=TRUE)
write.csv(data.frame(x=x2, g=rep(1:2, length.out=nmax)), "y1_fit_x.csv", row.names=FALSE)
if (length(cases) == 0) cases <- c("miss", "missu", "off", "bip", "bipmiss", "tw")
fitone <- function(name, A, dir, form, ref, offcoef=NULL, bip=NULL, vattr=NULL) {
  nw2 <- if (is.null(bip)) as.network(A, directed=dir, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w") else as.network(A, directed=FALSE, bipartite=bip, matrix.type="bipartite", ignore.eval=FALSE, names.eval="w")
  for (v in names(vattr)) set.vertex.attribute(nw2, v, vattr[[v]])
  cat(name, "network: ", network.edgecount(nw2), "ties", network.naedgecount(nw2), "NA\n")
  t0 <- Sys.time()
  fit <- ergm(as.formula(paste("nw2 ~", form)), response="w", reference=ref, offset.coef=offcoef, control=control.ergm(init.method="zeros", MCMC.samplesize=5000, MCMLE.maxit=40, seed=1))   # the CD start of R breaks down with missing dyads in valued networks
  cat(name, "R time", format(Sys.time() - t0), "\n")
  print(summary(fit))
  cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  se[is.na(se)] <- 0   # offsets have no standard error in R's vcov
  write.csv(data.frame(name=name, term=names(cf), coef=as.numeric(cf), se=as.numeric(se)), paste0("y1_fits_", name, ".csv"), row.names=FALSE)
}
sim1 <- function(n, form, ref, coef, dir, vattr, bip=NULL) {
  nw <- if (is.null(bip)) network.initialize(n, directed=dir) else network.initialize(n, directed=FALSE, bipartite=bip)
  for (v in names(vattr)) set.vertex.attribute(nw, v, vattr[[v]])
  sim <- simulate(as.formula(paste("nw ~", form)), coef=coef, response="w", reference=ref, nsim=1, basis=nw, control=control.simulate.formula(MCMC.burnin=300000))
  as.matrix(sim, attrname="w")
}
if ("miss" %in% cases) {   # missing ties: directed counts, 8 percent of the dyads set to NA
  set.seed(1); n <- 24; va <- list(x=x2[1:n])
  A <- sim1(n, "sum + nonzero + mutual", ~Poisson, c(0.2, -0.3, 0.08), TRUE, va)
  na <- sample(which(row(A) != col(A)), round(0.08 * n * (n - 1))); A[na] <- NA
  write.csv(A, "y1_fit_miss.csv", row.names=FALSE)
  fitone("miss", A, TRUE, "sum + nonzero + mutual", ~Poisson, vattr=va)
}
if ("missu" %in% cases) {   # missing ties in an undirected network
  set.seed(2); n <- 22; vu <- list(x=x2[1:n])
  A <- sim1(n, "sum + nonzero + nodecov('x')", ~Poisson, c(0.3, -0.3, 0.05), FALSE, vu)
  na <- sample(which(upper.tri(A)), 20); A[na] <- NA
  A[lower.tri(A)] <- t(A)[lower.tri(A)]
  write.csv(A, "y1_fit_missu.csv", row.names=FALSE)
  fitone("missu", A, FALSE, "sum + nonzero + nodecov('x')", ~Poisson, vattr=vu)
}
if ("off" %in% cases) {   # offsets: the coefficient of nonzero held at -0.3
  set.seed(3); n <- 24; va <- list(x=x2[1:n])
  A <- sim1(n, "sum + offset(nonzero) + nodeocov('x') + mutual", ~Poisson, c(0.2, -0.3, 0.03, 0.08), TRUE, va)
  write.csv(A, "y1_fit_off.csv", row.names=FALSE)
  fitone("off", A, TRUE, "sum + offset(nonzero) + nodeocov('x') + mutual", ~Poisson, offcoef=-0.3, vattr=va)
}
nb1 <- 14; nb2 <- 12; vb <- list(x=x2[1:(nb1 + nb2)], g=rep(1:2, length.out=nb1 + nb2))
if ("bip" %in% cases) {   # two-mode network (the file holds the n1 x n2 matrix)
  set.seed(4)
  A <- sim1(nb1 + nb2, "sum + nonzero + b1cov('x') + b2cov('x') + b1factor('g')", ~Poisson, c(0.2, -0.3, 0.06, -0.04, 0.2), FALSE, vb, bip=nb1)
  write.csv(A, "y1_fit_bip.csv", row.names=FALSE)
  fitone("bip", A, FALSE, "sum + nonzero + b1cov('x') + b2cov('x') + b1factor('g')", ~Poisson, bip=nb1, vattr=vb)
}
if ("bipmiss" %in% cases) {   # two-mode network with missing ties and an offset (the file holds the n1 x n2 matrix)
  set.seed(5)
  A <- sim1(nb1 + nb2, "sum + nonzero + b1cov('x') + b2cov('x')", ~Poisson, c(0.2, -0.3, 0.06, -0.04), FALSE, vb, bip=nb1)
  Bm <- A; Bm[sample(length(Bm), 12)] <- NA
  write.csv(Bm, "y1_fit_bipmiss.csv", row.names=FALSE)
  fitone("bipmiss", Bm, FALSE, "sum + offset(nonzero) + b1cov('x') + b2cov('x')", ~Poisson, offcoef=-0.3, bip=nb1, vattr=vb)
}
if ("tw" %in% cases) {   # undirected transitiveweights
  set.seed(6); n <- 20; vu <- list(x=x2[1:n])
  A <- sim1(n, "sum + nonzero + transitiveweights", ~Poisson, c(0.2, -0.3, 0.01), FALSE, vu)
  write.csv(A, "y1_fit_tw.csv", row.names=FALSE)
  fitone("tw", A, FALSE, "sum + nonzero + transitiveweights", ~Poisson, vattr=vu)
}
