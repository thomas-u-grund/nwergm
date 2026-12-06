# Reference values for nwergm valued, round 3 item 2 (R ergm 4.12.0 / ergm.count 4.1.3): further covariate terms, transitiveties and the
# operators S, Symmetrize, Label, I, Passthrough, For on a directed and an undirected network with count ties (10 nodes).
# Writes cscripts/ref/valued/y4_{dir,und,x,M3}.csv and y4_stats.csv (model, term, R name, R statistic), and with the argument "fit" the
# reference fits y4_fits_<case>.csv (case, term, coef, se).
suppressMessages(library(ergm)); suppressMessages(library(ergm.count))
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), "valued"))
args <- commandArgs(TRUE)
set.seed(5); n <- 10
W <- matrix(rpois(n*n, 1.3), n, n); diag(W) <- 0
U <- matrix(0, n, n); U[upper.tri(U)] <- rpois(n*(n-1)/2, 1.5); U <- U + t(U)
x <- c(1,2,4,1,2,4,4,7,1,2); g <- c(1,1,2,2,3,3,1,2,3,1)
M3 <- matrix(c(1,2,3,4,5,6,7,8,9), 3)
write.csv(W, "y4_dir.csv", row.names=FALSE); write.csv(U, "y4_und.csv", row.names=FALSE)
write.csv(data.frame(x=x, g=g), "y4_x.csv", row.names=FALSE); write.csv(M3, "y4_M3.csv", row.names=FALSE)
mk <- function(A, d) { nw <- as.network(A, directed=d, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w"); set.vertex.attribute(nw, "x", x); set.vertex.attribute(nw, "g", g); nw }
nwd <- mk(W, TRUE); nwu <- mk(U, FALSE)
dterms <- list(
 c("absdiffcat(x)", "absdiffcat('x')"), c("absdiffcat(x base(2))", "absdiffcat('x',base=2)"), c("absdiffcat(x levels(2 3))", "absdiffcat('x',levels=c(2,3))"),
 c("absdiffcat(x nonzero)", "absdiffcat('x',form='nonzero')"), c("attrcov(g M3)", "attrcov('g',M3)"), c("attrcov(g M3 nonzero)", "attrcov('g',M3,form='nonzero')"),
 c("match(g)", "match('g')"), c("match(g diff)", "match('g',diff=TRUE)"), c("mm(g)", "mm('g')"), c("mm(g levels(2 3))", "mm('g',levels=2:3)"), c("mm(g nonzero)", "mm('g',form='nonzero')"),
 c("nodemix(g)", "nodemix('g')"), c("nodemix(g nonzero)", "nodemix('g',form='nonzero')"), c("nodemix(g levels(2 3))", "nodemix('g',levels=2:3)"),
 c("nodeifactor(g)", "nodeifactor('g')"), c("nodeofactor(g)", "nodeofactor('g')"), c("nodeifactor(g nonzero)", "nodeifactor('g',form='nonzero')"),
 c("nodeofactor(g levels(1 2))", "nodeofactor('g',levels=1:2)"), c("nodemain(x)", "nodemain('x')"), c("nodemain(x nonzero)", "nodemain('x',form='nonzero')"),
 c("nodeisqrtcovar", "nodeisqrtcovar"), c("nodeosqrtcovar", "nodeosqrtcovar"), c("transitiveties", "transitiveties"), c("transitiveties(1)", "transitiveties(1)"),
 c("transitiveties(2)", "transitiveties(2)"),
 c("Label(sum nonzero, foo)", "Label(~sum+nonzero,'foo')"), c("Label(sum nonzero, foo, prepend)", "Label(~sum+nonzero,'foo','prepend')"),
 c("Label(sum nonzero, foo, append)", "Label(~sum+nonzero,'foo','append')"), c("Label(sum, foo, replace)", "Label(~sum,'foo','replace')"),
 c("Label(nodecov(x), q)", "Label(~nodecov('x'),'q')"), c("I(sum nonzero)", "I(~sum+nonzero)"), c("Passthrough(sum nonzero)", "Passthrough(~sum+nonzero)"),
 c("Passthrough(sum, label)", "Passthrough(~sum,label=TRUE)"), c("For(atleast(i), i=1:3)", "For(i=1:3, ~atleast(i))"),
 c("For(equalto(i j), i=0:2, j=0:1)", "For(i=0:2, j=0:1, ~equalto(i,j))"),
 c("S(sum nonzero, (g==1))", "S(~sum+nonzero,~(g==1))"), c("S(nodecov(x), (x>1))", "S(~nodecov('x'),~(x>1))"), c("S(sum, (g==1)~(g==2))", "S(~sum,~(g==1)~(g==2))"),
 c("S(nodematch(g), (g!=3))", "S(~nodematch('g'),~(g!=3))"), c("S(nodemix(g), (g!=3))", "S(~nodemix('g'),~(g!=3))"), c("S(sum, g==1)", "S(~sum,~g==1)"),
 c("S(nodeifactor(g), (x>1))", "S(~nodeifactor('g'),~(x>1))"), c("S(atleast(2), (g!=1))", "S(~atleast(2),~(g!=1))"),
 c("Symmetrize(sum)", "Symmetrize(~sum)"), c("Symmetrize(sum nonzero, strong)", "Symmetrize(~sum+nonzero,'strong')"), c("Symmetrize(nonzero, upper)", "Symmetrize(~nonzero,'upper')"),
 c("Symmetrize(nodecov(x), lower)", "Symmetrize(~nodecov('x'),'lower')"), c("Symmetrize(atleast(2), strong)", "Symmetrize(~atleast(2),'strong')"),
 c("Symmetrize(sociality, weak)", "Symmetrize(~sociality,'weak')"), c("Symmetrize(nodematch(g), max)", "Symmetrize(~nodematch('g'),'max')"))
uterms <- list(
 c("absdiffcat(x)", "absdiffcat('x')"), c("absdiffcat(x base(1) nonzero)", "absdiffcat('x',base=1,form='nonzero')"), c("attrcov(g M3)", "attrcov('g',M3)"), c("match(g)", "match('g')"),
 c("mm(g)", "mm('g')"), c("mm(g levels(2 3))", "mm('g',levels=2:3)"), c("nodemix(g)", "nodemix('g')"), c("nodemix(g nonzero)", "nodemix('g',form='nonzero')"),
 c("nodemain(x)", "nodemain('x')"), c("nodesqrtcovar", "nodesqrtcovar"), c("sociality(nodes(2 3 4))", "sociality(nodes=2:4)"), c("sociality(nodes(2 3) nonzero)", "sociality(nodes=2:3,form='nonzero')"),
 c("S(sum, (g==1))", "S(~sum,~(g==1))"), c("S(sum, (g==1)~(g==2))", "S(~sum,~(g==1)~(g==2))"), c("S(nodecov(x), (x>1))", "S(~nodecov('x'),~(x>1))"),
 c("S(sociality(nodes(2 3 4)), (g!=3))", "S(~sociality(nodes=2:4),~(g!=3))"))
out <- NULL
for (m in list(list("dir", nwd, dterms), list("und", nwu, uterms))) for (t in m[[3]]) {
  r <- try(suppressWarnings(summary(as.formula(paste("m[[2]] ~", t[2])), response="w")), silent=TRUE)
  if (inherits(r, "try-error")) { cat("FAILED", m[[1]], t[2], conditionMessage(attr(r, "condition")), "\n"); next }
  out <- rbind(out, data.frame(model=m[[1]], term=t[1], rname=names(r), value=as.numeric(r)))
}
write.csv(out, "y4_stats.csv", row.names=FALSE)
print(out)
if (!("fit" %in% args)) quit(save="no")

# ---- reference fits: data simulated from the model, MCMLE with a large sample (Rscript valued_y4_ref.R fit [case ...]) ----
cases <- setdiff(args, "fit")
if (length(cases) == 0) cases <- c("f1", "f2", "f3", "f4")
set.seed(2029)
nmax <- 24
xf <- sample(1:3, nmax, replace=TRUE); gf <- rep(1:3, length.out=nmax)
write.csv(data.frame(x=xf, g=gf), "y4_fit_x.csv", row.names=FALSE)
M3f <- matrix(c(0, 0.1, -0.1, 0.05, 0.1, 0, -0.05, 0, 0.15), 3)
write.csv(M3f, "y4_fit_M3.csv", row.names=FALSE)
fitone <- function(name, A, form, ref, ...) {
  nw2 <- as.network(A, directed=TRUE, matrix.type="adjacency", ignore.eval=FALSE, names.eval="w")
  set.vertex.attribute(nw2, "x", xf); set.vertex.attribute(nw2, "g", gf)
  t0 <- Sys.time()
  fit <- ergm(as.formula(paste("nw2 ~", form)), response="w", reference=ref, control=control.ergm(init.method="zeros", MCMC.samplesize=5000, MCMLE.maxit=40, seed=1))
  cat(name, "R time", format(Sys.time() - t0), "\n"); print(summary(fit))
  cf <- coef(fit); se <- sqrt(diag(vcov(fit)))
  write.csv(data.frame(name=name, term=names(cf), coef=as.numeric(cf), se=as.numeric(se)), paste0("y4_fits_", name, ".csv"), row.names=FALSE)
}
sim1 <- function(form, ref, coef) {
  nw <- network.initialize(nmax, directed=TRUE); set.vertex.attribute(nw, "x", xf); set.vertex.attribute(nw, "g", gf)
  sim <- simulate(as.formula(paste("nw ~", form)), coef=coef, response="w", reference=ref, nsim=1, basis=nw, control=control.simulate.formula(MCMC.burnin=300000))
  as.matrix(sim, attrname="w")
}
if ("f1" %in% cases) {   # new covariate terms
  set.seed(21); form <- "sum + nonzero + nodeifactor('g') + nodeofactor('g') + absdiffcat('x') + attrcov('g', M3f)"
  A <- sim1(form, ~Poisson, c(0.2, -0.3, 0.1, -0.1, 0.1, -0.1, 0.1, -0.1, 0.5))
  write.csv(A, "y4_fit_f1.csv", row.names=FALSE); fitone("f1", A, form, ~Poisson)
}
if ("f2" %in% cases) {   # transitiveties
  set.seed(22); form <- "sum + nonzero + transitiveties(1)"
  A <- sim1(form, ~Poisson, c(0.2, -0.3, 0.03))
  write.csv(A, "y4_fit_f2.csv", row.names=FALSE); fitone("f2", A, form, ~Poisson)
}
if ("f3" %in% cases) {   # Symmetrize and S
  set.seed(23); form <- "sum + Symmetrize(~nonzero, 'strong') + S(~nodecov('x'), ~(g==1))"
  A <- sim1(form, ~Poisson, c(0.2, 0.2, 0.1))
  write.csv(A, "y4_fit_f3.csv", row.names=FALSE); fitone("f3", A, form, ~Poisson)
}
if ("f4" %in% cases) {   # Bernoulli reference: R's ~Bernoulli works in binary mode only; the equivalent valued reference is ~DiscUnif(0,1)
  set.seed(24); form <- "sum + mutual + nodeifactor('g')"
  A <- sim1(form, ~DiscUnif(0,1), c(-1.5, 0.6, 0.2, -0.2))
  write.csv(A, "y4_fit_f4.csv", row.names=FALSE); fitone("f4", A, form, ~DiscUnif(0,1))
}
