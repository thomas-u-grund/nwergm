# Reference for nwergm multi, layers: twostarL, espL, dspL, nspL, gwespL, gwdspL, gwnspL (ergm.multi 0.3.0 / ergm 4.12.0)
# Statistics (summary) of every call and pseudolikelihood / Monte Carlo fits on the fixtures ld_* (three directed layers, 14 nodes)
# and lu_* (undirected); output cscripts/ref/multi/multi_lsp_ref.txt (S lines: statistics, F lines: fits)
.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages(library(ergm.multi))
W <- "cscripts/ref/multi/"
mkL <- function(tag, dir) {
  ed <- read.csv(paste0(W, tag, "_edges.csv")); nd <- read.csv(paste0(W, tag, "_nodes.csv"))
  L <- lapply(1:3, function(i) { e <- ed[ed$net==i,]; network(as.matrix(e[,2:3]), directed=dir, matrix.type="edgelist", num.vertices=14) })
  names(L) <- c("la","lb","lc"); do.call(Layer, L)
}
out <- file(paste0(W, "multi_lsp_ref.txt"), "w")
num <- function(x) paste(format(as.numeric(x), digits=10), collapse=" ")
S <- function(tag, key, f, La) { s <- summary(f); cat(sprintf("S\t%s\t%s\t%s\n", tag, key, num(s)), file=out) }
F <- function(tag, key, f, La, ...) {
  m <- ergm(f, ...); ll <- logLik(m)
  cat(sprintf("F\t%s\t%s\tb %s\tse %s\tll %s\n", tag, key, num(coef(m)), num(sqrt(diag(vcov(m)))), num(ll)), file=out)
}
Ld <- mkL("ld", TRUE); Lu <- mkL("lu", FALSE)
# --- statistics: key is the Stata call
sd <- list(
 list("twostarL(ls(la ; lb) type(out))", quote(Ld ~ twostarL(list(~la,~lb), type="out"))),
 list("twostarL(ls(la ; lb&lc) type(in) nodistinct)", quote(Ld ~ twostarL(list(~la,~lb&lc), type="in", distinct=FALSE))),
 list("twostarL(ls(lb ; lc) type(path))", quote(Ld ~ twostarL(list(~lb,~lc), type="path"))),
 list("twostarL(ls(la ; la) type(out))", quote(Ld ~ twostarL(list(~la,~la), type="out"))))
for (ty in c("OTP","ITP","OSP","ISP")) {
  sd <- c(sd, list(
   list(sprintf("espL(0 1 2 3, lbase(lc) ls(la ; lb) type(%s))", ty), bquote(Ld ~ espL(0:3, type=.(ty), L.base=~lc, Ls.path=list(~la,~lb)))),
   list(sprintf("nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(%s))", ty), bquote(Ld ~ nspL(0:3, type=.(ty), L.base=~lc, Ls.path=list(~la,~lb)))),
   list(sprintf("dspL(0 1 2 3, ls(la ; lb) type(%s))", ty), bquote(Ld ~ dspL(0:3, type=.(ty), Ls.path=list(~la,~lb)))),
   list(sprintf("gwespL(0.5, lbase(lc) ls(la ; lb) type(%s))", ty), bquote(Ld ~ gwespL(0.5, fixed=TRUE, type=.(ty), L.base=~lc, Ls.path=list(~la,~lb)))),
   list(sprintf("gwnspL(0.5, lbase(lc) ls(la ; lb) type(%s))", ty), bquote(Ld ~ gwnspL(0.5, fixed=TRUE, type=.(ty), L.base=~lc, Ls.path=list(~la,~lb)))),
   list(sprintf("gwdspL(0.5, ls(la ; lb) type(%s))", ty), bquote(Ld ~ gwdspL(0.5, fixed=TRUE, type=.(ty), Ls.path=list(~la,~lb))))))
}
sd <- c(sd, list(
 list("espL(0 1 2 3, lbase(lc) ls(la ; lb) inorder)", quote(Ld ~ espL(0:3, L.base=~lc, Ls.path=list(~la,~lb), L.in_order=TRUE))),
 list("espL(0 1 2 3, lbase(lc) ls(lb ; la) inorder)", quote(Ld ~ espL(0:3, L.base=~lc, Ls.path=list(~lb,~la), L.in_order=TRUE))),
 list("nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(ITP) inorder)", quote(Ld ~ nspL(0:3, type="ITP", L.base=~lc, Ls.path=list(~la,~lb), L.in_order=TRUE))),
 list("dspL(0 1 2 3, ls(la ; lb) type(OTP) inorder)", quote(Ld ~ dspL(0:3, Ls.path=list(~la,~lb), L.in_order=TRUE))),
 list("espL(0 1 2 3, lbase(lc))", quote(Ld ~ espL(0:3, L.base=~lc))),
 list("espL(0 1 2 3, ls(la & lb))", quote(Ld ~ espL(0:3, Ls.path=~la&lb))),
 list("espL(0 1 2, lbase(la | lb) ls(lc & !la ; lb))", quote(Ld ~ espL(0:2, L.base=~la|lb, Ls.path=list(~lc&!la,~lb)))),
 list("dgwespL(0.7, lbase(lc) ls(la ; lb))", quote(Ld ~ dgwespL(0.7, fixed=TRUE, L.base=~lc, Ls.path=list(~la,~lb))))))
for (e in sd) S("ld", e[[1]], eval(e[[2]]))
su <- list(
 list("twostarL(ls(la ; lb))", quote(Lu ~ twostarL(list(~la,~lb)))),
 list("twostarL(ls(la ; lb&lc) nodistinct)", quote(Lu ~ twostarL(list(~la,~lb&lc), distinct=FALSE))),
 list("espL(0 1 2 3, lbase(lc) ls(la ; lb))", quote(Lu ~ espL(0:3, L.base=~lc, Ls.path=list(~la,~lb)))),
 list("nspL(0 1 2 3, lbase(lc) ls(la ; lb))", quote(Lu ~ nspL(0:3, L.base=~lc, Ls.path=list(~la,~lb)))),
 list("dspL(0 1 2 3, ls(la ; lb))", quote(Lu ~ dspL(0:3, Ls.path=list(~la,~lb)))),
 list("gwespL(0.5, lbase(lc) ls(la ; lb))", quote(Lu ~ gwespL(0.5, fixed=TRUE, L.base=~lc, Ls.path=list(~la,~lb)))),
 list("gwnspL(0.5, lbase(lc) ls(la ; lb))", quote(Lu ~ gwnspL(0.5, fixed=TRUE, L.base=~lc, Ls.path=list(~la,~lb)))),
 list("gwdspL(0.5, ls(la ; lb))", quote(Lu ~ gwdspL(0.5, fixed=TRUE, Ls.path=list(~la,~lb)))),
 list("espL(0 1 2, lbase(lc) ls(la & lb ; lc))", quote(Lu ~ espL(0:2, L.base=~lc, Ls.path=list(~la&lb,~lc)))),
 list("espL(0 1 2 3, ls(la))", quote(Lu ~ espL(0:3, Ls.path=~la))))
for (e in su) S("lu", e[[1]], eval(e[[2]]))
# --- fits (pseudolikelihood); the model is the same in R and in nwergm multi
fits <- list(
 list("ld", "ldA", "L(edges, ls(lc)) twostarL(ls(la ; lb) type(out))", quote(Ld ~ L(~edges, ~lc) + twostarL(list(~la,~lb), type="out"))),
 list("ld", "ldB", "L(edges, ls(la)) L(edges, ls(lb)) gwespL(0.5, lbase(lc) ls(la ; lb))", quote(Ld ~ L(~edges, ~la) + L(~edges, ~lb) + gwespL(0.5, fixed=TRUE, L.base=~lc, Ls.path=list(~la,~lb)))),
 list("ld", "ldC", "L(edges, ls(lc)) espL(1, lbase(lc) ls(la ; lb) type(OSP)) dspL(1, ls(la ; lb) type(ISP))", quote(Ld ~ L(~edges, ~lc) + espL(1, type="OSP", L.base=~lc, Ls.path=list(~la,~lb)) + dspL(1, type="ISP", Ls.path=list(~la,~lb)))),
 list("ld", "ldD", "L(edges, ls(lc)) gwnspL(0.5, lbase(lc) ls(la ; lb) type(ITP) inorder) twostarL(ls(la ; lc) type(path))", quote(Ld ~ L(~edges, ~lc) + gwnspL(0.5, fixed=TRUE, type="ITP", L.base=~lc, Ls.path=list(~la,~lb), L.in_order=TRUE) + twostarL(list(~la,~lc), type="path"))),
 list("lu", "luA", "L(edges, ls(lc)) twostarL(ls(la ; lb)) gwespL(0.5, lbase(lc) ls(la ; lb))", quote(Lu ~ L(~edges, ~lc) + twostarL(list(~la,~lb)) + gwespL(0.5, fixed=TRUE, L.base=~lc, Ls.path=list(~la,~lb)))),
 list("lu", "luB", "L(edges, ls(lc)) espL(1, lbase(lc) ls(la ; lb)) dspL(1, ls(la ; lb))", quote(Lu ~ L(~edges, ~lc) + espL(1, L.base=~lc, Ls.path=list(~la,~lb)) + dspL(1, Ls.path=list(~la,~lb)))))
for (e in fits) F(e[[1]], e[[2]], eval(e[[4]]), estimate="MPLE")
# --- MCMLE (Monte Carlo error expected)
set.seed(7)
F("ld", "ldM", eval(quote(Ld ~ L(~edges, ~lc) + twostarL(list(~la,~lb), type="out"))), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 2000, seed = 1))
close(out)
cat(readLines(paste0(W, "multi_lsp_ref.txt")), sep="\n")
