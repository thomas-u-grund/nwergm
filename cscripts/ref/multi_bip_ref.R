# Reference for nwergm multi, two-mode layers: b1dspL, b2dspL, gwb1dspL, gwb2dspL (ergm.multi 0.3.0 / ergm 4.12.0)
# Fixture bu_*: three two-mode layers (la, lb, lc) with 6 nodes in the first and 9 in the second mode. In ergm.multi 0.3.0, Layer() puts
# the ties of two-mode networks on the wrong dyads of the combined network (summary(L ~ edges) is smaller than the number of ties), so the
# combined network is built by Layer() from the layers and its ties are then replaced by the ties of the layers on the dyads between the
# modes of the same layer (modes: the first K*n1 nodes are the first modes of the layers in turn, then the second modes).
# Output cscripts/ref/multi/multi_bip_ref.txt (S lines: statistics, F lines: fits).
suppressMessages(library(ergm.multi))
W <- "cscripts/ref/multi/"
n1 <- 6; n2 <- 9; K <- 3
if (!file.exists(paste0(W, "bu_edges.csv"))) {
  set.seed(20261208)
  M <- lapply(c(.35, .3, .3), function(p) matrix(rbinom(n1 * n2, 1, p), n1, n2))
  ed <- do.call(rbind, lapply(1:K, function(k) { w <- which(M[[k]] == 1, arr.ind = TRUE); data.frame(net = k, from = w[,1], to = n1 + w[,2]) }))
  write.csv(ed, paste0(W, "bu_edges.csv"), row.names = FALSE)
  write.csv(data.frame(node = 1:(n1 + n2), x = sample(1:2, n1 + n2, TRUE)), paste0(W, "bu_nodes.csv"), row.names = FALSE)
}
ed <- read.csv(paste0(W, "bu_edges.csv"))
M <- lapply(1:K, function(k) { m <- matrix(0, n1, n2); e <- ed[ed$net == k,]; m[cbind(e$from, e$to - n1)] <- 1; m })
mk <- function(m) network(m, bipartite = n1, directed = FALSE, matrix.type = "bipartite")
L <- Layer(la = mk(M[[1]]), lb = mk(M[[2]]), lc = mk(M[[3]]))
delete.edges(L, seq_len(network.edgecount(L)))
hd <- integer(0); tl <- integer(0)
for (k in 1:K) { w <- which(M[[k]] == 1, arr.ind = TRUE); hd <- c(hd, (k-1) * n1 + w[,1]); tl <- c(tl, K * n1 + (k-1) * n2 + w[,2]) }
add.edges(L, hd, tl)
stopifnot(summary(L ~ edges) == sum(sapply(M, sum)))
out <- file(paste0(W, "multi_bip_ref.txt"), "w")
num <- function(x) paste(format(as.numeric(x), digits = 10), collapse = " ")
S <- function(key, f) cat(sprintf("S\t%s\t%s\n", key, num(summary(f))), file = out)
F <- function(key, f, ...) { m <- ergm(f, ...); cat(sprintf("F\t%s\tb %s\tse %s\tll %s\n", key, num(coef(m)), num(sqrt(diag(vcov(m)))), num(logLik(m))), file = out) }
sd <- list(
 list("b1dspL(0 1 2 3, ls(la ; lb))", quote(L ~ b1dspL(0:3, Ls.path = list(~la, ~lb)))),
 list("b2dspL(0 1 2 3, ls(la ; lb))", quote(L ~ b2dspL(0:3, Ls.path = list(~la, ~lb)))),
 list("b1dspL(0 1 2 3 4, ls(la & lb))", quote(L ~ b1dspL(0:4, Ls.path = ~la & lb))),
 list("b2dspL(0 1 2 3 4, ls(la | lb ; lc))", quote(L ~ b2dspL(0:4, Ls.path = list(~la | lb, ~lc)))),
 list("b1dspL(0 1 2, ls(lc ; lc))", quote(L ~ b1dspL(0:2, Ls.path = list(~lc, ~lc)))),
 list("b1dspL(0 1 2, ls(la))", quote(L ~ b1dspL(0:2, Ls.path = ~la))),
 list("b2dspL(0 1 2 3, ls(lb & !la ; lc))", quote(L ~ b2dspL(0:3, Ls.path = list(~lb & !la, ~lc)))),
 list("gwb1dspL(0.5, ls(la ; lb))", quote(L ~ gwb1dspL(0.5, fixed = TRUE, Ls.path = list(~la, ~lb)))),
 list("gwb2dspL(0.5, ls(la ; lb))", quote(L ~ gwb2dspL(0.5, fixed = TRUE, Ls.path = list(~la, ~lb)))),
 list("gwb1dspL(1.2, ls(lb | lc ; la))", quote(L ~ gwb1dspL(1.2, fixed = TRUE, Ls.path = list(~lb | lc, ~la)))),
 list("gwb2dspL(0, ls(la ; lb))", quote(L ~ gwb2dspL(0, fixed = TRUE, Ls.path = list(~la, ~lb)))),
 list("L(edges, ls(la)) L(edges, ls(lb | lc))", quote(L ~ L(~edges, ~la) + L(~edges, ~lb | lc))),
 list("CMBL()", quote(L ~ CMBL())))
for (e in sd) S(e[[1]], eval(e[[2]]))
fits <- list(
 list("L(edges, ls(lc)) b1dspL(1, ls(la ; lb))", quote(L ~ L(~edges, ~lc) + b1dspL(1, Ls.path = list(~la, ~lb)))),
 list("L(edges, ls(la)) L(edges, ls(lb)) b2dspL(1 2, ls(la ; lb))", quote(L ~ L(~edges, ~la) + L(~edges, ~lb) + b2dspL(1:2, Ls.path = list(~la, ~lb)))),
 list("L(edges, ls(lc)) gwb1dspL(0.5, ls(la ; lb)) gwb2dspL(0.5, ls(la ; lb))", quote(L ~ L(~edges, ~lc) + gwb1dspL(0.5, fixed = TRUE, Ls.path = list(~la, ~lb)) + gwb2dspL(0.5, fixed = TRUE, Ls.path = list(~la, ~lb)))),
 list("L(edges, ls(la | lb)) b1dspL(2, ls(lc)) CMBL()", quote(L ~ L(~edges, ~la | lb) + b1dspL(2, Ls.path = ~lc) + CMBL())))
for (e in fits) F(e[[1]], eval(e[[2]]), estimate = "MPLE")
close(out); out <- file(paste0(W, "multi_bip_ref.txt"), "a")
set.seed(7)
F("MCMLE L(edges, ls(lc)) gwb2dspL(0.5, ls(la ; lb))", eval(quote(L ~ L(~edges, ~lc) + gwb2dspL(0.5, fixed = TRUE, Ls.path = list(~la, ~lb)))), control = control.ergm(MCMC.samplesize = 4000, MCMC.interval = 1000, MCMLE.maxit = 12, seed = 1))
close(out)
cat(readLines(paste0(W, "multi_bip_ref.txt")), sep = "\n")
