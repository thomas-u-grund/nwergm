# Reference for nwergm multi, layers (ergm.multi 0.3.0 / ergm 4.12.0): Layer(), L(), mutualL(), CMBL()
.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages(library(ergm.multi))
out <- "cscripts/ref/multi"; dir.create(out, showWarnings = FALSE)
set.seed(20261207)
n <- 14
mk <- function(p, dir, base = NULL) {
  A <- matrix(rbinom(n*n, 1, p), n, n); diag(A) <- 0
  if (!is.null(base)) { B <- base * matrix(rbinom(n*n, 1, .5), n, n); A <- pmax(A, B); diag(A) <- 0 }  # dependence between layers
  if (!dir) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  A
}
x <- sample(1:2, n, TRUE)
for (dir in c(TRUE, FALSE)) {
  tag <- if (dir) "ld" else "lu"
  A1 <- mk(.12, dir); A2 <- mk(.08, dir, A1); A3 <- mk(.1, dir, A1)
  L <- list(la = network(A1, directed = dir), lb = network(A2, directed = dir), lc = network(A3, directed = dir))
  for (i in 1:3) L[[i]] %v% "x" <- x
  ed <- do.call(rbind, lapply(1:3, function(i) { m <- as.matrix(L[[i]], "edgelist"); data.frame(net = i, from = m[,1], to = m[,2]) }))
  write.csv(ed, sprintf("%s/%s_edges.csv", out, tag), row.names = FALSE)
  write.csv(data.frame(node = 1:n, x = x), sprintf("%s/%s_nodes.csv", out, tag), row.names = FALSE)
  assign(paste0("La_", tag), do.call(Layer, L))
}
fitp <- function(nm, f, ...) { m <- ergm(f, ...); cat("##", nm, "\n"); print(round(cbind(coef(m), sqrt(diag(vcov(m)))), 5)); ll <- logLik(m); cat("ll", round(as.numeric(ll), 4), "df", attr(ll, "df"), "nobs", attr(ll, "nobs"), "\n"); invisible(m) }
sink(file.path(out, "multi_layer_ref.txt"))
La <- La_ld
cat("=== directed layers\n")
print(summary(La ~ L(~edges + mutual, ~la & !lb)))
print(summary(La ~ L(~edges, ~la | lb)))
print(summary(La ~ L(~edges + mutual)))
print(summary(La ~ L(~edges, list(~la, ~lb & lc))))
print(summary(La ~ mutualL(Ls = list(~la, ~lb))))
print(summary(La ~ CMBL()))
print(summary(La ~ CMBL(Ls = list(~la, ~lb))))
print(summary(La ~ L(~gwesp(0.5, fixed = TRUE), ~la & lb)))
fitp("ld mple L per layer", La ~ L(~edges, ~la) + L(~edges, ~lb) + L(~edges, ~lc), estimate = "MPLE")
fitp("ld mple a&b", La ~ L(~edges, ~la) + L(~edges + mutual, ~lb) + L(~edges, ~la & lb) + mutualL(Ls = list(~la, ~lb)), estimate = "MPLE")
fitp("ld mple L(.)", La ~ L(~edges + mutual), estimate = "MPLE")
fitp("ld mple CMBL", La ~ L(~edges) + CMBL(), estimate = "MPLE")
fitp("ld mple CMBL list", La ~ L(~edges) + CMBL(Ls = list(~la, ~lb&lc)), estimate = "MPLE")
set.seed(5)
fitp("ld mcmle", La ~ L(~edges, ~la) + L(~edges, ~lb) + L(~edges, ~lc) + mutualL(Ls = list(~la, ~lb)), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
fitp("ld mcmle CMBL", La ~ L(~edges + mutual) + CMBL(), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
La <- La_lu
cat("=== undirected layers\n")
print(summary(La ~ L(~edges + triangle, ~la & lb)))
print(summary(La ~ L(~edges, ~la | lb | lc)))
print(summary(La ~ CMBL()))
fitp("lu mple", La ~ L(~edges, ~la) + L(~edges, ~lb) + L(~edges + nodematch("x"), ~lc) + CMBL(), estimate = "MPLE")
fitp("lu mcmle", La ~ L(~edges, ~la) + L(~edges, ~lb) + L(~edges, ~lc) + CMBL(), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
sink()
cat(readLines(file.path(out, "multi_layer_ref.txt")), sep = "\n")
