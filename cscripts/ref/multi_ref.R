# Reference for nwergm multi (ergm.multi 0.3.0 / ergm 4.12.0): fixtures and fits
.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages(library(ergm.multi))
out <- "cscripts/ref/multi"; dir.create(out, showWarnings = FALSE)
set.seed(20261206)
mk <- function(n, p, dir, tri = 0) {
  A <- matrix(rbinom(n*n, 1, p), n, n); diag(A) <- 0
  if (!dir) A[lower.tri(A)] <- t(A)[lower.tri(A)]
  # add some clustering
  for (r in seq_len(tri)) { i <- sample(n, 3); for (a in 1:2) for (b in (a+1):3) { A[i[a], i[b]] <- 1; if (!dir) A[i[b], i[a]] <- 1 else A[i[b], i[a]] <- rbinom(1,1,.5) } }
  diag(A) <- 0
  network(A, directed = dir)
}
sz <- c(12, 15, 10, 14); zz <- c(-1, -0.5, 0.5, 1)
for (dir in c(FALSE, TRUE)) {
  tag <- if (dir) "d" else "u"
  nets <- lapply(1:4, function(i) mk(sz[i], .18, dir, tri = 2))
  for (i in 1:4) { nets[[i]] %v% "x" <- sample(1:2, sz[i], TRUE); nets[[i]] %n% "z" <- zz[i] }
  # write: edges, nodes
  ed <- do.call(rbind, lapply(1:4, function(i) { m <- as.matrix(nets[[i]], "edgelist"); if (nrow(m)) data.frame(net = i, from = m[,1], to = m[,2]) }))
  nd <- do.call(rbind, lapply(1:4, function(i) data.frame(net = i, node = 1:sz[i], x = nets[[i]] %v% "x", z = zz[i])))
  write.csv(ed, sprintf("%s/%s_edges.csv", out, tag), row.names = FALSE)
  write.csv(nd, sprintf("%s/%s_nodes.csv", out, tag), row.names = FALSE)
  assign(paste0("nets_", tag), nets)
}
res <- list()
fitp <- function(nm, f, ...) { m <- ergm(f, ...); cat("##", nm, "\n"); print(round(cbind(coef(m), sqrt(diag(vcov(m)))), 5)); ll <- logLik(m); cat("ll", round(as.numeric(ll), 4), "df", attr(ll, "df"), "nobs", attr(ll, "nobs"), "\n"); invisible(m) }
sink(file.path(out, "multi_ref.txt"))
for (tag in c("u", "d")) {
  Ns <- Networks(get(paste0("nets_", tag)))
  cat("=== ", tag, "\n")
  print(summary(Ns ~ edges + triangle + nodematch("x")))
  print(summary(Ns ~ N(~edges + triangle, lm = ~z)))
  print(summary(Ns ~ N(~edges, subset = ~I(z > 0))))
  fitp(paste(tag, "mple pooled"), Ns ~ edges + nodematch("x"), estimate = "MPLE")
  fitp(paste(tag, "mple N lm"), Ns ~ N(~edges + nodematch("x"), lm = ~z), estimate = "MPLE")
  fitp(paste(tag, "mple N subset"), Ns ~ N(~edges, subset = ~I(z > 0)), estimate = "MPLE")
  fitp(paste(tag, "mple ByNetDStats"), Ns ~ ByNetDStats(~edges + nodematch("x")), estimate = "MPLE")
  set.seed(7)
  if (tag == "u") {
    fitp("u mcmle pooled", Ns ~ edges + gwesp(0.5, fixed = TRUE) + nodematch("x"), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
    fitp("u mcmle N lm", Ns ~ N(~edges + gwesp(0.5, fixed = TRUE), lm = ~z), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
  } else {
    fitp("d mcmle pooled", Ns ~ edges + mutual + gwesp(0.5, fixed = TRUE), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
    fitp("d mcmle N lm", Ns ~ N(~edges + mutual, lm = ~z), control = control.ergm(MCMC.samplesize = 5000, MCMC.interval = 1000, seed = 1))
  }
}
sink()
cat(readLines(file.path(out, "multi_ref.txt")), sep = "\n")
