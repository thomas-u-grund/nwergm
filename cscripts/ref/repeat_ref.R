# R ergm reference for test_nwergm_repeat.do: terms given more than once with their own arguments
# (Lazega lawyers advice network, cscripts/ref/lazega_rep.csv). MPLE, so the numbers are exact.
suppressMessages(library(ergm))
d <- read.csv("cscripts/ref/lazega_rep.csv", stringsAsFactors = FALSE)
A <- as.matrix(d[, grep("^a[0-9]+$", names(d))]); A[is.na(A)] <- 0
nw <- network(A, directed = TRUE, loops = FALSE)
for (v in c("gender", "office", "practice", "status", "age", "seniority")) set.vertex.attribute(nw, v, d[[v]])
show <- function(label, f) {
  m <- ergm(f, estimate = "MPLE")
  cat("MODEL", label, "\n")
  cb <- coef(m); for (i in seq_along(cb)) cat(sprintf("%s %.10g\n", names(cb)[i], cb[i]))
  cat(sprintf("LL %.10g\n", as.numeric(logLik(m))))
}
show("nm_diff_plain", nw ~ edges + nodematch("gender", diff = TRUE) + nodematch("office"))
show("nf_levels", nw ~ edges + nodefactor("office", levels = 1) + nodefactor("practice", levels = 2))
show("nodecov_twice", nw ~ edges + nodecov("age") + nodecov("seniority"))
show("gwesp_two", nw ~ edges + gwesp(0.3, fixed = TRUE) + gwesp(0.8, fixed = TRUE))
show("mixed", nw ~ edges + mutual + nodematch("gender", diff = TRUE) + nodematch("office") + nodecov("age") + nodecov("seniority") + nodefactor("practice") + gwesp(0.3, fixed = TRUE) + gwesp(0.8, fixed = TRUE))
