# Reference for the tripartite terms of nwergm: tpstarcov() and tpcoloc() on two-mode networks, and the typed-swap sampler
# of `degrees + bd()` (R ergm 4.12.0 for the statistics; brute force and exact enumeration for the rest, R has no such terms).
# Part S: statistics on three random two-mode networks (12 players = first mode; 3 agencies and 4 clubs = second mode).
#   tpstarcov: sum over players of the weights W[x, y] of the pairs of partners {x, y}; for a W that is nonzero only between an agency and
#              a club it equals sum_{a,c} W[a,c] * b1twostar(a, c) of ergm, computed here with summary() of ergm 4.12.0 and by loops.
#   tpcoloc:   sum over agencies a and pairs of players {p, q} that both have a, of the number of pairs (y, z), y a partner of p, z a
#              partner of q, with the same key > 0 (key = club: pairs that share an agency and a club; key = country of the club).
#              Computed by loops and, independently, as sum_{p<q} (shared agencies of p, q) * sum_k (n_pk n_qk).
# Part E: exact maximum likelihood by enumeration. Eight players each with exactly one agency (of 2) and one club (of 3; countries 1 1 2); the sample space of
#   `constraints(degrees + bd(...))` is the set of networks with the observed degree sequence (39,200). Model fitted: tpstarcov + tpcoloc(club); tpcoloc(country) is checked at the fitted values.
#   The statistics of 300 random members of the space are checked against ergm (b1twostar) before the enumeration is trusted.
# Output cscripts/ref/tripartite/tripartite_ref.txt (S lines: statistics; E lines: exact MLE and expected statistics).
suppressMessages(library(ergm))
W <- "cscripts/ref/tripartite/"
dir.create(W, showWarnings = FALSE)
n1 <- 12; nA <- 3; nC <- 4; n <- n1 + nA + nC
agn <- n1 + 1:nA; clb <- n1 + nA + 1:nC
cty <- c(1, 1, 2, 2)
key_club <- c(rep(0, n1), rep(-1, nA), 1:nC)
key_cty <- c(rep(0, n1), rep(-1, nA), cty)
Wm <- matrix(0, n, n)
Wm[agn, clb] <- matrix(c(0.5, 1, 2, 1.5, 3, 0, 1, 2.5, 1, 1, 4, 0.2), nA, nC, byrow = TRUE)
Wm <- Wm + t(Wm)
if (!file.exists(paste0(W, "tp_edges.csv"))) {
  set.seed(20261209)
  ed <- do.call(rbind, lapply(1:3, function(k) {
    m <- matrix(rbinom(n1 * (nA + nC), 1, c(.35, .5, .25)[k]), n1, nA + nC)
    w <- which(m == 1, arr.ind = TRUE); data.frame(net = k, from = w[, 1], to = n1 + w[, 2])
  }))
  write.csv(ed, paste0(W, "tp_edges.csv"), row.names = FALSE)
  w <- which(Wm != 0 & upper.tri(Wm), arr.ind = TRUE)
  write.csv(data.frame(from = w[, 1], to = w[, 2], w = Wm[w]), paste0(W, "tp_w.csv"), row.names = FALSE)
  write.csv(data.frame(node = 1:n, kclub = key_club, kcty = key_cty, cls = c(rep(0, n1), rep(1, nA + nC))), paste0(W, "tp_nodes.csv"), row.names = FALSE)
}
ed <- read.csv(paste0(W, "tp_edges.csv"))
out <- file(paste0(W, "tripartite_ref.txt"), "w")
num <- function(x) paste(format(as.numeric(x), digits = 12), collapse = " ")

tpstar_loop <- function(A, Wm) { s <- 0; for (p in 1:n1) { nb <- which(A[p, ] == 1) + n1; if (length(nb) > 1) for (i in 1:(length(nb) - 1)) for (j in (i + 1):length(nb)) s <- s + Wm[nb[i], nb[j]] }; s }
tpcoloc_loop <- function(A, key) {
  s <- 0
  for (a in which(key == -1)) { ps <- which(A[, a - n1] == 1)
    if (length(ps) > 1) for (i in 1:(length(ps) - 1)) for (j in (i + 1):length(ps)) { p <- ps[i]; q <- ps[j]
      for (y in which(A[p, ] == 1) + n1) for (z in which(A[q, ] == 1) + n1) if (key[y] > 0 && key[y] == key[z]) s <- s + 1 } }
  s
}
tpcoloc_mat <- function(A, key) {
  ag <- A[, key[(n1 + 1):n] == -1, drop = FALSE]
  K <- max(key); N <- sapply(1:K, function(k) rowSums(A[, key[(n1 + 1):n] == k, drop = FALSE]))
  Sh <- ag %*% t(ag); Cm <- N %*% t(N)
  sum((Sh * Cm)[upper.tri(Sh)])
}
tpstar_ergm <- function(A) {
  net <- network(A, bipartite = n1, directed = FALSE, matrix.type = "bipartite")
  set.vertex.attribute(net, "pl", rep(1, n))
  set.vertex.attribute(net, "m2", c(rep(1, n1), 1:nA, nA + 1:nC))
  sm <- summary(net ~ b1twostar("pl", "m2", levels2 = NULL))
  s <- 0
  for (nm in names(sm)) { lv <- as.integer(strsplit(sub("^b1twostar\\.pl\\.1\\.m2\\.", "", nm), "\\.")[[1]]); s <- s + sm[[nm]] * Wm[n1 + lv[1], n1 + lv[2]] }
  s
}
for (k in 1:3) {
  A <- matrix(0, n1, nA + nC); e <- ed[ed$net == k, ]; A[cbind(e$from, e$to - n1)] <- 1
  v <- c(tpstar_ergm(A), tpstar_loop(A, Wm), tpcoloc_loop(A, key_club), tpcoloc_mat(A, key_club), tpcoloc_loop(A, key_cty), tpcoloc_mat(A, key_cty))
  stopifnot(abs(v[1] - v[2]) < 1e-9, v[3] == v[4], v[5] == v[6])
  cat(sprintf("S\t%d\t%s\n", k, num(c(v[1], v[3], v[5]))), file = out)
}

# ---- Part E: exact MLE by enumeration
# The constraint degrees (+ bd) fixes the degree of EVERY node (R: the degrees constraint), so the sample space is the set of networks with the
# observed degree sequence: 8 players, 2 agencies (4 players each), 3 clubs (3, 3 and 2 players; countries 1 1 2): 70 x 560 = 39,200 networks.
p6 <- 8; a2 <- 2; c3 <- 3; ctyE <- c(1, 1, 2)
WE <- matrix(c(1, 2, 0.5, 3, 0.5, 1), a2, c3, byrow = TRUE)
agc <- t(combn(p6, 4)); agm <- matrix(2, nrow(agc), p6); for (r in 1:nrow(agc)) agm[r, agc[r, ]] <- 1
base <- c(1, 1, 1, 2, 2, 2, 3, 3)
perms <- function(v) { if (length(v) <= 1) return(list(v)); out <- list(); for (x in unique(v)) { i <- match(x, v); for (q in perms(v[-i])) out[[length(out) + 1]] <- c(x, q) }; out }
clm <- do.call(rbind, perms(base))
stopifnot(nrow(clm) == 560)
ix <- expand.grid(i = 1:nrow(agm), j = 1:nrow(clm))
ag <- agm[ix$i, ]; cl <- clm[ix$j, ]
idx <- ag   # (row count only)
stat <- function(ag, cl) {
  star <- rowSums(matrix(WE[cbind(as.vector(ag), as.vector(cl))], nrow(ag)))
  cc <- 0; cy <- 0
  for (i in 1:(p6 - 1)) for (j in (i + 1):p6) { sa <- ag[, i] == ag[, j]; cc <- cc + (sa & cl[, i] == cl[, j]); cy <- cy + (sa & ctyE[cl[, i]] == ctyE[cl[, j]]) }
  cbind(star, cy, cc)
}
Sx <- stat(ag, cl)
# check 300 random members against ergm (b1twostar for tpstarcov) and the loop for tpcoloc
set.seed(3)
nE <- p6 + a2 + c3
keyE_cty <- c(rep(0, p6), rep(-1, a2), ctyE); keyE_club <- c(rep(0, p6), rep(-1, a2), 1:c3)
chk <- sample(nrow(idx), 300)
for (r in chk) {
  A <- matrix(0, p6, a2 + c3); for (i in 1:p6) { A[i, ag[r, i]] <- 1; A[i, a2 + cl[r, i]] <- 1 }
  net <- network(A, bipartite = p6, directed = FALSE, matrix.type = "bipartite")
  set.vertex.attribute(net, "pl", rep(1, nE)); set.vertex.attribute(net, "m2", c(rep(1, p6), 1:a2, a2 + 1:c3))
  sm <- summary(net ~ b1twostar("pl", "m2", levels2 = NULL)); s <- 0
  for (nm in names(sm)) { lv <- as.integer(strsplit(sub("^b1twostar\\.pl\\.1\\.m2\\.", "", nm), "\\.")[[1]]); if (lv[1] <= a2 && lv[2] > a2) s <- s + sm[[nm]] * WE[lv[1], lv[2] - a2] }
  n1s <- p6
  loopc <- function(key) { t <- 0; for (a in which(key == -1)) { ps <- which(A[, a - p6] == 1); if (length(ps) > 1) for (i in 1:(length(ps) - 1)) for (j in (i + 1):length(ps)) for (y in which(A[ps[i], ] == 1) + p6) for (z in which(A[ps[j], ] == 1) + p6) if (key[y] > 0 && key[y] == key[z]) t <- t + 1 }; t }
  stopifnot(abs(s - Sx[r, 1]) < 1e-9, loopc(keyE_cty) == Sx[r, 2], loopc(keyE_club) == Sx[r, 3])
}
Sx_all <- Sx
set.seed(11)
cols2 <- c(1, 3)     # the fitted model has tpstarcov and tpcoloc(club); tpcoloc(country) takes the value 6 or 8 only (an extreme point), so it is not fitted
mu0 <- colMeans(Sx)[cols2]; sd0 <- apply(Sx, 2, sd)[cols2]
S2 <- Sx[, cols2]
lse <- function(eta) { m <- max(eta); m + log(sum(exp(eta - m))) }
mle <- function(sobs) {   # Newton with step halving on the log-likelihood
  th <- rep(0, 2); ll <- function(t) sum(sobs * t) - lse(as.vector(S2 %*% t))
  for (it in 1:200) {
    eta <- as.vector(S2 %*% th); w <- exp(eta - max(eta)); w <- w / sum(w)
    mu <- colSums(w * S2); V <- crossprod(S2 * w, S2) - tcrossprod(mu)
    step <- tryCatch(solve(V, sobs - mu), error = function(e) rep(NA, 2)); if (anyNA(step)) return(NULL)
    h <- 1; while (ll(th + h * step) < ll(th) - 1e-12 && h > 1e-6) h <- h / 2
    th <- th + h * step; if (max(abs(th)) > 8) return(NULL)
    if (max(abs(h * step)) < 1e-12) return(th)
  }
  NULL
}
# an observed network with a clearly nonzero, finite MLE (|theta| between 0.4 and 2)
cand <- sample(nrow(Sx))
for (obs in cand) { th <- mle(Sx[obs, cols2]); if (!is.null(th) && max(abs(th)) > 0.3 && max(abs(th)) < 2) break }
write.csv(data.frame(player = 1:p6, agency = ag[obs, ], club = cl[obs, ]), paste0(W, "tpE_obs.csv"), row.names = FALSE)
eta <- as.vector(S2 %*% th); w <- exp(eta - max(eta)); w <- w / sum(w); V2 <- crossprod(S2 * w, S2) - tcrossprod(colSums(w * S2))
mu <- colSums(w * Sx); V <- crossprod(Sx * w, Sx) - tcrossprod(mu)   # moments of all three statistics under theta (country coefficient 0)
cat(sprintf("E\tobs\t%s\n", num(Sx[obs, ])), file = out)
cat(sprintf("E\ttheta\t%s\n", num(th)), file = out)
cat(sprintf("E\tse\t%s\n", num(sqrt(diag(solve(V2))))), file = out)
cat(sprintf("E\texpected\t%s\n", num(mu)), file = out)
cat(sprintf("E\tsd\t%s\n", num(sqrt(diag(V)))), file = out)
cat(sprintf("E\tuniform_mean\t%s\n", num(colMeans(Sx))), file = out)
cat(sprintf("E\tuniform_sd\t%s\n", num(apply(Sx, 2, sd))), file = out)
close(out)
cat(readLines(paste0(W, "tripartite_ref.txt")), sep = "\n")
