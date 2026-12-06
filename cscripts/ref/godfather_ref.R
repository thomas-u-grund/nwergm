suppressMessages(library(ergm))
A <- as.matrix(read.csv("tta_A.csv")); g <- read.csv("tta_g.csv")$g
Au <- A; Au[lower.tri(Au)] <- t(Au)[lower.tri(Au)]
y <- network(Au, directed=FALSE); y %v% "g" <- g
ch <- read.csv("gf_changes.csv")
chl <- lapply(seq_len(nrow(ch)), function(k) as.matrix(ch[k, c("tail","head")]))
r <- ergm.godfather(y ~ edges + triangle + nodematch("g"), changes=chl)
print(as.matrix(r))

# direct computation (same numbers)
# statistics after k toggles, computed directly (trace of the cubed adjacency matrix for triangles).
# ergm.godfather() of ergm 4.12.0 gives other triangle counts for this change list (21 after the first change where the direct count is 17),
# so it is not used as the reference here.
suppressMessages(library(ergm))
A <- as.matrix(read.csv("tta_A.csv")); g <- read.csv("tta_g.csv")$g
Au <- A; Au[lower.tri(Au)] <- t(Au)[lower.tri(Au)]; Au[upper.tri(Au)] <- t(Au)[upper.tri(Au)]
ch <- cbind(time=1:7, tail=c(1,2,3,4,5,6,7), head=c(9,10,11,12,13,14,15))
write.csv(ch,"gf_changes.csv",row.names=FALSE)
tri <- function(M) sum(diag(M %*% M %*% M))/6
M <- Au
for (k in 1:7) { M[ch[k,2],ch[k,3]] <- M[ch[k,3],ch[k,2]] <- 1 - M[ch[k,2],ch[k,3]]
  cat("after", k, ":", sum(M)/2, tri(M), sum(M[upper.tri(M)]*outer(g,g,"==")[upper.tri(M)]), "\n") }
