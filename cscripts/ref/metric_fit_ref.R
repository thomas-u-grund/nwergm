.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages(library(ergm)); data(florentine)
write.csv(as.matrix(flomarriage), "cscripts/ref/flo.csv", row.names=FALSE)
for (met in c("lognormal","logtaylor","Median.Likelihood","EF.Likelihood","naive")) {
  cs <- sapply(1:3, function(s) coef(ergm(flomarriage ~ edges + kstar(2) + triangle, control=control.ergm(seed=s, MCMLE.metric=met, MCMLE.effectiveSize=NULL, MCMC.samplesize=4000, MCMC.interval=1024, MCMLE.maxit=40))))
  cat(met, rowMeans(cs), "\n")
}
