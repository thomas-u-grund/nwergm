.libPaths(c("/private/tmp/claude-501/-Users-tgrund-FILES-NEW-SOFTWARE-nwcommands/adf7c246-3890-4721-b70b-15df7dbad5c9/scratchpad/rlib", .libPaths()))
suppressMessages({library(ergm); library(trust)})
set.seed(3)
data(florentine); y <- flomarriage
m <- ergm_model(y ~ edges + kstar(2) + triangle)
D <- as.matrix(simulate(y ~ edges + kstar(2) + triangle, coef=c(-1.8,0.05,0.1), nsim=400, output="stats", control=control.simulate.formula(MCMC.burnin=2000, MCMC.interval=500)))
D <- sweep(D, 2, summary(y ~ edges + kstar(2) + triangle), "-")
write.csv(D, "cscripts/ref/metric_D.csv", row.names=FALSE)
ns <- asNamespace("ergm"); for (n in c("compress_rows","as.logwmatrix","log_sum_exp","lrowweights","lrowweights<-")) assign(n, getFromNamespace(n, "statnet.common"))
xsim <- compress_rows(as.logwmatrix(D)); lrowweights(xsim) <- -log_sum_exp(lrowweights(xsim))
etamap <- m$etamap; eta0 <- rep(0,3)
res <- list()
for (met in c("logtaylor","Median.Likelihood","EF.Likelihood","naive")) {
  fn <- switch(met, logtaylor=ns$llik.fun.logtaylor, Median.Likelihood=ns$llik.fun.median, EF.Likelihood=ns$llik.fun.EF, naive=ns$llik.fun.IS)
  for (damp in c(FALSE, TRUE)) {
    if (damp && met != "logtaylor") next
    obj <- function(theta, ...) {
      value <- fn(theta, xsim=xsim, xsim.obs=NULL, varweight=0.5, dampening=damp, dampening.min.ess=20, dampening.level=0.1, eta0=eta0, etamap=etamap)
      grad <- ns$llik.grad.IS(theta, xsim=xsim, xsim.obs=NULL, eta0=eta0, etamap=etamap)
      hess <- ns$llik.hessian.IS(theta, xsim=xsim, xsim.obs=NULL, eta0=eta0, etamap=etamap)
      list(value=value, gradient=as.vector(grad), hessian=hess)
    }
    L <- try(trust(obj, parinit=rep(0,3), rinit=1, rmax=100, parscale=rep(1,3), minimize=FALSE), silent=TRUE)
    if (!inherits(L,"try-error")) { cat(met, damp, sprintf("%.6f", L$argument), "value", L$value, "\n"); res[[paste(met,damp)]] <- c(met=NA, L$argument) }
  }
}
