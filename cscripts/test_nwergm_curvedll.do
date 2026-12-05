cscript

* The core package nwcommands is found through the environment variable NWCORE (path of the core checkout).
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_ergm.do

* Log-likelihood of a curved MCMLE fit (bridge sampling in eta space). Reference: R ergm 4.12.0, cscripts/ref/curvedll_ref.R,
* y ~ edges + gwesp(0.5, fixed=FALSE) on the network cscripts/curvedll_net.csv: coef -3.751562 1.468418 0.263527, logLik -347.8171
* (R's own Monte Carlo standard error is 0.21, ours about 0.19), AIC 701.6342, BIC 715.612.
nwclear
import delimited using "cscripts/curvedll_net.csv", clear varnames(1)
nwfromedge v1 v2, name(y) undirected
forvalues sd = 1/2 {
	qui nwergm y, edges gwespfree(0.5) seed(`sd')
	assert e(curved) == 1 & e(converged) == 1
	assert abs(_b[edges] - (-3.751562)) < 4*_se[edges]
	assert abs(_b[gwesp_weight] - 1.468418) < 4*_se[gwesp_weight]
	assert abs(_b[gwesp_decay] - 0.263527) < 4*_se[gwesp_decay]
	assert !missing(e(ll)) & e(ll_se) > 0 & e(ll_se) < 0.6
	assert abs(e(ll) - (-347.8171)) < 4*sqrt(e(ll_se)^2 + 0.21^2)
	assert e(df_m) == 3
	assert abs(e(aic) - (-2*e(ll) + 6)) < 1e-9
	assert abs(e(bic) - (-2*e(ll) + 3*ln(e(N)))) < 1e-9
}
di "PASS curved MCMLE log-likelihood equals R"
* estat ic and lrtest work between a curved fit and its nested model with the decay fixed
qui nwergm y, edges gwespfree(0.5) seed(1)
qui estat ic
estimates store curved
qui nwergm y, edges gwesp(0.5) seed(1)
estimates store fixed
lrtest curved fixed
assert !missing(r(chi2))
* nologlik still skips it
qui nwergm y, edges gwespfree(0.5) seed(1) nologlik
assert missing(e(ll))
di "PASS curved MCMLE log-likelihood: estat ic, lrtest, nologlik"
