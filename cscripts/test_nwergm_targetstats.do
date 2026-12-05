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

* targetstats(): fit the model to given statistics (R ergm 4.12.0: ergm(y ~ edges + gwesp(0.5, fixed=TRUE), target.stats = c(148.72, 208.789))).
* Reference, same network (cscripts/curvedll_net.csv): observed statistics 143 and 186.4186;
* R targets fit: edges -4.172791 (se .3709), gwesp.fixed.0.5 1.450545 (se .2192); without targets: -3.3717 and .9803.
nwclear
import delimited using "cscripts/curvedll_net.csv", clear varnames(1)
nwfromedge v1 v2, name(y) undirected
local mc mcmcsamplesize(2000) mcmleiterations(20) seed(1)

* targets equal to the observed statistics give the ordinary fit
quietly nwergm y, edges gwesp(0.5) `mc'
matrix B0 = e(b)
quietly nwergm y, edges gwesp(0.5) targetstats(143 186.4186) `mc'
matrix B1 = e(b)
assert abs(B1[1,1] - B0[1,1]) < 0.15
assert abs(B1[1,2] - B0[1,2]) < 0.1

quietly nwergm y, edges gwesp(0.5) targetstats(148.72 208.789) `mc'
assert e(targetstats) == "148.72 208.789"
matrix B = e(b)
di "targets fit: " B[1,1] " " B[1,2]
assert abs(B[1,1] - (-4.172791)) < 0.3
assert abs(B[1,2] - 1.450545) < 0.15
* the simulated statistics at the estimate reproduce the targets
* (R: simulated means at its fit are 145.7 and 203.8: the model is steep around the targets, so a fit within one standard error still moves the means)
quietly nwergm simulate, nsim(300) output(stats) seed(2) burnin(20000) interval(2000)
matrix S = r(stats)
mata: st_numscalar("m1", mean(st_matrix("S")[,1])); st_numscalar("m2", mean(st_matrix("S")[,2]))
di "simulated means: " m1 " " m2
assert abs(m1 - 148.72) < 9
assert abs(m2 - 208.789) < 20
assert m2 > 190

* errors
capture nwergm y, edges gwesp(0.5) targetstats(148.72)
assert _rc == 198
capture nwergm y, edges gwesp(0.5) targetstats(148.72 x)
assert _rc == 198
capture nwergm y, edges gwesp(0.5) targetstats(148.72 208.789) method(mple)
assert _rc == 198
di "test_nwergm_targetstats PASSED"
