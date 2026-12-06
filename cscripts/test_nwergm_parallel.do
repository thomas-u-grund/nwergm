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

* parallel(#): the MCMC sample is drawn by # chains in separate processes (R: control.ergm(parallel = #)), each with its own burn-in.
* The estimates are those of the single-chain fit within Monte Carlo error; here the Florentine marriage network (cscripts/ref/flo.csv).
quietly import delimited using "cscripts/ref/flo.csv", clear varnames(1)
mata: st_matrix("A", st_data(., .))
nwclear
quietly nwset, mat(A) undirected name(flo) nooutput
nwergm flo, edges kstar(2) triangle seed(7) mcmcsamplesize(4000) mcmleeffectivesize(0)
matrix b1 = e(b)
nwergm flo, edges kstar(2) triangle seed(7) mcmcsamplesize(4000) mcmleeffectivesize(0) parallel(4)
assert e(converged) == 1
matrix b4 = e(b)
forvalues j = 1/3 {
	assert abs(b4[1,`j'] - b1[1,`j']) < .25
}
* R (ergm, parallel = 4, same model): see cscripts/ref/metric_fit_ref.R for the single-chain values -1.57 -0.0286 0.2275
assert abs(b4[1,1] - (-1.57)) < .3 & abs(b4[1,2] - .2275) < .1
* more chains than draws, and a simulation
nwergm flo, edges kstar(2) triangle seed(7) mcmcsamplesize(3) mcmleiterations(2) mcmleeffectivesize(0) parallel(8)
capture nwergm flo, edges parallel(300)
assert _rc == 198
di "PASS test_nwergm_parallel"
