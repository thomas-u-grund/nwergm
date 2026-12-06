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

* MCMLE.metric: the step maximising the approximate log-likelihood of a sample of statistics (minus the observed ones); sample made in R from
* the Florentine marriage network (edges + kstar(2) + triangle, cscripts/ref/metric_ref.R); R's trust() results for the metrics:
*   logtaylor, logtaylor with dampening, EF.Likelihood and naive: (0.271797, -0.079928, 0.116756); Median.Likelihood: (0.183639, -0.058246, 0.124783)
quietly import delimited using "cscripts/ref/metric_D.csv", clear varnames(1)
mata: D = st_data(., .)
mata: st_matrix("e2", ergm_metric_step(D, 2, 0, 20, 0.1))
mata: st_matrix("e2d", ergm_metric_step(D, 2, 1, 20, 0.1))
mata: st_matrix("e4", ergm_metric_step(D, 4, 0, 20, 0.1))
mata: st_matrix("e5", ergm_metric_step(D, 5, 0, 20, 0.1))
mata: st_matrix("e3", ergm_metric_step(D, 3, 0, 20, 0.1))
matrix R = (0.271797, -0.079928, 0.116756)
foreach m in e2 e2d e4 e5 {
	forvalues j = 1/3 {
		assert abs(`m'[1,`j'] - R[1,`j']) < 2e-4
	}
}
matrix R3 = (0.183639, -0.058246, 0.124783)
forvalues j = 1/3 {
	assert abs(e3[1,`j'] - R3[1,`j']) < 2e-4
}
* fits with each metric: the same model as R (cscripts/ref/metric_fit_ref.R: means over 3 seeds; lognormal -1.570 -0.0286 0.2275, logtaylor/EF/naive
* -1.568 -0.0290 0.2264, Median.Likelihood -1.623 -0.0188 0.2459)
quietly import delimited using "cscripts/ref/flo.csv", clear varnames(1)
mata: st_matrix("A", st_data(., .))
nwclear
quietly nwset, mat(A) undirected name(flo) nooutput
foreach met in lognormal logtaylor median.likelihood ef.likelihood naive {
	nwergm flo, edges kstar(2) triangle seed(7) mcmcsamplesize(4000) mcmleeffectivesize(0) mcmlemetric(`met')
	assert e(converged) == 1
	assert abs(_b[edges] - (-1.57)) < .25 & abs(_b[triangle] - .227) < .08
	di "PASS metric `met': " _b[edges] " " _b[triangle]
}
nwergm flo, edges kstar(2) triangle seed(7) mcmcsamplesize(4000) mcmleeffectivesize(0) mcmlemetric(logtaylor) mcmledampening mcmledampminess(30) mcmledamplevel(.2)
assert e(converged) == 1
capture nwergm flo, edges kstar(2) triangle mcmlemetric(nosuch)
assert _rc == 198
capture nwergm flo, edges gwesp(.5, fixed) mcmlemetric(logtaylor)
di "PASS test_nwergm_metric"
