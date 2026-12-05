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

* nwergm temporal (pooled pseudolikelihood over time steps with a time-step bootstrap) against R btergm 1.11.1 (cscripts/ref/btergm_ref.R,
* data in cscripts/ref/btergm/). The coefficients are the pooled logistic regression and equal R's to 6 digits; the bootstrap
* standard errors are random (R's from 2000 replications: .0434 .2050 .0443 for model 1).
nwclear
forvalues t = 1/6 {
	quietly import delimited using "cscripts/ref/btergm/bt_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) directed name(y`t') nooutput
}
forvalues t = 1/5 {
	quietly import delimited using "cscripts/ref/btergm/bu_net`t'.csv", clear varnames(1)
	mata: A = J(20, 20, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) undirected name(u`t') nooutput
	quietly import delimited using "cscripts/ref/btergm/bu_cov`t'.csv", clear varnames(1)
	mata: st_matrix("C", st_data(., .))
	quietly nwset, mat(C) undirected name(c`t') nooutput
}
quietly import delimited using "cscripts/ref/btergm/bt_x.csv", clear varnames(1)

* 1. directed, edges + mutual + memory(stability); steps 2 to 6 (the first network is only the lag)
nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual memory(stability) bootstrap(1000) seed(1) nolog
assert e(T) == 5 & e(N) == 3000 & e(R) == 1000 & e(R_ok) == 1000
assert abs(_b[edges] - (-.951649)) < 2e-6
assert abs(_b[mutual] - .523846) < 2e-6
assert abs(_b[memory] - 1.960152) < 2e-6
assert abs(_se[edges] / .0434 - 1) < .15 & abs(_se[mutual] / .2050 - 1) < .15 & abs(_se[memory] / .0443 - 1) < .15
assert e(ci_lo)[1,1] < _b[edges] & e(ci_hi)[1,1] > _b[edges]
assert colsof(e(boot)) == 3 & rowsof(e(boot)) == 1000
assert "`e(estimate)'" == "Temporal" & "`e(cmd)'" == "nwergm"
di "PASS temporal model 1 equals R"

* 2. nodal covariate, delayed reciprocity, a structural term, autoregression
nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual nodeocov(x) delrecip structural(ttriple) memory(autoregression) bootstrap(100) seed(2) nolog
assert abs(_b[edges] - (-2.977957)) < 2e-6
assert abs(_b[mutual] - (-.379613)) < 2e-6
assert abs(_b[nodeocov_x] - (-.141068)) < 2e-6
assert abs(_b[ttriple] - (-.053846)) < 2e-6
assert abs(_b[memory] - 4.045839) < 2e-6
assert abs(_b[delrecip] - 1.404187) < 2e-6
di "PASS temporal model 2 equals R"

* 3. no memory: all six networks are time steps
nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual istar(2) bootstrap(100) seed(3) nolog
assert e(T) == 6 & e(N) == 3600
assert abs(_b[edges] - (-1.725409)) < 2e-6 & abs(_b[mutual] - .893740) < 2e-6 & abs(_b[istar_2] - (-.021560)) < 2e-6
* replay
nwergm
nwergm, level(90)
di "PASS temporal without memory, replay"

* 4. undirected, memory(loss) with lag 2, one covariate network per step (c@ stands for the number of the network)
nwergm temporal u1 u2 u3 u4 u5, edges triangle memory(loss) memlag(2) edgecov(c@) bootstrap(100) seed(4) nolog
assert e(T) == 3
assert abs(_b[edges] - (-2.334320)) < 2e-6 & abs(_b[triangle] - (-.064042)) < 2e-6
assert abs(_b[memory] - (-2.478953)) < 2e-6 & abs(_b[edgecov_c] - (-.103094)) < 2e-6
nwergm temporal u1 u2 u3 u4 u5, edges memory(innovation) gwesp(0.5) bootstrap(100) seed(5) nolog
assert e(T) == 4
assert abs(_b[edges] - .849491) < 2e-6 & abs(_b[memory] - (-3.652803)) < 2e-6 & abs(_b[gwesp_0.5] - (-.003684)) < 2e-6
di "PASS temporal undirected, lag 2, covariate network per step"

* 5. the same seed gives the same bootstrap; refused combinations
nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual bootstrap(50) seed(9) nolog
matrix S1 = e(V)
nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual bootstrap(50) seed(9) nolog
assert mreldif(S1, e(V)) < 1e-12
capture nwergm temporal y1 y2 y3 y4 y5 y6, edges memory(stability) memlag(6) nolog
assert _rc == 198
capture nwergm temporal y1 y2 y3 y4 y5 y6, edges memory(nonsense) nolog
assert _rc == 198
capture nwergm temporal y1 y2 y3 y4 y5 y6, edges method(mcmle) nolog
assert _rc == 198
capture nwergm temporal y1 u2, edges nolog
assert _rc != 0
capture estat ic
assert _rc != 0
di "PASS temporal bootstrap seed and errors"
