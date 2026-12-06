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

* nwergm stergm (separable temporal ERGM, conditional maximum likelihood of the formation and persistence models) against R tergm 4.2.2
* (cscripts/ref/stergm_ref.R, data in cscripts/ref/stergm/). Dyad-independent models are logistic regressions and equal R's to the printed digits;
* the Monte Carlo fits equal R's to the Monte Carlo error.
nwclear
forvalues t = 1/5 {
	quietly import delimited using "cscripts/ref/stergm/su_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) undirected name(u`t') nooutput
	quietly import delimited using "cscripts/ref/stergm/sd_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) directed name(d`t') nooutput
}
quietly import delimited using "cscripts/ref/stergm/st_cov.csv", clear varnames(1)
mata: st_matrix("CV", st_data(., .))
quietly nwset, mat(CV) undirected name(cv) nooutput
forvalues t = 2/5 {
	quietly nwset, mat(CV) undirected name(cvt`t') nooutput
}
quietly import delimited using "cscripts/ref/stergm/st_x.csv", clear varnames(1)

* 1. edges in formation and dissolution (undirected)
nwergm stergm u1 u2 u3 u4 u5, form(edges) diss(edges) nolog
assert abs(_b[Form:edges] - (-2.4179)) < 6e-5 & abs(_se[Form:edges] - .11596) < 6e-5
assert abs(_b[Diss:edges] - (-1.0116)) < 6e-5 & abs(_se[Diss:edges] - .15605) < 6e-5
assert e(T) == 4 & e(N_form) == 990 & e(N_persist) == 210 & e(N) == 1200
assert "`e(estimate)'" == "Stergm" & "`e(method)'" == "mple" & "`e(cmd)'" == "nwergm"
di "PASS stergm 1 edges formation and dissolution equal R"

* 2. covariates in both models; Persist is Diss with the signs reversed
nwergm stergm u1 u2 u3 u4 u5, form(edges nodematch(x) nodecov(z)) persist(edges nodematch(x)) nolog
assert abs(_b[Form:edges] - (-3.01342)) < 6e-5 & abs(_se[Form:edges] - .21202) < 6e-5
assert abs(_b[Form:nodematch_x] - 1.10735) < 6e-5 & abs(_se[Form:nodematch_x] - .25245) < 6e-5
assert abs(_b[Form:nodecov_z] - .09731) < 6e-5 & abs(_se[Form:nodecov_z] - .09945) < 6e-5
assert abs(_b[Persist:edges] - .97078) < 6e-5 & abs(_se[Persist:edges] - .23484) < 6e-5
assert abs(_b[Persist:nodematch_x] - .07257) < 6e-5 & abs(_se[Persist:nodematch_x] - .31428) < 6e-5
matrix b2 = e(b)
nwergm stergm u1 u2 u3 u4 u5, form(edges nodematch(x) nodecov(z)) diss(edges nodematch(x)) nolog
assert abs(_b[Diss:edges] + .97078) < 6e-5 & abs(_b[Diss:nodematch_x] + .07257) < 6e-5 & abs(_se[Diss:edges] - .23484) < 6e-5
assert abs(_b[Form:edges] - b2[1,1]) < 1e-12
di "PASS stergm 2 covariates and Persist/Diss equal R"

* 3. a dyadic covariate (R: edgecov(Cm), the same network in every transition); the same covariate as one network per transition (with @) gives the same fit
nwergm stergm u1 u2 u3 u4 u5, form(edges edgecov(cv)) persist(edges edgecov(cv)) nolog
assert abs(_b[Form:edges] - (-2.43098)) < 6e-5 & abs(_se[Form:edges] - .11788) < 6e-5
assert abs(_b[Form:edgecov_cv] - .13334) < 6e-5 & abs(_se[Form:edgecov_cv] - .16752) < 6e-5
assert abs(_b[Persist:edges] - 1.00997) < 6e-5 & abs(_b[Persist:edgecov_cv] - (-.12846)) < 6e-5 & abs(_se[Persist:edgecov_cv] - .21448) < 6e-5
matrix b3 = e(b)
matrix V3 = e(V)
nwergm stergm u1 u2 u3 u4 u5, form(edges edgecov(cvt@)) persist(edges edgecov(cvt@)) nolog
assert reldif(_b[Form:edgecov_cvt], b3[1,2]) < 1e-10
assert reldif(_b[Persist:edgecov_cvt], b3[1,4]) < 1e-10
assert abs(_se[Persist:edgecov_cvt] - sqrt(V3[4,4])) < 1e-10
di "PASS stergm 3 dyadic covariate (same network and one per transition) agree and equal R"

* 4. directed networks with mutual (dyad-dependent: Monte Carlo fit with the unchanged dyads held fixed); R: -2.31448 .37418 -.00028 / -1.21251 -.10624
*    (and -2.3100 .3740 / -1.2236 -.0742 with a large sample)
nwergm stergm d1 d2 d3 d4 d5, form(edges mutual nodeocov(z)) diss(edges mutual) nolog seed(1) mcmcsamplesize(20000) mcmcinterval(2000)
assert "`e(method_form)'" == "mcmle" & e(N_form) == 1986 & e(N_persist) == 414
assert abs(_b[Form:edges] - (-2.3145)) < .05 & abs(_se[Form:edges] / .09298 - 1) < .12
assert abs(_b[Form:mutual] - .374) < .08 & abs(_se[Form:mutual] / .18584 - 1) < .12
assert abs(_b[Form:nodeocov_z]) < .08
assert abs(_b[Diss:edges] - (-1.2236)) < .06 & abs(_se[Diss:edges] / .1324 - 1) < .12
assert abs(_b[Diss:mutual] - (-.0742)) < .12 & abs(_se[Diss:mutual] / .3226 - 1) < .12
di "PASS stergm 4 directed with mutual equals R"

* 5. dyad-dependent terms in each model, undirected; R: -2.32384 -.07175 | 1.00977 and -2.38761 -.01451 | .91913 .21261
nwergm stergm u1 u2 u3 u4 u5, form(edges triangle) persist(edges) nolog seed(1) mcmcsamplesize(20000) mcmcinterval(2000)
assert abs(_b[Form:edges] - (-2.32384)) < .06 & abs(_b[Form:triangle] - (-.07175)) < .05 & abs(_se[Form:edges] / .19999 - 1) < .12 & abs(_se[Form:triangle] / .12647 - 1) < .12
assert "`e(method_persist)'" == "mple" & abs(_b[Persist:edges] - 1.0116) < 6e-5
nwergm stergm u1 u2 u3 u4 u5, form(edges gwesp(0.5)) persist(edges triangle) nolog seed(2) mcmcsamplesize(20000) mcmcinterval(2000)
assert abs(_b[Form:edges] - (-2.38761)) < .06 & abs(_b[Form:gwesp_0.5] - (-.01451)) < .05 & abs(_se[Form:edges] / .22146 - 1) < .12
assert abs(_b[Persist:edges] - .91913) < .06 & abs(_b[Persist:triangle] - .21261) < .06 & abs(_se[Persist:triangle] / .26539 - 1) < .12
di "PASS stergm 5 dyad-dependent terms equal R"

* 6. replay, errors
nwergm
assert abs(_b[Persist:triangle] - .21261) < .06
capture nwergm stergm u1 u2, nolog
assert _rc == 198
capture nwergm stergm u1 d2, form(edges) nolog
assert _rc == 198
capture nwergm stergm u1 u2, form(edges) constraints(edges) nolog
assert _rc == 198
capture nwergm estat gof
assert _rc != 0
di "PASS stergm 6 replay and errors"
