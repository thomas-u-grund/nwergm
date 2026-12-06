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

* nwergm stergm with cross() and change() against R tergm 4.2.2 (cscripts/ref/stergm_cross_ref.R, data of cscripts/ref/stergm/).
* Dyad-independent models are logistic regressions and equal R's to the printed digits (coefficients, standard errors and log-likelihood);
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
quietly import delimited using "cscripts/ref/stergm/st_x.csv", clear varnames(1)

* 1. Cross(nodematch) next to Form(edges) and Persist(edges)
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) cross(nodematch(x)) nolog
assert abs(_b[Form:edges] - (-2.80136)) < 6e-5 & abs(_se[Form:edges] - .16451) < 6e-5
assert abs(_b[Persist:edges] - .63527) < 6e-5 & abs(_se[Persist:edges] - .18312) < 6e-5
assert abs(_b[Cross:nodematch_x] - .71542) < 6e-5 & abs(_se[Cross:nodematch_x] - .19056) < 6e-5
assert abs(e(ll) - (-394.9058)) < 2e-4 & e(N) == 1200 & e(T) == 4
assert "`e(estimate)'" == "Stergm" & "`e(method)'" == "mple" & "`e(cmd)'" == "nwergm"
matrix b1 = e(b)
di "PASS stergm cross 1 Cross(nodematch) equals R"

* 2. Change(nodematch)
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) change(nodematch(x)) nolog
assert abs(_b[Form:edges] - (-2.77539)) < 6e-5 & abs(_se[Form:edges] - .16426) < 6e-5
assert abs(_b[Persist:edges] - 1.41893) < 6e-5 & abs(_se[Persist:edges] - .20082) < 6e-5
assert abs(_b[Change:nodematch_x] - .67251) < 6e-5 & abs(_se[Change:nodematch_x] - .19281) < 6e-5
assert abs(e(ll) - (-395.8543)) < 2e-4
di "PASS stergm cross 2 Change(nodematch) equals R"

* 3. a model with Cross() terms only
nwergm stergm u1 u2 u3 u4 u5, cross(edges nodematch(x) nodecov(z)) nolog
assert abs(_b[Cross:edges] - (-1.84028)) < 6e-5 & abs(_se[Cross:edges] - .12065) < 6e-5
assert abs(_b[Cross:nodematch_x] - .69642) < 6e-5 & abs(_se[Cross:nodematch_x] - .14922) < 6e-5
assert abs(_b[Cross:nodecov_z] - (-.09879)) < 6e-5 & abs(_se[Cross:nodecov_z] - .06008) < 6e-5
assert abs(e(ll) - (-581.0974)) < 2e-4
di "PASS stergm cross 3 Cross() only equals R"

* 4. all four kinds of terms
nwergm stergm u1 u2 u3 u4 u5, form(edges nodematch(x)) persist(edges) change(nodecov(z)) cross(nodecov(z)) nolog
assert abs(_b[Form:edges] - (-3.01342)) < 6e-5 & abs(_se[Form:edges] - .21202) < 6e-5
assert abs(_b[Form:nodematch_x] - 1.10735) < 6e-5 & abs(_se[Form:nodematch_x] - .25245) < 6e-5
assert abs(_b[Persist:edges] - .97761) < 6e-5 & abs(_se[Persist:edges] - .18111) < 6e-5
assert abs(_b[Change:nodecov_z] - .07106) < 6e-5 & abs(_se[Change:nodecov_z] - .07942) < 6e-5
assert abs(_b[Cross:nodecov_z] - .02625) < 6e-5 & abs(_se[Cross:nodecov_z] - .07942) < 6e-5
assert abs(e(ll) - (-391.0344)) < 2e-4
di "PASS stergm cross 4 Form, Persist, Change and Cross together equal R"

* 5. Change(edges) only
nwergm stergm u1 u2 u3 u4 u5, change(edges) nolog
assert abs(_b[Change:edges] - (-2.04887)) < 6e-5 & abs(_se[Change:edges] - .09077) < 6e-5
assert abs(e(ll) - (-426.1669)) < 2e-4
di "PASS stergm cross 5 Change(edges) equals R"

* 6. Diss() is Persist() with the signs reversed
nwergm stergm u1 u2 u3 u4 u5, form(edges) diss(edges) cross(nodematch(x)) nolog
assert abs(_b[Diss:edges] + .63527) < 6e-5 & abs(_se[Diss:edges] - .18312) < 6e-5 & abs(_b[Cross:nodematch_x] - .71542) < 6e-5
assert abs(_b[Form:edges] - b1[1,1]) < 1e-10
di "PASS stergm cross 6 Diss with cross"

* 7. dyad-dependent: directed Cross(mutual), Monte Carlo; R: -2.30415 (.08676) 1.12938 (.12704) .41072 (.17502)
nwergm stergm d1 d2 d3 d4 d5, form(edges) persist(edges) cross(mutual) nolog seed(1) mcmcsamplesize(20000) mcmcinterval(2000)
assert "`e(method)'" == "mcmle"
assert abs(_b[Form:edges] - (-2.30415)) < .06 & abs(_se[Form:edges] / .08676 - 1) < .12
assert abs(_b[Persist:edges] - 1.12938) < .08 & abs(_se[Persist:edges] / .12704 - 1) < .12
assert abs(_b[Cross:mutual] - .41072) < .12 & abs(_se[Cross:mutual] / .17502 - 1) < .12
di "PASS stergm cross 7 directed Cross(mutual) equals R"

* 8. undirected Cross(triangle) and Change(triangle); R: -2.33824 1.09612 -.09475 / -2.50989 1.10762 .27363
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) cross(triangle) nolog seed(2) mcmcsamplesize(20000) mcmcinterval(2000)
assert abs(_b[Form:edges] - (-2.33824)) < .08 & abs(_se[Form:edges] / .16472 - 1) < .12
assert abs(_b[Persist:edges] - 1.09612) < .08 & abs(_b[Cross:triangle] - (-.09475)) < .08 & abs(_se[Cross:triangle] / .13852 - 1) < .12
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) change(triangle) nolog seed(3) mcmcsamplesize(20000) mcmcinterval(2000)
assert abs(_b[Form:edges] - (-2.50989)) < .08 & abs(_se[Form:edges] / .14268 - 1) < .12
assert abs(_b[Persist:edges] - 1.10762) < .08 & abs(_b[Change:triangle] - .27363) < .1 & abs(_se[Change:triangle] / .22577 - 1) < .12
di "PASS stergm cross 8 undirected Cross(triangle) and Change(triangle) equal R"

* 9. replay and errors
nwergm
assert abs(_b[Change:triangle] - .27363) < .1
capture nwergm stergm u1 u2, cross(edges) constraints(edges) nolog
assert _rc == 198
capture nwergm stergm u1 d2, cross(edges) nolog
assert _rc == 198
capture nwergm stergm u1 u2, cross(edgecov(nonexistentnet)) nolog
assert _rc == 111
capture nwergm stergm u1 u2, nolog
assert _rc == 198
di "PASS stergm cross 9 replay and errors"
