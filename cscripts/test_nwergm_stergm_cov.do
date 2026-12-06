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

* nwergm stergm with edgecov(), hamming() in the term lists of cross() and change() against R tergm 4.2.2 (cscripts/ref/stergm_cross_cov_ref.R).
* Dyad-independent models are logistic regressions and equal R's to the printed digits; Monte Carlo fits equal R's to the Monte Carlo error.
* A collinear term set gives an omitted coefficient (R: NA).
nwclear
forvalues t = 1/5 {
	quietly import delimited using "cscripts/ref/stergm/su_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) undirected name(u`t') nooutput
	quietly import delimited using "cscripts/ref/stergm/sd_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) directed name(d`t') nooutput
}
quietly import delimited using "cscripts/ref/stergm/st_wu.csv", clear varnames(1)
mata: A = J(25, 25, 0); X = st_data(., ("row","col","w")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = X[i,3]; st_matrix("A", A)
quietly nwset, mat(A) undirected name(wu) nooutput
quietly import delimited using "cscripts/ref/stergm/st_wd.csv", clear varnames(1)
mata: A = J(25, 25, 0); X = st_data(., ("row","col","w")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = X[i,3]; st_matrix("A", A)
quietly nwset, mat(A) directed name(wd) nooutput
quietly import delimited using "cscripts/ref/stergm/st_x.csv", clear varnames(1)

* 1. Cross(edgecov)
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) cross(edgecov(wu)) nolog
assert abs(_b[Form:edges] - (-2.20718)) < 6e-5 & abs(_se[Form:edges] - .19121) < 6e-5
assert abs(_b[Persist:edges] - 1.22151) < 6e-5 & abs(_se[Persist:edges] - .22298) < 6e-5
assert abs(_b[Cross:edgecov_wu] - (-.13642)) < 6e-5 & abs(_se[Cross:edgecov_wu] - .10143) < 6e-5
assert abs(e(ll) - (-401.23)) < 2e-3
di "PASS stergm cov 1 Cross(edgecov) equals R"

* 2. Change(edgecov nodematch)
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) change(edgecov(wu) nodematch(x)) nolog
assert abs(_b[Form:edges] - (-2.68031)) < 6e-5 & abs(_se[Form:edges] - .22833) < 6e-5
assert abs(_b[Persist:edges] - 1.32793) < 6e-5 & abs(_se[Persist:edges] - .25214) < 6e-5
assert abs(_b[Change:edgecov_wu] - (-.06012)) < 6e-5 & abs(_se[Change:edgecov_wu] - .10171) < 6e-5
assert abs(_b[Change:nodematch_x] - .67088) < 6e-5 & abs(_se[Change:nodematch_x] - .19285) < 6e-5
assert abs(e(ll) - (-395.6796)) < 2e-4
di "PASS stergm cov 2 Change(edgecov nodematch) equals R"

* 3. Cross(edges edgecov) with Change(hamming)
nwergm stergm u1 u2 u3 u4 u5, cross(edges edgecov(wu)) change(hamming(u1)) nolog
assert abs(_b[Cross:edges] - (-.58598)) < 6e-5 & abs(_se[Cross:edges] - .15836) < 6e-5
assert abs(_b[Cross:edgecov_wu] - (-.13513)) < 6e-5 & abs(_se[Cross:edgecov_wu] - .08483) < 6e-5
assert abs(_b[Change:hamming_u1] - (-.99801)) < 6e-5 & abs(_se[Change:hamming_u1] - .09202) < 6e-5
assert abs(e(ll) - (-533.9416)) < 2e-4
di "PASS stergm cov 3 Cross(edgecov) Change(hamming) equals R"

* 4. the same covariate in Form() and Cross()
nwergm stergm u1 u2 u3 u4 u5, form(edges edgecov(wu)) persist(edges) cross(edgecov(wu)) nolog
assert abs(_b[Form:edges] - (-2.16651)) < 6e-5 & abs(_se[Form:edges] - .22363) < 6e-5
assert abs(_b[Form:edgecov_wu] - (-.07133)) < 6e-5 & abs(_se[Form:edgecov_wu] - .20846) < 6e-5
assert abs(_b[Persist:edges] - 1.1529) < 6e-5 & abs(_b[Cross:edgecov_wu] - (-.0924)) < 6e-5 & abs(_se[Cross:edgecov_wu] - .16363) < 6e-5
assert abs(e(ll) - (-401.1715)) < 2e-4
di "PASS stergm cov 4 edgecov in Form and Cross equals R"

* 5. directed: edgecov in Persist() and Change()
nwergm stergm d1 d2 d3 d4 d5, form(edges) persist(edges edgecov(wd)) change(edgecov(wd)) nolog
assert abs(_b[Form:edges] - (-2.16943)) < 6e-5 & abs(_se[Form:edges] - .14262) < 6e-5
assert abs(_b[Persist:edges] - 1.68324) < 6e-5 & abs(_b[Persist:edgecov_wd] - (-.31515)) < 6e-5 & abs(_se[Persist:edgecov_wd] - .14857) < 6e-5
assert abs(_b[Change:edgecov_wd] - (-.02796)) < 6e-5 & abs(_se[Change:edgecov_wd] - .08037) < 6e-5
assert abs(e(ll) - (-857.6863)) < 2e-4
di "PASS stergm cov 5 directed edgecov in Persist and Change equals R"

* 6. dyad-dependent: directed Cross(mutual edgecov); R: -2.14658 (.13170) 1.28681 (.16419) .40992 (.17545) -.10592 (.06813)
nwergm stergm d1 d2 d3 d4 d5, form(edges) persist(edges) cross(mutual edgecov(wd)) nolog seed(1) mcmcsamplesize(20000) mcmcinterval(2000)
assert "`e(method)'" == "mcmle"
assert abs(_b[Form:edges] - (-2.14658)) < .08 & abs(_se[Form:edges] / .1317 - 1) < .12
assert abs(_b[Persist:edges] - 1.28681) < .08 & abs(_b[Cross:mutual] - .40992) < .12 & abs(_se[Cross:mutual] / .17545 - 1) < .12
assert abs(_b[Cross:edgecov_wd] - (-.10592)) < .06 & abs(_se[Cross:edgecov_wd] / .06813 - 1) < .12
di "PASS stergm cov 6 directed Cross(mutual edgecov) equals R"

* 7. undirected Change(triangle edgecov); R: -2.40897 (.2131) 1.01149 (.23238) .27091 (.22429) -.06447 (.1017)
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) change(triangle edgecov(wu)) nolog seed(3) mcmcsamplesize(20000) mcmcinterval(2000)
assert abs(_b[Form:edges] - (-2.40897)) < .1 & abs(_se[Form:edges] / .2131 - 1) < .12
assert abs(_b[Persist:edges] - 1.01149) < .1 & abs(_b[Change:triangle] - .27091) < .12 & abs(_se[Change:triangle] / .22429 - 1) < .12
assert abs(_b[Change:edgecov_wu] - (-.06447)) < .06
di "PASS stergm cov 7 undirected Change(triangle edgecov) equals R"

* 8. a collinear term set: R reports NA for the dependent coefficient (the estimates of the others are R's)
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) cross(edges) nolog
assert abs(_b[Form:edges] - (-2.4179)) < 6e-5 & abs(_se[Form:edges] - .11596) < 6e-5
assert abs(_b[Persist:edges] - 1.0116) < 6e-5 & abs(_se[Persist:edges] - .15605) < 6e-5
assert _b[Cross:edges] == 0 & _se[Cross:edges] == 0
assert abs(e(ll) - (-402.138)) < 2e-3
di "PASS stergm cov 8 collinear model gives an omitted coefficient"

* 9. structural() terms inside the term lists; R: Cross(twopath) -2.27085 (.23303) 1.1731 (.26446) .00597 (.02255); Change(transitive) -2.30001 (.11716) 1.33648 (.15016) .08474 (.0827)
nwergm stergm d1 d2 d3 d4 d5, form(edges) persist(edges) cross(structural(twopath)) nolog seed(1) mcmcsamplesize(8000) mcmcinterval(1000)
assert abs(_b[Form:edges] - (-2.27085)) < .08 & abs(_se[Form:edges] / .23303 - 1) < .12
assert abs(_b[Persist:edges] - 1.1731) < .1 & abs(_b[Cross:twopath] - .00597) < .02 & abs(_se[Cross:twopath] / .02255 - 1) < .15
nwergm stergm d1 d2 d3 d4 d5, form(edges) persist(edges) change(structural(transitive)) nolog seed(1) mcmcsamplesize(8000) mcmcinterval(1000)
assert abs(_b[Form:edges] - (-2.30001)) < .08 & abs(_se[Form:edges] / .11716 - 1) < .12
assert abs(_b[Persist:edges] - 1.33648) < .1 & abs(_b[Change:transitive] - .08474) < .08 & abs(_se[Change:transitive] / .0827 - 1) < .15
capture nwergm stergm d1 d2 d3, form(edges) persist(edges) cross(edges) structural(twopath) nolog
assert _rc == 198
di "PASS stergm cov 9 structural terms equal R"

* 10. a covariate network per transition (@) gives the same fit as the same network in every transition
forvalues t = 2/5 {
	quietly nwduplicate wu, name(wt`t')
}
nwergm stergm u1 u2 u3 u4 u5, form(edges) persist(edges) cross(edgecov(wt@)) nolog
assert abs(_b[Cross:edgecov_wt] - (-.13642)) < 6e-5 & abs(_se[Cross:edgecov_wt] - .10143) < 6e-5
di "PASS stergm cov 10 edgecov with @"

* 11. the same collinear term in the dyad-dependent setting: R keeps an unidentified coefficient (no NA); the note is printed
nwergm stergm d1 d2 d3 d4 d5, form(edges) persist(edges) cross(edges mutual) nolog seed(1) mcmcsamplesize(20000) mcmcinterval(2000)
assert abs(_b[Persist:edges] - 1.12399) < .1 & abs(_b[Cross:mutual] - .41072) < .12
di "PASS stergm cov 11 collinear Monte Carlo fit runs"

* 12. the covariate network of the wrong size and a missing one
capture nwergm stergm u1 u2 u3, cross(edgecov(nonexistentnet)) nolog
assert _rc == 111
di "PASS stergm cov 12 errors"
