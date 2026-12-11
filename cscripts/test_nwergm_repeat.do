* test_nwergm_repeat: a term given more than once, each time with its own variables and suboptions, as in R's ergm
* (nodematch("a", diff=TRUE) + nodematch("b")). Compared with R ergm 4.12.0 (cscripts/ref/repeat_ref.R, MPLE on the
* Lazega advice network: same coefficients, same order within a term, log-likelihood), with the joined forms, and
* the error paths (the same term, variable and suboptions twice).
cscript

local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_ergm.do
set linesize 80
nwwebuse lazega, nwclear

* the output of a failing command, all lines joined, in a local of the caller
capture program drop _t_msg
program define _t_msg
	args lname
	gettoken lname 0 : 0
	tempfile lg
	quietly log using `"`lg'"', text replace name(_tdo)
	capture noisily `0'
	local rc = _rc
	quietly log close _tdo
	tempname fh
	local all ""
	file open `fh' using `"`lg'"', read text
	file read `fh' line
	while r(eof) == 0 {
		local all `"`all' `macval(line)'"'
		file read `fh' line
	}
	file close `fh'
	c_local `lname' `"`all'"'
	c_local rc `rc'
end

* 1. nodematch(gender, diff) + nodematch(office) against R
nwergm lazega_adv, edges nodematch(gender, diff) nodematch(office) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodematch_gender_1 nodematch_gender_2 nodematch_office"
matrix R = (-2.651733852, 0.578537924, -0.1653576208, 1.282762745)
assert mreldif(e(b), R) < 1e-6
assert reldif(e(ll), -2187.483867) < 1e-8
di as text "PASS: nodematch(gender, diff) nodematch(office) equals R"
* the same model in the other forms: structural(), repeated in the R style, the old nodematchdiff()
matrix b0 = e(b)
matrix V0 = e(V)
nwergm lazega_adv, edges structural(nodematch(gender, diff=TRUE) nodematch(office)) method(mple)
assert mreldif(e(b), b0) == 0 & mreldif(e(V), V0) == 0
* (the old option nodematchdiff() is registered after nodematch(): same coefficients, other order)
nwergm lazega_adv, edges nodematchdiff(gender) nodematch(office) method(mple)
assert abs(e(b)[1,"nodematch_gender_1"] - b0[1,"nodematch_gender_1"]) < 1e-12
assert abs(e(b)[1,"nodematch_office"] - b0[1,"nodematch_office"]) < 1e-12
nwergm lazega_adv, edges nodematch(office) nodematch(gender, diff) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodematch_office nodematch_gender_1 nodematch_gender_2"
di as text "PASS: the same model through structural(), nodematchdiff() and in another order"

* 2. nodefactor(office, levels(1)) + nodefactor(practice, levels(2)) against R (R names the levels, nwergm numbers them)
nwergm lazega_adv, edges nodefactor(office, levels(1)) nodefactor(practice, levels(2)) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodefactor_office_1 nodefactor_practice_2"
matrix R = (-1.839752372, 0.2460680438, -0.01828695699)
assert mreldif(e(b), R) < 1e-6
assert reldif(e(ll), -2329.761755) < 1e-8
di as text "PASS: nodefactor with levels() twice equals R"
* a repeat with the default levels of one variable, and one with explicit levels of another
nwergm lazega_adv, edges nodefactor(office) nodefactor(practice, levels(2)) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodefactor_office_2 nodefactor_office_3 nodefactor_practice_2"
* two fits that differ only in the repeat: the coefficient of the shared term differs, the model is not the one-term model
nwergm lazega_adv, edges nodefactor(office practice) method(mple)
matrix b0 = e(b)
nwergm lazega_adv, edges nodefactor(office) nodefactor(practice) method(mple)
assert mreldif(e(b), b0) == 0
di as text "PASS: nodefactor with default and explicit levels"

* 3. nodecov twice
nwergm lazega_adv, edges nodecov(age) nodecov(seniority) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodecov_age nodecov_seniority"
matrix R = (3.136638576, -0.03031170036, -0.03091578767)
assert mreldif(e(b), R) < 1e-6
matrix b0 = e(b)
matrix V0 = e(V)
nwergm lazega_adv, edges nodecov(age seniority) method(mple)
assert mreldif(e(b), b0) == 0 & mreldif(e(V), V0) == 0
nwergm lazega_adv, edges structural(nodecov(age) nodecov(seniority)) method(mple)
assert mreldif(e(b), b0) == 0
nwergm lazega_adv, edges nodecov(age) structural(nodecov(seniority)) method(mple)
assert mreldif(e(b), b0) == 0
nwergm lazega_adv, edges nodecov(age) nodecov(age^2) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodecov_age nodecov_agep2"
matrix b0 = e(b)
nwergm lazega_adv, edges nodecov(age age^2) method(mple)
assert mreldif(e(b), b0) == 0
di as text "PASS: nodecov twice equals R and nodecov(age seniority)"

* 4. gwesp twice against R, and gwesp(.3 .8) in one option
nwergm lazega_adv, edges gwesp(.3) gwesp(.8) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges gwesp_.3 gwesp_.8"
matrix R = (-3.126499513, -1.429922274, 1.515433824)
assert mreldif(e(b), R) < 1e-5
assert reldif(e(ll), -2036.853069) < 1e-7
matrix b0 = e(b)
matrix V0 = e(V)
nwergm lazega_adv, edges gwesp(.3 .8) method(mple)
assert mreldif(e(b), b0) == 0 & mreldif(e(V), V0) == 0
nwergm lazega_adv, edges structural(gwesp(decay=.3, fixed) gwesp(decay=.8, fixed)) method(mple)
assert mreldif(e(b), b0) == 0
nwergm lazega_adv, edges gwesp(.3) structural(gwesp(decay=.8, fixed)) method(mple)
assert mreldif(e(b), b0) == 0
di as text "PASS: gwesp(.3) gwesp(.8) equals R and gwesp(.3 .8)"
* MCMLE with two decays runs and keeps both coefficients
nwergm lazega_adv, edges mutual gwesp(.3) gwesp(.8) seed(1) mcmcsamplesize(500) mcmcburnin(2000) mcmcinterval(100) mcmleiterations(6)
local cn : colnames e(b)
assert "`cn'" == "edges mutual gwesp_.3 gwesp_.8"
di as text "PASS: two gwesp decays in an MCMLE fit"

* 5. a model that mixes repeated and single terms (R: edges + mutual + nodematch diff + nodematch + nodecov x2 + nodefactor + gwesp x2)
nwergm lazega_adv, edges mutual nodematch(gender, diff) nodematch(office) nodecov(age) nodecov(seniority) nodefactor(practice) gwesp(.3) gwesp(.8) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges mutual nodematch_gender_1 nodematch_gender_2 nodematch_office nodecov_age nodecov_seniority nodefactor_practice_2 gwesp_.3 gwesp_.8"
matrix R = (-0.7543763376, 0.9869867123, 0.0141022469, 0.2228365276, 0.7928547823, -0.01655410195, -0.0167767576, -0.0174125733, -0.922226002, 0.973331706)
assert mreldif(e(b), R) < 1e-5
assert reldif(e(ll), -1911.613639) < 1e-7
di as text "PASS: mixed model of repeated and single terms equals R"

* 6. string variables in repeated terms
nwergm lazega_adv, edges nodematch(gender, diff) nodematch(office practice) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodematch_gender_1 nodematch_gender_2 nodematch_office nodematch_practice"
confirm string variable gender
di as text "PASS: string variables in repeated terms"

* 7. nodemix twice
nwergm lazega_adv, edges nodemix(gender) nodemix(office, base(2)) method(mple)
local cn : colnames e(b)
assert strpos("`cn'", "nodemix_gender") & strpos("`cn'", "nodemix_office")
di as text "PASS: nodemix twice"

* 8. error paths
_t_msg out nwergm lazega_adv, edges nodecov(age) nodecov(age) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "given more than once with the same suboptions")
_t_msg out nwergm lazega_adv, edges nodematch(gender, diff) nodematch(gender, diff) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "given more than once with the same suboptions")
_t_msg out nwergm lazega_adv, edges gwesp(.3) gwesp(0.3) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "same suboptions")
_t_msg out nwergm lazega_adv, edges structural(nodecov(age) nodecov(age)) method(mple)
assert `rc' == 198
_t_msg out nwergm lazega_adv, edges nodefactor(office, levels(1)) nodefactor(office, levels(1 2)) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "a second time")
_t_msg out nwergm lazega_adv, edges nodematch(gender) nodematch(gender, diff) method(mple)
assert `rc' == 0
* options that stay one-shot keep their message
_t_msg out nwergm lazega_adv, edges gwespfree(.3) gwespfree(.8) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "gwespfree() is given more than once")
_t_msg out nwergm lazega_adv, edges nodematch(gender) nodematch(office) nodematch(gender, diff) hamweight(lazega_fr) hamweight(lazega_cow) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "hamweight() is given more than once")
_t_msg out nwergm lazega_adv, edges gwesp(.3) gwesp(-1) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "decay must be zero or positive")
di as text "PASS: error paths"

* 9. edgecov and hamming given twice still join into one list
nwergm lazega_adv, edges edgecov(lazega_fr) edgecov(lazega_cow) method(mple)
matrix b0 = e(b)
nwergm lazega_adv, edges edgecov(lazega_fr lazega_cow) method(mple)
assert mreldif(e(b), b0) == 0
local cn : colnames e(b)
assert "`cn'" == "edges edgecov_lazega_fr edgecov_lazega_cow"
di as text "PASS: edgecov twice"

* 10. estat and post-estimation after a repeated-term fit
nwergm lazega_adv, edges nodematch(gender, diff) nodematch(office) nodecov(age) nodecov(seniority) gwesp(.3) gwesp(.8) seed(2) mcmcsamplesize(500) mcmcburnin(2000) mcmcinterval(100) mcmleiterations(4)
estat gof, nsim(5) seed(1)
nwergm simulate, nsim(2) output(network) seed(1) generate(rs)
nwsummarize rs_2
assert r(nodes) == 71
predict, matrix(PP)
assert rowsof(PP) == 71
di as text "PASS: estat gof, simulate and predict after a fit with repeated terms"
* 11. nwergm simulate: repeats that join into one list work and equal the joined form; others say so
* (simulate replaces the data in memory, so every call runs between preserve and restore)
clear
set obs 20
generate g1 = mod(_n, 2)
generate g2 = mod(_n, 3)
generate x = _n
generate y = mod(_n, 5)
preserve
nwergm simulate 20, edges nodecov(x) nodecov(y) theta(-2 .01 .02) nsim(1) seed(5) generate(h1)
nwtomata h1, mat(H1)
mata: st_matrix("S1", H1)
restore
preserve
nwergm simulate 20, edges nodecov(x y) theta(-2 .01 .02) nsim(1) seed(5) generate(h2)
nwtomata h2, mat(H2)
mata: st_matrix("S2", H2)
restore
assert mreldif(S1, S2) == 0 & rowsof(S1) == 20
_t_msg out nwergm simulate 20, edges nodematch(g1, diff) nodematch(g2) theta(-2 .5 .2 .1) nsim(1) seed(5) generate(h3)
assert `rc' == 198
assert strpos(`"`out'"', "different suboptions")
_t_msg out nwergm simulate 20, edges gwesp(.3) gwesp(.8) theta(-2 .5 .2) nsim(1) seed(5) generate(h4)
assert `rc' == 198
assert strpos(`"`out'"', "one decay")
di as text "PASS: nwergm simulate with repeated terms"
* 12. every term that may be repeated: two calls give the fit of the one option with both values
nwwebuse lazega, nwclear
local pairs "nodematch gender office|nodematchdiff gender office|nodecov age seniority|nodeicov age seniority|nodeocov age seniority|nodefactor office practice|nodeifactor office practice|nodeofactor office practice|absdist age seniority|nodecovrange age seniority|mm office practice|absdiffcat age seniority|diff age seniority|gwdsp .3 .8|gwnsp .3 .8|gwodegree .3 .8|gwidegree .3 .8|odegree 1 2|idegree 1 2|ostar 2 3|istar 2 3|esp 1 2|dsp 1 2|hamming lazega_fr lazega_cow|dyadcov lazega_fr lazega_cow|edgecov lazega_fr lazega_cow|gwesp .3 .8|nodemix gender office|nodefactordistinct office practice"
local npair = 0
while `"`pairs'"' != "" {
	gettoken pr pairs : pairs, parse("|")
	if `"`pr'"' == "|" continue
	tokenize `pr'
	nwergm lazega_adv, edges `1'(`2' `3') method(mple)
	matrix bj = e(b)
	nwergm lazega_adv, edges `1'(`2') `1'(`3') method(mple)
	assert mreldif(e(b), bj) == 0
	local ++npair
}
assert `npair' == 29
* terms with suboptions that differ, and an undirected network
nwergm lazega_adv, edges smalldiff(age, cutoff(5)) smalldiff(seniority, cutoff(10)) method(mple)
assert colsof(e(b)) == 3
nwsym lazega_fr, mode(max) name(lfu)
nwergm lfu, edges sociality(.) method(mple)
nwergm lfu, edges nodemix(gender, base(1)) nodemix(office) nodefactor(practice) method(mple)
nwergm lfu, edges nodematch(gender, diff) nodematch(office) nodecov(age) nodecov(seniority) method(mple)
local cn : colnames e(b)
assert "`cn'" == "edges nodematch_gender_1 nodematch_gender_2 nodematch_office nodecov_age nodecov_seniority"
di as text "PASS: all repeatable terms"
di as text "ALL TESTS PASSED"
