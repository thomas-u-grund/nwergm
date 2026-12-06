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
capture adopath ++ "lib/plugins/macos"
capture adopath ++ "lib/plugins/unix"
capture adopath ++ "lib/plugins/windows"

* Simulated goodness of fit of a two-mode fit against R ergm 4.12.0 (cscripts/ref/gofbip_ref.R): 12 x 15 network, edges + b1star(2),
* gof(GOF = ~ b1degree + b2degree), 400 simulations. R: edges -1.5953 (se .3551), b1star2 .1616 (.0746); simulated means of the degree
* distributions below. The means of the two simulations agree within Monte Carlo error.
nwclear
clear
import delimited using "cscripts/gofb_B.csv", clear varnames(1)
mkmat *, matrix(MB)
* nwset puts the columns of the incidence matrix in the first mode: the transpose gives R's first mode of 12
matrix MT = MB'
nwset, mat(MT) bipartite name(bip) nooutput
quietly nwergm bip, edges bstar1(2) mcmcsamplesize(4000) mcmleiterations(20) seed(2)
matrix b = e(b)
di "coef: " b[1,1] " " b[1,2]
assert abs(b[1,1] - (-1.5953)) < 0.5
assert abs(b[1,2] - 0.1616) < 0.15
estat gof, gof(b1degree b2degree) nsim(400) seed(3) gofburnin(20000) gofinterval(2000)
matrix G1 = r(gof_b1degree)
matrix G2 = r(gof_b2degree)
local m1 "0.2925 1.05 1.585 1.885 1.945 1.8875 1.325 0.89 0.515 0.325 0.1525 0.105 0.0275 0.015"
local m2 "0.2575 1.21 2.74 3.825 3.48 2.04 1.0125 0.3325 0.09 0.01"
local o1 "1 1 2 0 1 3 1 3 0 0 0 0 0 0"
local o2 "0 1 4 3 3 3 1 0 0 0"
forvalues i = 1/14 {
	assert G1[`i', 1] == real(word("`o1'", `i'))
	di "b1degree " `i'-1 ": R mean " word("`m1'", `i') "  nwergm mean " G1[`i', 3]
	assert abs(G1[`i', 3] - real(word("`m1'", `i'))) < 0.35
}
forvalues i = 1/10 {
	assert G2[`i', 1] == real(word("`o2'", `i'))
	di "b2degree " `i'-1 ": R mean " word("`m2'", `i') "  nwergm mean " G2[`i', 3]
	assert abs(G2[`i', 3] - real(word("`m2'", `i'))) < 0.45
}
di "test_nwergm_gofbipsim PASSED"
