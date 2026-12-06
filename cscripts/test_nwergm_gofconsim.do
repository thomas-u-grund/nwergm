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

* Constrained MCMLE and simulated goodness of fit against R ergm 4.12.0 (cscripts/ref/gofcon_ref.R): 30 nodes, triangle + nodematch(g)
* with constraints = ~edges (fixed number of ties); R: triangle .0719 (se .2683), nodematch.g -1.0734 (.3393); simulated means of the
* degree distribution (400 simulations) below; the means agree within Monte Carlo error.
nwclear
clear
import delimited using "cscripts/tta_A.csv", clear varnames(1)
mkmat *, matrix(MA)
matrix MU = MA
forvalues i = 1/30 {
	forvalues j = 1/30 {
		if `j' > `i' matrix MU[`j',`i'] = MA[`i',`j']
	}
}
import delimited using "cscripts/tta_g.csv", clear varnames(1)
nwset, mat(MU) undirected name(y) nooutput
quietly nwergm y, edges triangle nodematch(g) constraints(edges) mcmcsamplesize(4000) mcmleiterations(20) seed(2)
matrix b = e(b)
matrix V = e(V)
local it = colnumb(b, "triangle")
local im = colnumb(b, "nodematch_g")
di "coef: triangle " b[1,`it'] " nodematch " b[1,`im'] "  se: " sqrt(V[`it',`it']) " " sqrt(V[`im',`im'])
assert abs(b[1,`it'] - 0.0719) < 0.25
assert abs(b[1,`im'] - (-1.0734)) < 0.35
assert abs(sqrt(V[`it',`it']) - 0.2683) < 0.08
assert abs(sqrt(V[`im',`im']) - 0.3393) < 0.1
estat gof, gof(degree) nsim(400) seed(3) gofburnin(20000) gofinterval(2000)
matrix G = r(gof_degree)
local m "0.2225 1.1925 3.2925 5.16 6.0225 5.5875 4.065 2.475 1.2 0.5225 0.1825 0.0625"
local o "0 1 3 4 9 5 5 1 1 1 0 0"
forvalues i = 1/12 {
	assert G[`i', 1] == real(word("`o'", `i'))
	di "degree " `i'-1 ": R mean " word("`m'", `i') "  nwergm mean " G[`i', 3]
	assert abs(G[`i', 3] - real(word("`m'", `i'))) < 0.8
}
di "test_nwergm_gofconsim PASSED"
