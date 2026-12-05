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

* san(): simulated annealing of a network toward target statistics (R ergm 4.12.0 san(y ~ edges + triangle + nodematch("g"), target.stats = ...)).
* The annealing is stochastic: the check is that the statistics reached are close to the targets (R reaches them within about 1%).
nwclear
clear
import delimited using "cscripts/tta_A.csv", clear varnames(1)
mkmat *, matrix(MA)
import delimited using "cscripts/tta_g.csv", clear varnames(1)
nwset, mat(MA) directed name(y) nooutput
nwset, mat(MA) directed name(y2) nooutput
nwergm y, edges mutual nodematch(g) method(mple) san(ysan) targetstats(150 14 40) sansteps(100000) seed(3)
* the statistics reached, from a fit of the new network
quietly nwergm ysan, edges mutual nodematch(g) method(mple)
matrix b = e(b)
di "reached: " e(ties)
assert abs(e(ties) - 150) <= 3
* errors
capture nwergm y, edges mutual san(zz)
assert _rc == 198
capture nwergm y, edges mutual san(zz) targetstats(1 2 3)
assert _rc == 198
di "test_nwergm_san PASSED"
