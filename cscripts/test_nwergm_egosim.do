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

* nwergm ego ..., simpopsize(410) simname(es) simnsim(): networks simulated from an ego fit at another population size (R simulate.ergm.ego(fit, popsize = 410)):
* a population of 410 nodes is drawn from the egos, annealed to the targets scaled by 410/205, and simulated with the network size
* offset. R (cscripts/ego/mesa_sim.R): the scaled target has 406 ties; the mean over 100 simulated networks is 424.8.
nwclear
clear
capture frame drop alt
frame create alt
frame alt: quietly import delimited using "cscripts/ego/mesa_alter.csv", clear case(preserve) varnames(1)
quietly import delimited using "cscripts/ego/mesa_ego.csv", clear case(preserve) varnames(1)
rename egoID egoid
frame alt: rename egoID egoid
nwergm ego, edges degree(1/3) nodefactor(Race Sex) nodematch(Race Sex) absdist(Grade) egoid(egoid) alters(alt) popsize(205) seed(11) simpopsize(410) simname(es) simnsim(5)
* the fit is still the posted result
assert e(cmd) == "nwergm" & "`e(estimate)'" == "Ego" & e(popsize) == 205
local tot 0
forvalues k = 1/5 {
	quietly nwtomata es_`k', mat(__EM)
	mata: st_numscalar("__ee", sum(__EM) / 2)
	mata: st_numscalar("__nn", rows(__EM))
	di "network es_`k': " scalar(__nn) " nodes, " scalar(__ee) " ties"
	assert scalar(__nn) == 410
	local tot = `tot' + scalar(__ee)
}
di "mean ties: " `tot' / 5
assert abs(`tot' / 5 - 406) < 40
di "test_nwergm_egosim PASSED"
