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
quietly do unw_ergm.do

* Constraints that fix dyads with terms that run only in the plugin: the structural() terms and, on a directed network,
* triangle. Up to nwergm 1.17.0 these stopped with r(198) and a message that the plugin was missing.
* Reference values: R ergm 4.12.0, estimate="MPLE" (cscripts/constrterms/make_reference.R).

* B: ties only within the two blocks (blockdiag); A: with ties between them (fixallbut: the ties sent by actors 1-4 are free)
foreach f in A B {
	import delimited using "cscripts/constrterms/`f'.csv", clear
	mata: `f' = st_data(., .)
}
mata: U = J(30, 30, 0)
mata: U[(1::4), .] = J(4, 30, 1)
mata: _diag(U, 0)

capture program drop _t_data
program _t_data
	args mat
	nwclear
	clear
	nwset, mat(`mat') directed name(net)
	nwset, mat(U) directed name(freed)
	nwcurrent net
	quietly set obs 30
	generate g = 1 + (_n > 15)
end

capture program drop _t_eq
program _t_eq
	args b1 b2
	assert reldif(_b[edges], `b1') < 1e-5
	assert reldif(el(e(b), 1, 2), `b2') < 1e-5
end

_t_data B
quietly nwergm net, edges triangle constraints(blockdiag(g)) method(mple)
_t_eq -2.068375 .183211
quietly nwergm net, edges structural(twopath) constraints(blockdiag(g)) method(mple)
_t_eq -2.028241 .044376
quietly nwergm net, edges mutual constraints(blockdiag(g)) method(mple)
_t_eq -1.791759 -.773190
quietly nwergm net, edges ctriple constraints(blockdiag(g)) method(mple)
_t_eq -1.905653 .134454

_t_data A
quietly nwergm net, edges triangle constraints(fixallbut(freed)) method(mple)
_t_eq -2.866674 .575200
quietly nwergm net, edges structural(twopath) constraints(fixallbut(freed)) method(mple)
_t_eq -2.320991 -.034340
quietly nwergm net, edges mutual constraints(fixallbut(freed)) method(mple)
_t_eq -2.639057 1.134980
quietly nwergm net, edges ctriple constraints(fixallbut(freed)) method(mple)
_t_eq -2.925170 1.504010

* Monte Carlo fits and what follows them; R ergm over three seeds: triangle .165 to .186, twopath .046 to .063
_t_data B
quietly nwergm net, edges triangle constraints(blockdiag(g)) seed(1)
assert inrange(el(e(b), 1, 2), .14, .21)
quietly estat gof, nsim(50) seed(2)
quietly nwergm simulate, nsim(3) seed(3) name(sim_) replace
quietly nwergm net, edges structural(twopath) constraints(blockdiag(g)) seed(1)
assert inrange(el(e(b), 1, 2), .03, .08)

* obsconstraints() takes the same route
quietly nwergm net, edges structural(twopath) obsconstraints(fixallbut(freed)) seed(1)

* nonative: there is no Mata version of these terms
capture nwergm net, edges triangle constraints(blockdiag(g)) nonative
assert _rc == 198

di "test_nwergm_constrterms: PASS"
