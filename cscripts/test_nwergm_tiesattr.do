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

* structural(transitiveties(attr=) cyclicalties(attr=)): ties whose two-path (all three nodes) lies within one attribute class.
* Reference: R ergm 4.12.0, cscripts/ref/tta_ref.R: observed statistics 5 and 6 (plain terms 69 and 79),
* with levels=: transitiveties 15, 5, 30 and cyclicalties 22 (cscripts/ref/tta_ref.R, tl.R lines)
* MCMLE edges -1.7909 (se .1234), mutual .5430 (.3393), transitiveties.g -.3299 (.3666), cyclicalties.g -.0252 (.2545).
mata:
mata set matastrict off
void tt_fill(class ErgmGraph G, real matrix A, real scalar dir)
{
	real scalar i, j, n
	n = rows(A)
	G.init(n, dir)
	for (i=1; i<=n; i++) for (j=1; j<=n; j++) if (i != j & A[i,j] != 0 & (dir | j > i)) G.toggle(i,j)
}
real scalar tt_brute()
{
	external class ErgmModel scalar __nwergm_last_M
	external class ErgmGraph scalar __nwergm_last_G
	real matrix D
	real scalar n, i, j, row, p, maxdiff, tied
	real rowvector s0, s1
	n = __nwergm_last_G.n
	(void) ErgmNativeSetup(__nwergm_last_M, 2, __nwergm_last_G)
	if (!__nwergm_last_M.native_enabled) return(-1)
	D = ErgmNativeBuildMPLEData(__nwergm_last_M, __nwergm_last_G)
	p = __nwergm_last_M.nparam()
	maxdiff = 0; row = 0
	for (i=1; i<=n; i++) for (j=1; j<=n; j++) {
		if (i == j) continue
		row++
		tied = __nwergm_last_G.has_edge(i, j)
		s0 = __nwergm_last_M.full_statistic(__nwergm_last_G)
		__nwergm_last_G.toggle(i, j)
		s1 = __nwergm_last_M.full_statistic(__nwergm_last_G)
		__nwergm_last_G.toggle(i, j)
		maxdiff = max((maxdiff, max(abs((tied ? s0 - s1 : s1 - s0) - D[row, 1..p]))))
	}
	return(maxdiff)
}
end

nwclear
clear
import delimited using "cscripts/tta_A.csv", clear varnames(1)
mkmat *, matrix(MA)
import delimited using "cscripts/tta_g.csv", clear varnames(1)
nwset, mat(MA) directed name(y) nooutput

mata: __nwergm_last_M = ErgmModel()
mata: __nwergm_last_M.init()
mata: __nwergm_last_G = ErgmGraph()
mata: tt_fill(__nwergm_last_G, st_matrix("MA"), 1)
qui _nwergm_struct y, terms(transitiveties(attr=g) cyclicalties(attr=g)) nodes(30) directed(true)
mata: st_matrix("S", __nwergm_last_M.full_statistic(__nwergm_last_G))
di "statistics: " S[1,1] " " S[1,2]
assert S[1,1] == 5
assert S[1,2] == 6
* native change statistics equal the differences of the statistic (all 870 dyads)
mata: st_numscalar("md", tt_brute())
di "brute-force max difference: " scalar(md)
assert scalar(md) >= 0 & scalar(md) < 1e-9

quietly nwergm y, edges mutual structural(transitiveties(attr=g) cyclicalties(attr=g)) mcmcsamplesize(4000) mcmleiterations(20) seed(2)
matrix b = e(b)
matrix V = e(V)
di "coef: " b[1,1] " " b[1,2] " " b[1,3] " " b[1,4]
assert abs(b[1,1] - (-1.7909)) < 0.4
assert abs(b[1,2] - .5430) < 0.7
assert abs(b[1,3] - (-.3299)) < 0.8
assert abs(b[1,4] - (-.0252)) < 0.6

* levels=: the nodes whose value is not listed form one class of their own (R: 15, 5, 30 and 22)
capture program drop tt_lev
program tt_lev
	args terms want
	mata: __nwergm_last_M = ErgmModel()
	mata: __nwergm_last_M.init()
	mata: __nwergm_last_G = ErgmGraph()
	mata: tt_fill(__nwergm_last_G, st_matrix("MA"), 1)
	qui _nwergm_struct y, terms(`terms') nodes(30) directed(true)
	mata: st_matrix("S", __nwergm_last_M.full_statistic(__nwergm_last_G))
	assert S[1,1] == `want'
end
tt_lev "transitiveties(attr=g levels=1)" 15
tt_lev "transitiveties(attr=g levels=1 2)" 5
tt_lev "transitiveties(attr=g levels=3)" 30
tt_lev "cyclicalties(attr=g levels=2)" 22
* without attr= the term is the option of nwergm of the same name, also when written inside structural() (1.19.0)
quietly nwergm y, edges transitiveties method(mple)
matrix __bo = e(b)
quietly nwergm y, edges structural(transitiveties) method(mple)
assert mreldif(__bo, e(b)) < 1e-12
di "test_nwergm_tiesattr PASSED"
