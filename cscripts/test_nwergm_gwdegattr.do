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

* structural(gwdegree(decay=# fixed attr=)), gwodegree, gwidegree: degree terms by attribute class (R ergm 4.12.0, cscripts/ref/gwdegattr_ref.R).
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
		if (!__nwergm_last_G.directed & j < i) continue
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
matrix MU = MA
forvalues i = 1/30 {
	forvalues j = 1/30 {
		if `j' > `i' matrix MU[`j',`i'] = MA[`i',`j']
	}
}
import delimited using "cscripts/tta_g.csv", clear varnames(1)

* directed: gwodegree(0.7) and gwidegree(0.4) by class
mata: __nwergm_last_M = ErgmModel()
mata: __nwergm_last_M.init()
mata: __nwergm_last_G = ErgmGraph()
mata: tt_fill(__nwergm_last_G, st_matrix("MA"), 1)
qui _nwergm_struct y, terms(gwodegree(decay=0.7 fixed attr=g) gwidegree(decay=0.4 fixed attr=g)) nodes(30) directed(true)
mata: st_matrix("S", __nwergm_last_M.full_statistic(__nwergm_last_G))
local want "25.83114 12.94872 15.20643 20.26941 10.40972 11.14256"
forvalues j = 1/6 {
	local w : word `j' of `want'
	assert abs(S[1,`j'] - `w') < 1e-4
}
mata: st_numscalar("md", tt_brute())
di "directed brute-force max difference: " scalar(md)
assert scalar(md) >= 0 & scalar(md) < 1e-9

* undirected: gwdegree(0.5)
mata: __nwergm_last_M = ErgmModel()
mata: __nwergm_last_M.init()
mata: __nwergm_last_G = ErgmGraph()
mata: tt_fill(__nwergm_last_G, st_matrix("MU"), 0)
qui _nwergm_struct y, terms(gwdegree(decay=0.5 fixed attr=g)) nodes(30) directed(false)
mata: st_matrix("S", __nwergm_last_M.full_statistic(__nwergm_last_G))
local want "23.00185 11.19692 12.97893"
forvalues j = 1/3 {
	local w : word `j' of `want'
	assert abs(S[1,`j'] - `w') < 1e-4
}
mata: st_numscalar("md", tt_brute())
di "undirected brute-force max difference: " scalar(md)
assert scalar(md) >= 0 & scalar(md) < 1e-9
nwset, mat(MU) undirected name(y) nooutput
* without attr= gwdegree is the option of nwergm of the same name, also when written inside structural() (1.19.0)
quietly nwergm y, edges gwdegree(0.5) method(mple)
matrix __bo = e(b)
quietly nwergm y, edges structural(gwdegree(decay=0.5 fixed)) method(mple)
assert mreldif(__bo, e(b)) < 1e-12

* mutual(by=, same= diff) with levels= and keep= (R: mutual.by.g.1/.3 = 12 7; keep = positions 2 3 -> 9 7; same diff levels 2 3 -> 1 1; keep 1 3 -> 2 1)
capture program drop mk_chk
program mk_chk
	args terms want
	mata: __nwergm_last_M = ErgmModel()
	mata: __nwergm_last_M.init()
	mata: __nwergm_last_G = ErgmGraph()
	mata: tt_fill(__nwergm_last_G, st_matrix("MA"), 1)
	qui _nwergm_struct y, terms(`terms') nodes(30) directed(true)
	mata: st_matrix("S", __nwergm_last_M.full_statistic(__nwergm_last_G))
	assert colsof(S) == `: word count `want''
	forvalues j = 1/`=colsof(S)' {
		assert S[1,`j'] == `: word `j' of `want''
	}
end
nwset, mat(MA) directed name(yd) nooutput
mk_chk "mutual(by=g)" "12 9 7"
mk_chk "mutual(by=g levels=1 3)" "12 7"
mk_chk "mutual(by=g keep=2 3)" "9 7"
mk_chk "mutual(same=g diff levels=2 3)" "1 1"
mk_chk "mutual(same=g diff keep=1 3)" "2 1"
di "test_nwergm_gwdegattr PASSED"
