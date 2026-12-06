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

* godfather(): statistics after a list of changes, as R ergm.godfather(y ~ ..., changes = list of (tail, head) matrices, one per time):
* the reference values are those of R ergm 4.12.0 (cscripts/ref/godfather_ref.R) and equal a direct computation.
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
import delimited using "cscripts/gf_changes.csv", clear varnames(1)
mkmat time tail head, matrix(CH)
import delimited using "cscripts/tta_g.csv", clear varnames(1)
nwset, mat(MU) undirected name(y) nooutput
nwergm y, edges triangle nodematch(g) method(mple) godfather(CH)
matrix S = e(godfather)
matrix T = e(godfather_time)
matlist S
assert rowsof(S) == 7
assert T[1,1] == 1 & T[7,1] == 7
* after k changes: edges, triangle, nodematch.g (R ergm.godfather)
local want "68 17 12  69 20 12  70 20 13  71 20 14  72 21 14  73 21 14  74 23 14"
local ie = colnumb(S, "edges")
local it = colnumb(S, "triangle")
local im = colnumb(S, "nodematch_g")
forvalues k = 1/7 {
	assert S[`k', `ie'] == real(word("`want'", 3*`k'-2))
	assert S[`k', `it'] == real(word("`want'", 3*`k'-1))
	assert S[`k', `im'] == real(word("`want'", 3*`k'))
}
* a fourth column sets the dyad instead of toggling it: setting the dyads of changes 1 and 2 to 1 and 0
matrix CH4 = (1, 1, 9, 1 \ 2, 2, 10, 0 \ 3, 1, 9, 1)
nwergm y, edges method(mple) godfather(CH4)
matrix S4 = e(godfather)
assert S4[1,1] == 68 & S4[2,1] == 68 & S4[3,1] == 68
capture nwergm y, edges method(mple) godfather(nosuchmatrix)
assert _rc != 0
di "test_nwergm_godfather PASSED"
