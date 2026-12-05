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

* hamweight(): weighted Hamming distance, sum of w_ij |y_ij - x_ij| (R ergm 4.12.0: hamming(x, cov = w, attrname = "w");
* dyads that carry no weight count 0, as R's defaultweight). Reference script: cscripts/ref/ham_ref.R, MPLE of edges + weighted hamming:
* edges -1.968639 (se .155559), hamming -0.229208 (se .080609).
nwclear
clear
foreach m in A X W {
	import delimited using "cscripts/ham_`m'.csv", clear varnames(1)
	mkmat *, matrix(M`m')
	clear
}
nwset, mat(MA) undirected name(y) nooutput
nwset, mat(MX) undirected name(x) nooutput
nwset, mat(MW) undirected name(w) nooutput
quietly nwergm y, edges hamming(x) hamweight(w) method(mple)
matrix b = e(b)
matrix V = e(V)
di "b: " b[1,1] " " b[1,2] "  se: " sqrt(V[1,1]) " " sqrt(V[2,2])
assert abs(b[1,1] - (-1.968639)) < 1e-4
assert abs(b[1,2] - (-0.229208)) < 1e-4
assert abs(sqrt(V[1,1]) - .155559) < 1e-4
assert abs(sqrt(V[2,2]) - .080609) < 1e-4
* without weights the plain Hamming term still works and is unchanged
quietly nwergm y, edges hamming(x) method(mple)
assert e(converged) == 1
di "test_nwergm_hamweight PASSED"
