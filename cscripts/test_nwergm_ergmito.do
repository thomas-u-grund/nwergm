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

* nwergm ergmito: exact likelihood of a sample of small networks (R ergmito idea: full enumeration of the 2^12 directed 4-node graphs).
* The R package ergmito 0.3 (ergmito(nets ~ edges + mutual)) gives -0.86496, 0.39484, se 0.19590, 0.40933, ll -150.8778; the values below are the
* exact optimum from a direct enumeration (cscripts/ref/ergmito_ref.R, 20 random networks, edges + mutual): b = -0.8649975, 0.3949938; se = 0.1959010, 0.4093212; ll = -150.8777
nwclear
forvalues t = 1/20 {
	quietly import delimited using "cscripts/ref/ergmito/ito_`t'.csv", clear varnames(1)
	mata: st_matrix("A", st_data(., .))
	quietly nwset, mat(A) directed name(i`t') nooutput
}
nwergm ergmito i1 i2 i3 i4 i5 i6 i7 i8 i9 i10 i11 i12 i13 i14 i15 i16 i17 i18 i19 i20, edges mutual nolog
assert e(converged) == 1 & e(T) == 20
assert abs(_b[edges] - (-.8649975)) < 1e-5
assert abs(_b[mutual] - .3949938) < 1e-5
assert abs(_se[edges] - .1959010) < 1e-4 & abs(_se[mutual] - .4093212) < 1e-4
assert abs(e(ll) - (-150.8777)) < 1e-3
* error paths
capture nwergm ergmito i1 i2, edges method(mple)
assert _rc == 198
di "test_nwergm_ergmito PASSED"
