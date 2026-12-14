* Missing dyads together with sample-space constraints, and starting values under degree bounds.
* Reference values are means over five seeds of ergm 4.12.0.
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_ergm.do
nwclear
nwwebuse lazega, nwclear
nwtomata lazega_fr, mat(A)
mata: A[1,2] = .
mata: A[3,5] = .
mata: A[10,11] = .
mata: A[1,40] = .
mata: A[40,2] = .
nwset, mat(A) name(miss)
capture drop blk
gen blk = cond(_n <= 35, 1, 2)

* degree bound (R: -2.232 / 1.178 with three of these dyads missing)
nwergm miss, edges mutual constraints(bd(maxout=30)) seed(1) nologlik
assert e(nmissing) == 5
assert abs(el(e(b),1,1) - (-2.232)) < 0.06
assert abs(el(e(b),1,2) - 1.175) < 0.12

* blocks, both forms (R: -2.161 / 0.917); the two dyads between the blocks are fixed, not sampled
foreach c in "blockdiag(blk)" "constraints(blockdiag(blk))" {
	nwergm miss, edges mutual `c' seed(1) nologlik
	assert e(nmissing) == 3
	assert abs(el(e(b),1,1) - (-2.161)) < 0.06
	assert abs(el(e(b),1,2) - 0.917) < 0.12
}

* constraints that fix counts stop with a message
foreach c in "constraints(edges)" "constraints(odegrees)" "constraints(idegrees)" "constraints(degreedist)" "fixdensity" {
	capture noisily nwergm miss, edges mutual `c' seed(1) nologlik
	assert _rc == 198
}

* degree bounds without missing dyads (R: the estimate of mutual is near 0.99)
nwergm lazega_fr, edges mutual constraints(bd(maxout=23)) seed(1) nologlik
assert e(converged) == 1
nwergm lazega_fr, edges mutual constraints(bd(maxout=23)) init(-2.2 1.2) seed(1) nologlik
assert e(converged) == 1
di "ALL TESTS PASSED"
