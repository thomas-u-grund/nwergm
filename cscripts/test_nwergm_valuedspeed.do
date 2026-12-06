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

* nwergm valued, speed: (1) the faster change statistics (covariance terms in constant time, weights terms with the maximum count, log-factorial
* table, no register recomputation without operators) leave a serial fit unchanged: the coefficients are those of the earlier implementation
* for the same seed (a network of 30 nodes, samplesize below 400 so that the sample-size schedule is not involved); (2) parallel(#) gives estimates
* that agree with the serial fit within Monte Carlo error, also for simulate and gof.
nwclear
clear
set seed 12345
mata:
n = 30
A = rpoisson(n, n, 0.3)
for (i=1; i<=n; i++) for (j=1; j<i; j++) if (runiform(1, 1) < 0.5) A[i,j] = A[j,i]
_diag(A, 0)
st_matrix("A", A)
end
quietly nwset, mat(A) directed name(g) nooutput

* (1) regression numbers of the earlier implementation
nwergm valued g, terms(sum nonzero mutual nodeicovar(center sqrt) nodeocovar(center) cyclicalweights) seed(7) samplesize(300) nolog
matrix B = e(b)
local want "-1.63729425 -0.40159205 2.62436667 -0.40287206 -0.55198471 -0.07552606"
forvalues k = 1/6 {
	local w : word `k' of `want'
	assert abs(B[1, `k'] - `w') < 1e-7
}
di "  serial fit equals the earlier implementation"

* (2) parallel chains
nwergm valued g, terms(sum nonzero mutual nodeicovar) seed(7) samplesize(1000) nolog
matrix Bs = e(b)
matrix Vs = e(V)
nwergm valued g, terms(sum nonzero mutual nodeicovar) seed(7) samplesize(1000) nolog parallel(4)
matrix Bp = e(b)
forvalues k = 1/4 {
	local d = abs(Bp[1, `k'] - Bs[1, `k'])
	local se = sqrt(Vs[`k', `k'])
	di "  coefficient `k': serial " %8.4f Bs[1, `k'] "  parallel " %8.4f Bp[1, `k'] "  se " %6.4f `se'
	assert `d' < 1.5 * `se'
}
nwergm valued g, terms(sum nonzero mutual) coef(-1.5 -0.3 2.5) simulate(200) seed(3) nolog
matrix S1 = e(simstats)
nwergm valued g, terms(sum nonzero mutual) coef(-1.5 -0.3 2.5) simulate(200) seed(3) nolog parallel(4)
matrix S2 = e(simstats)
mata: s1 = mean(st_matrix("S1")); s2 = mean(st_matrix("S2")); sd = sqrt(diagonal(variance(st_matrix("S1")))'); st_local("bad", strofreal(max(abs(s1 - s2) :/ (sd :/ sqrt(200) * 4)) > 1))
assert `bad' == 0
di "  parallel simulation agrees with the serial one"
nwergm valued g, terms(sum nonzero mutual) coef(-1.5 -0.3 2.5) gof gofsims(60) seed(4) nolog parallel(3)
di "test_nwergm_valuedspeed PASSED"
