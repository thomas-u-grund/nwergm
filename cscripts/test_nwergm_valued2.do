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

* nwergm valued, second part: the native evaluator and sampler, the operator terms B, Sum, Prod, Exp, Log, cdf, the continuous reference
* measures, constraints, simulation and goodness of fit. Part 1: statistics of the operator terms equal R's summary() (cscripts/ref/valued2_stats_ref.R).
nwclear
quietly import delimited using "cscripts/ref/valued/dir.csv", clear varnames(1)
mata: st_matrix("A", st_data(., .))
quietly import delimited using "cscripts/ref/valued/und.csv", clear varnames(1)
mata: st_matrix("B", st_data(., .))
quietly import delimited using "cscripts/ref/valued/cov.csv", clear varnames(1)
mata: st_matrix("Cv", st_data(., .))
quietly import delimited using "cscripts/ref/valued/x.csv", clear varnames(1)
quietly nwset, mat(A) directed name(wd) nooutput
quietly nwset, mat(B) undirected name(wu) nooutput
quietly nwset, mat(Cv) undirected name(cov) nooutput
preserve
quietly import delimited using "cscripts/ref/valued/stats2.csv", clear varnames(1)
quietly count
local N = r(N)
forvalues r = 1/`N' {
	local m`r' = model[`r']
	local t`r' = term[`r']
	local rn`r' = rname[`r']
	local v`r' = value[`r']
}
restore
local nchk = 0
local bad = 0
local r = 1
while `r' <= `N' {
	local r2 = `r'
	local go = 1
	while `go' {
		local nx = `r2' + 1
		if `nx' > `N' local go = 0
		else if "`m`nx''" != "`m`r''" | `"`t`nx''"' != `"`t`r''"' local go = 0
		else local r2 = `nx'
	}
	local net = cond("`m`r''" == "dir", "wd", "wu")
	quietly nwergm valued `net', terms(`t`r'') summary
	matrix S = e(stats)
	assert colsof(S) == `r2' - `r' + 1
	forvalues c = 1/`=colsof(S)' {
		local ix = `r' + `c' - 1
		local want = `v`ix''
		local tol = 1e-6 * max(1, abs(`want'))
		if abs(S[1,`c'] - `want') >= `tol' {
			di as err "MISMATCH `m`r'' `t`r'' col `c': nwergm " S[1,`c'] " R `want'"
			local ++bad
		}
		mata: st_local("cn", ergm_vd_cleannames(st_local("rn`ix'")))
		local mine : word `c' of `: colnames S'
		if "`mine'" != "`cn'" & !regexm("`rn`ix''", "edgecov") {
			di as err "NAME `m`r'' `t`r'' col `c': nwergm `mine' R `cn'"
			local ++bad
		}
		local ++nchk
	}
	local r = `r2' + 1
}
assert `bad' == 0
di "checked `nchk' operator statistics against R"
di "test_nwergm_valued2 part 1 done"

* Part 2: Monte Carlo maximum likelihood against R ergm 4.12.0 + ergm.count (cscripts/ref/valued2_fit_ref.R): a network of 36 nodes, binary terms
* of the nonzero network, an operator term, the continuous references StdNormal and Unif, and the blockdiag constraint. The estimates must agree
* within the Monte Carlo error of both programs, the standard errors within 30 percent.
foreach nm in big bnon std unif blk op {
	preserve
	quietly import delimited using "cscripts/ref/valued/fit2_`nm'.csv", clear varnames(1)
	mata: st_matrix("F_`nm'", st_data(., .))
	restore
}
quietly nwset, mat(F_big) directed name(fbig) nooutput
quietly nwset, mat(F_bnon) directed name(fbnon) nooutput
quietly nwset, mat(F_std) directed name(fstd) nooutput
quietly nwset, mat(F_unif) directed name(funif) nooutput
quietly nwset, mat(F_blk) undirected name(fblk) nooutput
quietly nwset, mat(F_op) directed name(fop) nooutput
quietly import delimited using "cscripts/ref/valued/x2.csv", clear varnames(1)
preserve
quietly import delimited using "cscripts/ref/valued/fits2.csv", clear varnames(1)
local nr = _N
forvalues r = 1/`nr' {
	local fn`r' = name[`r']
	local fc`r' = coef[`r']
	local fs`r' = se[`r']
}
restore
forvalues r = 1/`nr' {
	global vd_fn`r' "`fn`r''"
	global vd_fc`r' "`fc`r''"
	global vd_fs`r' "`fs`r''"
}
capture program drop vd_cmp
program vd_cmp
	args key nr
	local k = 0
	forvalues r = 1/`nr' {
		if "${vd_fn`r'}" == "`key'" {
			local ++k
			local b = e(b)[1, `k']
			local s = sqrt(e(V)[`k', `k'])
			di "  `key' coefficient `k': nwergm " %8.4f `b' " (se " %6.4f `s' ")   R " %8.4f ${vd_fc`r'} " (se " %6.4f ${vd_fs`r'} ")"
			assert abs(`b' - ${vd_fc`r'}) < .5 * ${vd_fs`r'} + .02
			assert abs(`s' / ${vd_fs`r'} - 1) < .3
		}
	}
	assert `k' == colsof(e(b))
end
timer clear 1
timer on 1
nwergm valued fbig, terms(sum nonzero mutual nodeocov(x)) reference(poisson) seed(1) nolog samplesize(3000)
timer off 1
assert e(converged) == 1
vd_cmp big `nr'
quietly timer list 1
di "  36-node fit: " r(t1) " seconds"
nwergm valued fbnon, terms(sum B(mutual, nonzero) B(ttriple, nonzero)) reference(poisson) seed(2) nolog
assert e(converged) == 1
vd_cmp bnon `nr'
nwergm valued fstd, terms(sum mutual(product) nodecov(x)) reference(stdnormal) seed(3) nolog
assert e(converged) == 1
vd_cmp std `nr'
nwergm valued funif, terms(sum mutual(product)) reference(unif 0 3) seed(4) nolog
assert e(converged) == 1
vd_cmp unif `nr'
nwergm valued fblk, terms(sum nonzero) reference(poisson) blockdiag(b) seed(5) nolog
assert e(converged) == 1
vd_cmp blk `nr'
nwergm valued fop, terms(sum Sum(nonzero atleast(3), tot, sum)) reference(poisson) seed(6) nolog
assert e(converged) == 1
vd_cmp op `nr'
di "test_nwergm_valued2 part 2 done"

* Part 3: goodness of fit against R gof() (observed values equal, simulated means within Monte Carlo error)
preserve
quietly import delimited using "cscripts/ref/valued/gof2_big.csv", clear varnames(1)
quietly count
local ng = r(N)
forvalues r = 1/`ng' {
	local gk`r' = kind[`r']
	local go`r' = obs[`r']
	local gmn`r' = mean[`r']
}
restore
nwergm valued fbig, terms(sum nonzero mutual nodeocov(x)) reference(poisson) seed(7) nolog samplesize(2000) gof gofsims(200)
matrix GM = e(gof_model)
matrix GC = e(gof_cdf)
assert rowsof(GM) == 4
local k = 0
forvalues r = 1/`ng' {
	if "`gk`r''" == "model" {
		local ++k
		assert abs(GM[`k', 1] - `go`r'') < 1e-6
		assert abs(GM[`k', 3] - `gmn`r'') < (GM[`k', 4] - GM[`k', 2]) / 10 + 1e-8
		assert GM[`k', 5] >= 0 & GM[`k', 5] <= 1
	}
}
assert `k' == 4
local k = 0
forvalues r = 1/`ng' {
	if "`gk`r''" == "cdf" {
		local ++k
		assert abs(GC[`k', 1] - `go`r'') < 1e-6
		assert abs(GC[`k', 3] - `gmn`r'') < (GC[`k', 4] - GC[`k', 2]) / 10 + 1
	}
}
assert `k' == rowsof(GC)
di "  gof: " rowsof(GC) " cdf rows agree with R"

* Part 4: simulation. The model sum + nonzero with a Poisson reference is dyad independent, so the means of the simulated statistics are known
nwergm valued fbig, terms(sum nonzero) reference(poisson) coef(0.2 -0.3) simulate(300) seed(8) nolog
matrix SM = e(simstats)
assert rowsof(SM) == 300 & colsof(SM) == 2
local lam = exp(0.2)
local Z = 1 + exp(-0.3) * (exp(`lam') - 1)
local Ey = exp(-0.3) * `lam' * exp(`lam') / `Z'
local Enz = exp(-0.3) * (exp(`lam') - 1) / `Z'
local nd = 36 * 35
mata: SMm = st_matrix("SM"); st_numscalar("__m1", mean(SMm[., 1])); st_numscalar("__s1", sqrt(variance(SMm[., 1]) / rows(SMm))); st_numscalar("__m2", mean(SMm[., 2])); st_numscalar("__s2", sqrt(variance(SMm[., 2]) / rows(SMm)))
di "  simulated mean of sum " scalar(__m1) " expected " `nd' * `Ey' ", nonzero " scalar(__m2) " expected " `nd' * `Enz'
assert abs(scalar(__m1) - `nd' * `Ey') < 5 * scalar(__s1)
assert abs(scalar(__m2) - `nd' * `Enz') < 5 * scalar(__s2)
* the simulated networks themselves: saved with saving()
nwergm valued fbig, terms(sum nonzero) reference(poisson) coef(0.2 -0.3) simulate(5) saving(simnet) seed(9) nolog
forvalues r = 1/5 {
	quietly nwdrop simnet`r'
}
* continuous reference: the simulated network has non-integer values
nwergm valued fstd, terms(sum mutual(product)) reference(stdnormal) coef(0.3 0.1) simulate(3) saving(simstd) seed(10) nolog
quietly nwtomata simstd1, mat(SD)
mata: st_numscalar("__fr", max(abs(SD - round(SD))))
assert scalar(__fr) > .01
forvalues r = 1/3 {
	quietly nwdrop simstd`r'
}

* Part 5: constraints. For the dyad-independent model sum with a Poisson reference the estimate is the log of the mean tie value of the free dyads
mata: Fb = st_matrix("F_big"); Fr = (runiform(rows(Fb), rows(Fb)) :< .5); Fr = Fr :* (J(rows(Fb), rows(Fb), 1) - I(rows(Fb))); st_matrix("FREE", Fr); st_numscalar("__lm", sum(Fb :* Fr) / sum(Fr)); st_numscalar("__nf", sum(Fr))
quietly nwset, mat(FREE) directed name(freeset) nooutput
nwergm valued fbig, terms(sum) reference(poisson) fixallbut(freeset) seed(11) nolog samplesize(4000)
local se = sqrt(e(V)[1, 1])
di "  fixallbut: " e(b)[1, 1] " expected " ln(scalar(__lm)) " (se " `se' ")"
assert abs(e(b)[1, 1] - ln(scalar(__lm))) < 4 * `se'
mata: st_matrix("FIX", J(36, 36, 1) - st_matrix("FREE") - I(36))
quietly nwset, mat(FIX) directed name(fixset) nooutput
nwergm valued fbig, terms(sum) reference(poisson) fixed(fixset) seed(12) nolog samplesize(4000)
assert abs(e(b)[1, 1] - ln(scalar(__lm))) < 4 * sqrt(e(V)[1, 1])
* the statistic is that of the whole network, also with fixed dyads
nwergm valued fbig, terms(sum) fixallbut(freeset) summary
mata: st_numscalar("__tot", sum(st_matrix("F_big")))
assert e(stats)[1, 1] == scalar(__tot)
* error paths
capture nwergm valued fbig, terms(sum) fixallbut(fop) summary
assert _rc == 198
capture nwergm valued fbig, terms(Exp(sum)) reference(poisson) summary
assert _rc == 0
capture nwergm valued fbig, terms(Sum(sum)) summary
assert _rc == 198
capture nwergm valued fbig, terms(B(mutual)) summary
assert _rc == 198
capture nwergm valued fblk, terms(B(mutual, nonzero)) summary
assert _rc == 198
capture nwergm valued fbig, terms(sum) reference(unif 3 1) summary
assert _rc == 198
capture nwergm valued fbig, terms(sum) coef(1 2 3) simulate(2)
assert _rc == 198
capture nwergm valued fbig, terms(sum) coef(1)
assert _rc == 198
di "test_nwergm_valued2 PASSED"
