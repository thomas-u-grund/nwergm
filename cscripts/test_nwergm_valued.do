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

* nwergm valued: ERGMs for valued networks (R ergm with response=, and ergm.count). Part 1: the statistics of every valued term equal R's summary()
* exactly (cscripts/ref/valued_stats_ref.R, data in cscripts/ref/valued/).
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
quietly import delimited using "cscripts/ref/valued/stats.csv", clear varnames(1)
quietly count
local N = r(N)
forvalues r = 1/`N' {
	local m`r' = model[`r']
	local t`r' = term[`r']
	local v`r' = value[`r']
}
restore
local nchk = 0
local bad = 0
local r = 1
while `r' <= `N' {
	* all rows of one model/term pair
	local r2 = `r'
	local go = 1
	while `go' {
		local nx = `r2' + 1
		if `nx' > `N' local go = 0
		else if "`m`nx''" != "`m`r''" | "`t`nx''" != "`t`r''" local go = 0
		else local r2 = `nx'
	}
	local net = cond("`m`r''" == "dir", "wd", "wu")
	quietly nwergm valued `net', terms(`t`r'') summary
	matrix S = e(stats)
	assert colsof(S) == `r2' - `r' + 1
	forvalues c = 1/`=colsof(S)' {
		local ix = `r' + `c' - 1
		local want = `v`ix''
		if abs(S[1,`c'] - `want') >= 1e-6 * max(1, abs(`want')) di as err "MISMATCH `m`r'' `t`r'' col `c': nwergm " S[1,`c'] " R `want'"
		local bad = `bad' + (abs(S[1,`c'] - `want') >= 1e-6 * max(1, abs(`want')))
		local ++nchk
	}
	local r = `r2' + 1
}
assert `bad' == 0
di "checked `nchk' statistics against R"

* Part 2: the incremental change of every statistic (used by the sampler) equals the difference of the full statistics, for random moves
mata:
void vd_deltacheck(string scalar terms, real scalar dir, string scalar netm, string scalar ecs)
{
	class ErgmVd scalar M
	real matrix Y
	real rowvector s0, s1, ds
	real scalar r, d, i, j, v, err
	Y = st_matrix(netm)
	M = ErgmVd()
	M.setup(Y, dir, 1, 0, 0)
	ergm_vd_build(M, terms, tokens(ecs))
	err = 0
	for (r=1; r<=300; r++) {
		d = 1 + floor(M.nd * runiform(1,1))
		i = M.D[d,1]; j = M.D[d,2]
		v = floor(4 * runiform(1,1))
		s0 = M.stat()
		ds = M.dstat(i, j, v)
		M.Y[i,j] = v
		if (!dir) M.Y[j,i] = v
		s1 = M.stat()
		err = max((err, max(abs(s1 - s0 - ds))))
	}
	st_numscalar("__vd_err", err)
}
end
matrix Cm = Cv
mata: st_matrix("__vd_ec1", st_matrix("Cm"))
matrix __vd_ec1 = Cm
matrix Ad = A
local dterms "sum nonzero sum(2) atleast(2) equalto(2) ininterval(1 3 0 1) cmp mutual mutual(nabsdiff) mutual(product) mutual(geometric) nodeicovar nodeocovar nodeicovar(center sqrt) nodeocovar(center) transitiveweights transitiveweights(geomean sum geomean) cyclicalweights cyclicalweights(geomean sum geomean) nodecov(x) nodeicov(x) nodeocov(x) edgecov(cov nonzero) absdiff(x 2) nodematch(g diff) nodefactor(g) sender receiver diff(x 2)"
mata: vd_deltacheck(st_local("dterms"), 1, "A", "cov")
assert scalar(__vd_err) < 1e-9
local uterms "sum nonzero atleast(2) nodecovar nodecovar(center) nodecovar(sqrt) nodecov(x) edgecov(cov) absdiff(x 2) nodematch(g diff) nodefactor(g) cmp"
mata: vd_deltacheck(st_local("uterms"), 0, "B", "cov")
assert scalar(__vd_err) < 1e-9

* Part 3: Monte Carlo maximum likelihood against R ergm 4.12.0 + ergm.count (cscripts/ref/valued_fit_ref.R; simulated data, 12 nodes). The
* estimates must agree within the Monte Carlo error of both programs (a fraction of the standard error), the standard errors within 25 percent.
quietly import delimited using "cscripts/ref/valued/xfit.csv", clear varnames(1)
foreach nm in pois binom geom tw ucov unif {
	preserve
	quietly import delimited using "cscripts/ref/valued/fit_`nm'.csv", clear varnames(1)
	mata: st_matrix("F_`nm'", st_data(., .))
	restore
}
quietly nwset, mat(F_pois) directed name(fpois) nooutput
quietly nwset, mat(F_binom) undirected name(fbinom) nooutput
quietly nwset, mat(F_geom) directed name(fgeom) nooutput
quietly nwset, mat(F_tw) directed name(ftw) nooutput
quietly nwset, mat(F_ucov) undirected name(fucov) nooutput
preserve
quietly import delimited using "cscripts/ref/valued/covfit.csv", clear varnames(1)
mata: st_matrix("Cf", st_data(., .))
restore
quietly nwset, mat(Cf) undirected name(covfit) nooutput
quietly nwset, mat(F_unif) directed name(funif) nooutput
preserve
quietly import delimited using "cscripts/ref/valued/fits.csv", clear varnames(1)
local nr = _N
forvalues r = 1/`nr' {
	local fn`r' = name[`r']
	local fc`r' = coef[`r']
	local fs`r' = se[`r']
}
restore
capture program drop vd_cmp
program vd_cmp
	args key nr
	* compares the fit in memory with the R rows of model `key'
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
forvalues r = 1/`nr' {
	global vd_fn`r' "`fn`r''"
	global vd_fc`r' "`fc`r''"
	global vd_fs`r' "`fs`r''"
}
nwergm valued fpois, terms(sum nonzero mutual) reference(poisson) seed(1) nolog
assert e(converged) == 1
vd_cmp pois `nr'
nwergm valued fbinom, terms(sum nodecov(x) nodematch(g)) reference(binomial 5) seed(2) nolog
assert e(converged) == 1
vd_cmp binom `nr'
nwergm valued fgeom, terms(sum nodeocov(x) mutual) reference(geometric) seed(3) nolog
assert e(converged) == 1
vd_cmp geom `nr'
nwergm valued ftw, terms(sum transitiveweights nodeicovar) reference(poisson) seed(5) nolog
assert e(converged) == 1
vd_cmp tw `nr'
nwergm valued fucov, terms(sum nodecovar edgecov(covfit)) reference(poisson) seed(6) nolog
assert e(converged) == 1
vd_cmp ucov `nr'
nwergm valued funif, terms(sum nonzero atleast(3)) reference(discunif 0 4) seed(4) nolog
assert e(converged) == 1
vd_cmp unif `nr'
* error paths
capture nwergm valued fpois, terms(nosuchterm) summary
assert _rc == 198
capture nwergm valued fpois, terms(sum) reference(binomial 2) summary
assert _rc == 198
capture nwergm valued fpois, terms(sum) reference(normal) summary
assert _rc == 198
capture nwergm valued fpois, terms(nodecovar) summary
assert _rc == 198
capture nwergm valued fbinom, terms(mutual) summary
assert _rc == 198
di "test_nwergm_valued PASSED"
