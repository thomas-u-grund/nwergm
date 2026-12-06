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

* nwergm valued: undirected transitiveweights and cyclicalweights, two-mode (bipartite) networks, missing ties and offsets.
* Part 1: statistics equal R's summary() (ref/valued_y1_ref.R). Part 2: fits against R ergm 4.12.0 / ergm.count (within Monte Carlo error).
* Part 3: simulation and goodness of fit for each case.
nwclear
quietly import delimited using "cscripts/ref/valued/und.csv", clear varnames(1)
mata: st_matrix("U", st_data(., .))
quietly import delimited using "cscripts/ref/valued/y1_bip.csv", clear varnames(1)
mata: st_matrix("Bm", st_data(., .))
quietly nwset, mat(U) undirected name(wu) nooutput
matrix BmT = Bm'
quietly nwset, mat(BmT) bipartite name(wb) nooutput
_nwsyntax wb, max(1)
assert "`is2mode'" == "true"
mata: st_local("n1", strofreal(sum(strtoreal(`netobj'->get_modes()) :== 1)))
assert `n1' == rowsof(Bm)
preserve
quietly import delimited using "cscripts/ref/valued/y1_stats.csv", clear varnames(1)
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
foreach mod in und bip {
	if "`mod'" == "und" quietly import delimited using "cscripts/ref/valued/x.csv", clear varnames(1)
	else quietly import delimited using "cscripts/ref/valued/y1_xb.csv", clear varnames(1)
	local net = cond("`mod'" == "und", "wu", "wb")
	local r = 1
	while `r' <= `N' {
		if "`m`r''" != "`mod'" {
			local ++r
			continue
		}
		local r2 = `r'
		local go = 1
		while `go' {
			local nx = `r2' + 1
			if `nx' > `N' local go = 0
			else if "`m`nx''" != "`m`r''" | `"`t`nx''"' != `"`t`r''"' local go = 0
			else local r2 = `nx'
		}
		local tt `"`t`r''"'
		quietly nwergm valued `net', terms(`tt') summary
		matrix S = e(stats)
		assert colsof(S) == `r2' - `r' + 1
		forvalues c = 1/`=colsof(S)' {
			local ix = `r' + `c' - 1
			local want = `v`ix''
			local tol = 1e-6 * max(1, abs(`want'))
			if abs(S[1,`c'] - `want') >= `tol' {
				di as err "MISMATCH `mod' `t`r'' col `c': nwergm " S[1,`c'] " R `want'"
				local ++bad
			}
			local rnm "`rn`ix''"
			if regexm("`rnm'", "^(transitive|cyclical)weights[.]") {
				local rnm = subinstr(subinstr(subinstr("`rnm'", "transitiveweights", "transwt", 1), "cyclicalweights", "cyclwt", 1), "geomean", "gm", .)
			}
			mata: st_local("cn", ergm_vd_cleannames(st_local("rnm")))
			local mine : word `c' of `: colnames S'
			if "`mine'" != "`cn'" {
				di as err "NAME `mod' `t`r'' col `c': nwergm `mine' R `cn'"
				local ++bad
			}
			local ++nchk
		}
		local r = `r2' + 1
	}
}
assert `bad' == 0
di "checked `nchk' statistics against R"
di "test_nwergm_valued_y1 part 1 done"

* Part 2: fits against R. Data simulated in R from the stated model; missing ties are NA. The estimates must agree within the Monte Carlo
* error of both programs (half an R standard error plus 0.02), the standard errors within 30 percent; offsets equal their value exactly.
foreach nm in miss missu off bip bipmiss tw {
	quietly import delimited using "cscripts/ref/valued/y1_fit_`nm'.csv", clear varnames(1) stringcols(_all)
	foreach v of varlist * {
		quietly replace `v' = "" if `v' == "NA"
		quietly destring `v', replace
	}
	mata: st_matrix("F_`nm'", st_data(., .))
}
quietly nwset, mat(F_miss) directed name(fmiss) nooutput
quietly nwset, mat(F_missu) undirected name(fmissu) nooutput
quietly nwset, mat(F_off) directed name(foff) nooutput
quietly nwset, mat(F_tw) undirected name(ftw) nooutput
* two-mode networks: the matrix of the file has the first mode in rows; nwset's bipartite option takes the transpose
matrix F_bipT = F_bip'
quietly nwset, mat(F_bipT) bipartite name(fbip) nooutput
matrix F_bipmT = F_bipmiss'
quietly nwset, mat(F_bipmT) bipartite name(fbipm) nooutput
quietly import delimited using "cscripts/ref/valued/y1_fit_x.csv", clear varnames(1)
preserve
local nr = 0
foreach nm in miss missu off bip bipmiss tw {
	quietly import delimited using "cscripts/ref/valued/y1_fits_`nm'.csv", clear varnames(1)
	forvalues r = 1/`=_N' {
		local ++nr
		local fn`nr' = name[`r']
		local fc`nr' = coef[`r']
		local fs`nr' = se[`r']
	}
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
			if ${vd_fs`r'} == 0 assert abs(`b' - ${vd_fc`r'}) < 1e-6 & `s' == 0
			else {
				assert abs(`b' - ${vd_fc`r'}) < .5 * ${vd_fs`r'} + .02
				assert abs(`s' / ${vd_fs`r'} - 1) < .3
			}
		}
	}
	assert `k' == colsof(e(b))
end
* missing ties, directed and undirected
nwergm valued fmiss, terms(sum nonzero mutual) reference(poisson) seed(1) nolog samplesize(3000)
assert e(converged) == 1 & e(nmissing) > 0
vd_cmp miss `nr'
nwergm valued fmissu, terms(sum nonzero nodecov(x)) reference(poisson) seed(2) nolog samplesize(3000)
assert e(converged) == 1 & e(nmissing) > 0
vd_cmp missu `nr'
* offsets
nwergm valued foff, terms(sum nonzero nodeocov(x) mutual) reference(poisson) offset(nonzero -0.3) seed(3) nolog samplesize(3000)
assert e(converged) == 1
vd_cmp off `nr'
* two-mode networks
nwergm valued fbip, terms(sum nonzero b1cov(x) b2cov(x) b1factor(g)) reference(poisson) seed(4) nolog samplesize(3000)
assert e(converged) == 1 & "`e(twomode)'" == "true"
vd_cmp bip `nr'
nwergm valued fbipm, terms(sum nonzero b1cov(x) b2cov(x)) reference(poisson) offset(nonzero -0.3) seed(5) nolog samplesize(3000)
assert e(converged) == 1 & e(nmissing) == 12
vd_cmp bipmiss `nr'
* undirected transitiveweights
nwergm valued ftw, terms(sum nonzero transitiveweights) reference(poisson) seed(6) nolog samplesize(3000)
assert e(converged) == 1
vd_cmp tw `nr'
di "test_nwergm_valued_y1 part 2 done"

* Part 3: simulation, goodness of fit and exact checks for each case
* (a) the statistics tracked by the sampler equal the statistics evaluated on the simulated networks (change statistics against full evaluation)
quietly import delimited using "cscripts/ref/valued/y1_xb.csv", clear varnames(1)
capture program drop vd_trackcheck
program vd_trackcheck
	args net terms scale
	quietly nwergm valued `net', terms(`terms') summary
	local p = colsof(e(stats))
	local cf ""
	forvalues c = 1/`p' {
		local cf "`cf' `scale'"
	}
	nwergm valued `net', terms(`terms') coef(`cf') simulate(4) saving(trk) seed(11) nolog burnin(2000) interval(300)
	matrix SM = e(simstats)
	forvalues r = 1/4 {
		quietly nwergm valued trk`r', terms(`terms') summary
		matrix S = e(stats)
		forvalues c = 1/`=colsof(S)' {
			assert abs(S[1,`c'] - SM[`r',`c']) < 1e-6
		}
		quietly nwdrop trk`r'
	}
	di "  tracked statistics equal the evaluated ones (`p' statistics): `terms'"
end
vd_trackcheck wu "sum transitiveweights cyclicalweights(geomean sum geomean)" 0.02
vd_trackcheck wu "sum nonzero transitiveweights(geomean max geomean) nodecovar" 0.02
* nwset replaces the data in memory: read the node variables again
quietly import delimited using "cscripts/ref/valued/y1_xb.csv", clear varnames(1)
vd_trackcheck wb "sum nonzero b1cov(x) b2cov(x) b1factor(g) b2factor(g) nodemix(g) b1sociality" 0.03
quietly import delimited using "cscripts/ref/valued/y1_xb.csv", clear varnames(1)
vd_trackcheck wb "sum B(b1degree(1 2), nonzero) B(b2star(2), nonzero) atmost(0) edgecov(wb)" 0.03
* (b) missing ties: for the model sum with a Poisson reference the estimate is the log of the mean over the observed dyads
matrix Bn = Bm
matrix Bn[1,1] = .
matrix Bn[2,3] = .
matrix Bn[5,6] = .
matrix Bn[8,2] = .
matrix BnT = Bn'
quietly nwset, mat(BnT) bipartite name(wbn) nooutput
nwergm valued wbn, terms(sum) reference(poisson) seed(7) nolog samplesize(4000)
assert e(nmissing) == 4
mata: st_numscalar("__tot", sum(editmissing(st_matrix("Bn"), 0)))
local want = ln(scalar(__tot) / (48 - 4))
di "  sum with 4 missing dyads: " e(b)[1,1] " against ln(mean over observed dyads) = " `want'
assert abs(e(b)[1,1] - `want') < 3 * sqrt(e(V)[1,1]) + 0.01
* with an offset and a free coefficient: the free coefficient given the offset (dyad-independent: sum = y, nonzero = y > 0)
nwergm valued wb, terms(sum nonzero) reference(poisson) offset(nonzero -0.4) seed(8) nolog samplesize(4000)
assert abs(e(b)[1,2] + 0.4) < 1e-12 & e(V)[2,2] == 0 & e(V)[1,2] == 0
nwergm valued wb, terms(sum nonzero) reference(poisson) seed(8) nolog samplesize(4000)
quietly import delimited using "cscripts/ref/valued/y1_xb.csv", clear varnames(1)
* (c) simulation means: sum + nonzero, Poisson, two-mode (48 dyads)
nwergm valued wb, terms(sum nonzero) reference(poisson) coef(0.2 -0.3) simulate(300) seed(8) nolog
matrix SM = e(simstats)
local lam = exp(0.2)
local Z = 1 + exp(-0.3) * (exp(`lam') - 1)
local Ey = exp(-0.3) * `lam' * exp(`lam') / `Z'
local Enz = exp(-0.3) * (exp(`lam') - 1) / `Z'
mata: SMm = st_matrix("SM"); st_numscalar("__m1", mean(SMm[., 1])); st_numscalar("__s1", sqrt(variance(SMm[., 1]) / rows(SMm))); st_numscalar("__m2", mean(SMm[., 2])); st_numscalar("__s2", sqrt(variance(SMm[., 2]) / rows(SMm)))
di "  two-mode simulated mean of sum " scalar(__m1) " expected " 48 * `Ey' ", nonzero " scalar(__m2) " expected " 48 * `Enz'
assert abs(scalar(__m1) - 48 * `Ey') < 5 * scalar(__s1)
assert abs(scalar(__m2) - 48 * `Enz') < 5 * scalar(__s2)
* (d) goodness of fit in each case
nwergm valued wbn, terms(sum nonzero b1cov(x)) reference(poisson) seed(9) nolog gof gofsims(60)
assert rowsof(e(gof_model)) == 3 & rowsof(e(gof_cdf)) > 3
matrix GM = e(gof_model)
assert GM[1,1] == scalar(__tot)
nwergm valued wb, terms(sum nonzero b1cov(x)) reference(poisson) offset(nonzero -0.4) seed(9) nolog gof gofsims(60) simulate(3)
assert rowsof(e(gof_model)) == 3 & rowsof(e(simstats)) == 3
nwergm valued wu, terms(sum nonzero transitiveweights) reference(poisson) seed(9) nolog gof gofsims(60)
assert rowsof(e(gof_model)) == 3
di "test_nwergm_valued_y1 part 3 done"
di "PASS test_nwergm_valued_y1"
