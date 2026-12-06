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

* nwergm valued: further covariate terms (nodemain, match, nodeifactor, nodeofactor, absdiffcat, attrcov, mm, nodemix of one-mode networks,
* sociality(nodes), nodesqrtcovar family, transitiveties) and operators (S, Symmetrize, Label, I, Passthrough, For).
* Part 1: statistics and names equal R's summary() (ref/valued_y4_ref.R). Part 2: Curve, Parametrize, the Bernoulli reference and fits.
nwclear
quietly import delimited using "cscripts/ref/valued/y4_dir.csv", clear varnames(1)
mata: st_matrix("Dm", st_data(., .))
quietly import delimited using "cscripts/ref/valued/y4_und.csv", clear varnames(1)
mata: st_matrix("Um", st_data(., .))
quietly import delimited using "cscripts/ref/valued/y4_M3.csv", clear varnames(1)
mata: st_matrix("M3", st_data(., .))
quietly nwset, mat(Dm) directed name(wd) nooutput
quietly nwset, mat(Um) undirected name(wu) nooutput
preserve
quietly import delimited using "cscripts/ref/valued/y4_stats.csv", clear varnames(1)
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
quietly import delimited using "cscripts/ref/valued/y4_x.csv", clear varnames(1)
foreach mod in dir und {
	local net = cond("`mod'" == "dir", "wd", "wu")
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
		capture quietly nwergm valued `net', terms(`tt') summary
		if _rc {
			di as err "ERROR `mod' `t`r'': r(" _rc ")"
			local ++bad
			local r = `r2' + 1
			continue
		}
		matrix S = e(stats)
		if colsof(S) != `r2' - `r' + 1 {
			di as err "COUNT `mod' `t`r'': nwergm " colsof(S) " statistics, R " `r2' - `r' + 1
			local ++bad
			local r = `r2' + 1
			continue
		}
		forvalues c = 1/`=colsof(S)' {
			local ix = `r' + `c' - 1
			local want = `v`ix''
			local tol = 1e-6 * max(1, abs(`want'))
			if abs(S[1,`c'] - `want') >= `tol' {
				di as err "MISMATCH `mod' `t`r'' col `c': nwergm " S[1,`c'] " R `want'"
				local ++bad
			}
			local rnm "`rn`ix''"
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
di "test_nwergm_valued_y4 part 1 done"

* Part 2: fits against R. Data simulated in R from the stated model. The estimates must agree within the Monte Carlo error of both programs
* (half an R standard error plus 0.02), the standard errors within 30 percent.
foreach nm in f1 f2 f3 f4 {
	quietly import delimited using "cscripts/ref/valued/y4_fit_`nm'.csv", clear varnames(1)
	mata: st_matrix("F_`nm'", st_data(., .))
	quietly nwset, mat(F_`nm') directed name(`nm') nooutput
}
quietly import delimited using "cscripts/ref/valued/y4_fit_M3.csv", clear varnames(1)
mata: st_matrix("M3f", st_data(., .))
preserve
local nr = 0
foreach nm in f1 f2 f3 f4 {
	quietly import delimited using "cscripts/ref/valued/y4_fits_`nm'.csv", clear varnames(1)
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
			assert abs(`b' - ${vd_fc`r'}) < .5 * ${vd_fs`r'} + .02
			assert abs(`s' / ${vd_fs`r'} - 1) < .3
		}
	}
	assert `k' == colsof(e(b))
end
quietly import delimited using "cscripts/ref/valued/y4_fit_x.csv", clear varnames(1)
nwergm valued f1, terms(sum nonzero nodeifactor(g) nodeofactor(g) absdiffcat(x) attrcov(g M3f)) reference(poisson) seed(1) nolog samplesize(3000)
assert e(converged) == 1
vd_cmp f1 `nr'
nwergm valued f2, terms(sum nonzero transitiveties(1)) reference(poisson) seed(2) nolog samplesize(3000)
assert e(converged) == 1
vd_cmp f2 `nr'
nwergm valued f3, terms(sum Symmetrize(nonzero, strong) S(nodecov(x), (g==1))) reference(poisson) seed(3) nolog samplesize(3000)
assert e(converged) == 1
vd_cmp f3 `nr'
nwergm valued f4, terms(sum mutual nodeifactor(g)) reference(bernoulli) seed(4) nolog samplesize(3000)
assert e(converged) == 1
vd_cmp f4 `nr'
di "test_nwergm_valued_y4 part 2 done"

* Part 3: sampler, operators and errors
* (a) the statistics tracked by the sampler equal the statistics evaluated on the simulated networks (change statistics against full evaluation)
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
foreach spec in "sum transitiveties(1) nodeifactor(g)" "sum Symmetrize(sum nonzero, weak) Symmetrize(atleast(2), strong)" "sum S(nodecov(x), (g==1)) S(nodemix(g), (g!=3))" ///
	"sum mm(g) absdiffcat(x) attrcov(g M3f nonzero)" "sum Symmetrize(nodecov(x) sociality, lower) S(sum, (g==1)~(g==2))" {
	quietly import delimited using "cscripts/ref/valued/y4_x.csv", clear varnames(1)
	vd_trackcheck wd "`spec'" 0.02
}
foreach spec in "sum sociality(nodes(2 3)) S(nodemix(g) nodecov(x), (g!=3)) mm(g levels(1 2))" {
	quietly import delimited using "cscripts/ref/valued/y4_x.csv", clear varnames(1)
	vd_trackcheck wu "`spec'" 0.03
}
* (b) operators that rename or repeat terms give the same fit as the terms written out; Curve with rep equals the sum of the statistics
quietly import delimited using "cscripts/ref/valued/y4_fit_x.csv", clear varnames(1)
nwergm valued f2, terms(sum atleast(1) atleast(2) atleast(3)) reference(poisson) seed(5) nolog samplesize(2000)
matrix B1 = e(b)
nwergm valued f2, terms(sum For(atleast(i), i=1:3)) reference(poisson) seed(5) nolog samplesize(2000)
matrix B2 = e(b)
assert mreldif(B1, B2) < 1e-10
nwergm valued f2, terms(sum Label(atleast(1) atleast(2) atleast(3), at, prepend)) reference(poisson) seed(5) nolog samplesize(2000)
assert mreldif(B1, e(b)) < 1e-10
assert "`: colnames e(b)'" == "sum atatleast_1 atatleast_2 atatleast_3"
nwergm valued f2, terms(sum I(atleast(1) atleast(2) atleast(3))) reference(poisson) seed(5) nolog samplesize(2000)
assert mreldif(B1, e(b)) < 1e-10
nwergm valued f2, terms(sum Curve(atleast(2) atleast(3), a, rep)) reference(poisson) seed(5) nolog samplesize(2000)
nwergm valued f2, terms(sum Sum(atleast(2) atleast(3), a, sum)) reference(poisson) seed(5) nolog samplesize(2000)
matrix B3 = e(b)
nwergm valued f2, terms(sum Curve(atleast(2) atleast(3), a, rep)) reference(poisson) seed(5) nolog samplesize(2000)
assert "`: colnames e(b)'" == "sum a"
assert mreldif(B3, e(b)) < 1e-10
matrix L = (1, 0 \ 0, 1 \ 1, 0)
nwergm valued f2, terms(sum Parametrize(atleast(1) atleast(2) atleast(3), a b, L)) reference(poisson) seed(5) nolog samplesize(2000)
assert colsof(e(b)) == 3
* (c) Bernoulli ties are 0 or 1
nwergm valued f4, terms(sum mutual) reference(bernoulli) coef(-1 0.3) simulate(3) saving(bs) seed(6) nolog
forvalues r = 1/3 {
	_nwsyntax bs`r', max(1)
	mata: st_numscalar("__mx", max(*(`netobj'->get_matrix_mod(1, 1))))
	assert scalar(__mx) == 1
}
* (d) errors
foreach bad in "cyclicalties" "S(sum)" "S(sum, (g==9))" "Symmetrize(mutual)" "Symmetrize(sum, bogus)" "For(sum)" "Curve(sum nonzero, a)" "attrcov(g M3f2)" {
	capture quietly nwergm valued wd, terms(`bad') summary
	assert _rc != 0
}
quietly nwergm valued wd, terms(sum) summary
capture quietly nwergm valued wu, terms(transitiveties) summary
assert _rc != 0
di "test_nwergm_valued_y4 part 3 done"
di "PASS test_nwergm_valued_y4"
