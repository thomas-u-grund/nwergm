*! version 1.21.0  09dec2026 nwergm_estat
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.

capture program drop nwergm_estat
program define nwergm_estat, rclass
	_nwergm_libcheck
	gettoken subcmd rest : 0, parse(" ,")
	local subcmd = lower(trim("`subcmd'"))
	if "`e(estimate)'" == "Temporal" {
		di as err "{p 0 0 2}{bf:estat} is not available after {bf:nwergm temporal}: the fit is a pooled pseudolikelihood with a bootstrap over the time steps and has no simulated sample, likelihood or goodness-of-fit target{p_end}"
		exit 498
	}
	if "`e(estimate)'" == "Stergm" {
		di as err "{p 0 0 2}{bf:estat} is not available after {bf:nwergm stergm}: the two models were fitted on stacked transition networks; fit one of them with {bf:nwergm} on a single transition to use {bf:estat}{p_end}"
		exit 498
	}
	if "`subcmd'" == "mcmcdiag" & "`e(method)'" == "bayes" {
		nwergm_estat_bayesdiag `rest'
		return add
	}
	else if "`subcmd'" == "posterior" {
		nwergm_estat_posterior `rest'
		return add
	}
	else if "`subcmd'" == "mcmcdiag" {
		nwergm_estat_mcmcdiag `rest'
		return add
		local 0 `"`rest'"'
		capture syntax [, REPort *]
		if "`report'" != "" {
			capture noisily _nwergm_mcdiag
			capture return add
		}
	}
	else if "`subcmd'" == "gof" {
		nwergm_estat_gof `rest'
		return add
	}
	else if "`subcmd'" == "ic" {
		nwergm_estat_ic
		return add
	}
	else {
		di as err "estat `subcmd' not allowed after nwergm"
		exit 321
	}
end

capture program drop nwergm_estat_mcmcdiag
program define nwergm_estat_mcmcdiag, rclass
	syntax [, PLOT NAME(string) PVALUE(real 0.05) EPS(real 0.1) HEIDEL REPort SAVing(string) EXPort(string asis) *]
	local __gopts `"`options'"'
	if "`plot'" != "" | `"`saving'`export'`__gopts'"' != "" {
		_nwergm_corecheck "estat mcmcdiag, plot"
		local __exopt ""
		if `"`export'"' != "" local __exopt `"export(`"`export'"')"'
		_nw_gfinish check, plot(`plot') name(`name') saving(`saving') `__exopt' gopts(`"`__gopts'"') default(mcmcdiag) nameok cmd(estat mcmcdiag)
		local name `"`r(name)'"'
		local saving `"`r(saving)'"'
	}

	if `"`e(cmd)'"' != "nwergm" {
		di as err "last nwergm estimates not found"
		exit 301
	}
	if `"`e(method)'"' != "mcmle" {
		di as err "{p 0 0 2}{bf:estat mcmcdiag} is only available after {bf:method(mcmle)} - MPLE fits involve no MCMC simulation.{p_end}"
		exit 498
	}
	// harmonisation unit 154: e(mcmcsample) is now optional (nwergm's
	// own nomcmcsample) - a clear, specific error here beats letting
	// the st_matrix() read a few lines below fail with a generic
	// "matrix not found".
	capture confirm matrix e(mcmcsample)
	if _rc {
		di as err "{p 0 0 2}{bf:estat mcmcdiag} needs {bf:e(mcmcsample)}, which the preceding {bf:nwergm} call did not post (it was run with {bf:nomcmcsample}). Refit without {bf:nomcmcsample} to use {bf:estat mcmcdiag}.{p_end}"
		exit 498
	}

	// Heidelberger-Welch's own critical value, resolved from the fixed
	// 4-level table this file's own header comment (above
	// ergm_heidel_diag() in unw_ergm.do) derives directly from coda's
	// real pcramer() via uniroot() - see that comment for why this is
	// exactly equivalent to coda::heidel.diag's own continuous p-value
	// test at each of these four standard levels, not an approximation.
	if `pvalue' == 0.10 local __ergm_hwcrit = 0.3473049202
	else if `pvalue' == 0.05 local __ergm_hwcrit = 0.4613612936
	else if `pvalue' == 0.025 local __ergm_hwcrit = 0.5806146822
	else if `pvalue' == 0.01 local __ergm_hwcrit = 0.7434593138
	else {
		di as err "{p 0 0 2}{bf:pvalue()} must be one of 0.10, 0.05, 0.025, or 0.01 - the Heidelberger-Welch stationarity test is evaluated against a table of the critical values of the Cramer-von Mises distribution at these four levels, not by a continuously computed p-value.{p_end}"
		exit 198
	}

	tempname bmat
	_nwergm_getb `bmat'
	local p = colsof(`bmat')
	local names : colnames `bmat'

	tempname samp
	mata: `samp' = st_matrix("e(mcmcsample)")

	// Interval of the FINAL sample: the adaptive sampler may have raised it above the
	// requested e(mcmc_interval); the sample was recorded at e(mcmc_interval_final).
	local __ergm_ivf = e(mcmc_interval)
	if "`e(mcmc_interval_final)'" != "" local __ergm_ivf = e(mcmc_interval_final)

	// width of the name column: the longest statistic name, 12 to 28 characters
	local w = 12
	foreach nm of local names {
		local w = max(`w', min(28, udstrlen("`nm'")))
	}
	local w1 = `w' + 1

	// the header block on the right ends where the table ends (column w+54)
	local cl = `w' + 26
	local ce = `w' + 43
	di
	di as txt "MCMC diagnostics, final sample{col `cl'}Sample size{col `ce'}= " as res %10.0fc e(mcmc_samplesize)
	di as txt "{col `cl'}Burn-in{col `ce'}= " as res %10.0fc e(mcmc_burnin)
	di as txt "{col `cl'}Interval{col `ce'}= " as res %10.0fc `__ergm_ivf'
	di as txt "{col `cl'}Acceptance rate{col `ce'}= " as res %10.4f e(mcmc_acceptrate)
	di

	// Formal convergence diagnostics: the two coda tests behind R ergm's
	// mcmc.diagnostics() (unw_ergm.do, ergm_geweke_z() and ergm_heidel_diag()).
	tempname __gew __hd __gew_m __hd_m __essm
	mata: st_matrix("`__gew'", ergm_geweke_z(`samp'))
	mata: st_matrix("`__hd'", ergm_heidel_diag(`samp', `__ergm_hwcrit', `eps'))
	mata: `__gew_m' = st_matrix("`__gew'")
	mata: `__hd_m' = st_matrix("`__hd'")
	matrix `__essm' = J(1, `p', .)
	matrix colnames `__essm' = `names'

	local __ergm_flag = 0
	di as txt "{hline `w1'}{c TT}{hline 52}"
	di as txt %`w's "Statistic" " {c |}" %10s "Mean" %10s "SD" %10s "Autocorr" %10s "ESS" %11s "Geweke z"
	di as txt "{hline `w1'}{c +}{hline 52}"
	forvalues k = 1/`p' {
		local nm : word `k' of `names'
		mata: st_local("__ergm_mn", strofreal(mean(`samp'[.,`k'])))
		mata: st_local("__ergm_sd", strofreal(sqrt(variance(`samp'[.,`k']))))
		mata: st_local("__ergm_rho", strofreal(ergm_lag1_autocorr(`samp')[`k']))
		// ESS as coda::effectiveSize(): n*var(x)/spectrum0.ar(x), the spectral
		// density at 0 from an AR(p) fit (ergm_spec0_scalar()).
		mata: __ergm_essx = `samp'[.,`k'] :- mean(`samp'[.,`k'])
		mata: __ergm_esss = ergm_spec0_scalar(__ergm_essx)
		mata: st_local("__ergm_ess", strofreal(__ergm_esss > 0 ? rows(__ergm_essx)*variance(__ergm_essx)/__ergm_esss : 0))
		capture mata: mata drop __ergm_essx __ergm_esss
		matrix `__essm'[1, `k'] = `__ergm_ess'
		mata: st_local("__ergm_gz", strofreal(`__gew_m'[1,`k']))
		local __ergm_star " "
		if abs(`__ergm_gz') > 1.96 {
			local __ergm_star "*"
			local __ergm_flag = 1
		}
		di as txt %`w's abbrev("`nm'", `w') " {c |}" as res %10.2f `__ergm_mn' %10.2f `__ergm_sd' %10.3f `__ergm_rho' %10.1f `__ergm_ess' %10.2f `__ergm_gz' as txt "`__ergm_star'"
	}
	di as txt "{hline `w1'}{c BT}{hline 52}"
	if `__ergm_ivf' != e(mcmc_interval) {
		local __ergm_iv0 = strtrim(string(e(mcmc_interval), "%12.0fc"))
		local __ergm_iv1 = strtrim(string(`__ergm_ivf', "%12.0fc"))
		di as txt "{p 0 0 2}The adaptive sampler raised the interval from `__ergm_iv0' to `__ergm_iv1'.{p_end}"
	}
	if `__ergm_flag' {
		di as txt "{p 0 2 2}* |z| > 1.96: the mean of the first 10% of the sample differs from the mean of the last 50% at the 5% level (Geweke 1992).{p_end}"
	}

	if "`heidel'" != "" {
		di
		local __ergm_pv = strtrim(string(`pvalue', "%5.3f"))
		local __ergm_ep = strtrim(string(`eps', "%5.2f"))
		// right-hand block ends where this table ends (column w+45)
		di as txt "Heidelberger-Welch test{col `=`w'+17'}pvalue{col `=`w'+34'}= " as res %10s "`__ergm_pv'"
		di as txt "{col `=`w'+17'}eps{col `=`w'+34'}= " as res %10s "`__ergm_ep'"
		di as txt "{hline `w1'}{c TT}{hline 43}"
		di as txt %`w's "Statistic" " {c |}" %11s "Stationary" %9s "Start" %11s "Halfwidth" %11s "Halfwidth"
		di as txt %`w's "" " {c |}" %11s "" %9s "" %11s "" %11s "test"
		di as txt "{hline `w1'}{c +}{hline 43}"
		forvalues k = 1/`p' {
			local nm : word `k' of `names'
			mata: st_local("__ergm_hstest", strofreal(`__hd_m'[`k',1]))
			if `__ergm_hstest' == 1 {
				mata: st_local("__ergm_hstart", strofreal(`__hd_m'[`k',2]))
				mata: st_local("__ergm_hhw", strofreal(`__hd_m'[`k',6]))
				mata: st_local("__ergm_hhtest", strofreal(`__hd_m'[`k',4]))
				local __ergm_httext = cond(`__ergm_hhtest'==1, "passed", "failed")
				di as txt %`w's abbrev("`nm'", `w') " {c |}" as res %11s "passed" %9.0f `__ergm_hstart' %11.2f `__ergm_hhw' %11s "`__ergm_httext'"
			}
			else {
				di as txt %`w's abbrev("`nm'", `w') " {c |}" "{err}" %11s "failed" %9s "." %11s "." %11s "."
			}
		}
		di as txt "{hline `w1'}{c BT}{hline 43}"
		di as txt "{p 0 0 2}Stationary: a Cramer-von-Mises test on the cumulative sums passes after discarding up to half of the sample (Heidelberger and Welch 1983); Start is the first draw kept. Halfwidth test: the half-width of the 95% interval of the mean is within eps() of the mean.{p_end}"
	}

	return matrix ess = `__essm'
	return matrix geweke = `__gew'
	return matrix heidel = `__hd'

	di
	if e(converged) == 1 {
		di as txt "{p 0 0 2}The convergence test of MCMLE was satisfied after " e(mcmle_iterations) cond(e(mcmle_iterations)==1, " iteration.", " iterations.") " This is necessary but not sufficient for convergence; option {cmd:plot} draws the trace plots.{p_end}"
	}
	else {
		di "{err}{p 0 0 2}The convergence test of MCMLE was not satisfied: treat these diagnostics and the coefficients with caution, and raise {bf:mcmleiterations()} or {bf:mcmleeffectivesize()}.{p_end}"
	}
	di as txt "{p 0 0 2}If the ESS is low, raise {bf:mcmleeffectivesize()}; after {bf:mcmleeffectivesize(0)}, raise {bf:mcmcsamplesize()} or {bf:mcmcinterval()}.{p_end}"


	return scalar acceptrate = e(mcmc_acceptrate)

	if "`plot'" != "" {
		if "`name'" == "" {
			local name "mcmcdiag"
		}
		tempvar drawidx
		tempname sampmat
		matrix `sampmat' = e(mcmcsample)
		preserve
		qui drop _all
		// e(b)'s own column names ("gwesp_.5" for a term like
		// gwesp(.5)) are not legal Stata variable names (a period is
		// not a legal variable-name character), so loaded as plain,
		// sequentially named mcmcv1/mcmcv2/... variables instead; the
		// real term name is used only in plot titles/axis labels,
		// where it is just text, never a variable reference.
		qui svmat double `sampmat', names(mcmcv)
		qui gen `drawidx' = _n
		local __combine_list ""
		forvalues k = 1/`p' {
			local nm : word `k' of `names'
			tempname tr`k' de`k'
			qui twoway line mcmcv`k' `drawidx', ///
				name(`tr`k'', replace) ///
				title("`nm': trace", size(small)) ///
				xtitle("MCMC draw") ytitle("") ///
				legend(off) nodraw
			// ERGM sufficient statistics (edge counts, shared-partner
			// counts, ...) are integer-valued and often take few
			// distinct values over an MCMC run on a small network -
			// `kdensity's own default (Silverman-rule) bandwidth is
			// tuned for continuous data and visibly under-smooths
			// this kind of sparse/discrete support, producing a
			// spurious multi-modal "wiggle" that has nothing to do
			// with the actual sampling distribution. Widened by a
			// fixed multiplier on top of Stata's own default rather
			// than a from-scratch bandwidth rule - good enough to
			// suppress the artifact without materially oversmoothing
			// a genuinely continuous statistic's own density.
			qui kdensity mcmcv`k', nograph
			local __bw = 3 * r(bwidth)
			qui twoway kdensity mcmcv`k', bwidth(`__bw') ///
				name(`de`k'', replace) ///
				title("`nm': density", size(small)) ///
				xtitle("`nm'") ytitle("") ///
				legend(off) nodraw
			local __combine_list `"`__combine_list' `tr`k'' `de`k''"'
		}
		_nw_gfinish title "MCMC diagnostics: trace and density per statistic", size(medium) noblack gopts(`"`__gopts'"')
		local __ttl `"`r(t)'"'
		graph combine `__combine_list', cols(2) `__ttl' name(`name', replace) `__gopts'
		_nw_gfinish save, name(`name') saving(`saving') export(`"`export'"')
		foreach __g of local __combine_list {
			capture graph drop `__g'
		}
		restore
		di as txt "{p 0 0 2}(plot saved as {bf:`name'}; each row is one model statistic's MCMC trace and density from the final simulation){p_end}"
	}

	mata: mata drop `samp'
	// BUGFIX (real fix, verified - this comment previously concluded no
	// fix was possible; that conclusion was itself wrong, corrected here):
	// a stale nonzero `_rc' from an earlier internal `capture' (of which
	// this program, like nwergm_estat_gof above it, has several - e.g.
	// around `graph drop' inside the `plot' block) persists through any
	// ORDINARY subsequent command, success or not - confirmed directly by
	// isolated probe that `local'/`di'/`qui summarize'/a bare `mata:' line
	// all leave a prior failed-capture's `_rc' completely untouched. What
	// actually resets it: wrapping a command that can never fail in
	// `capture' itself - `capture' explicitly manages `_rc' as part of
	// its own contract, which an uncaptured command does not. The
	// earlier "trailing harmless `local'" fix attempt failed for exactly
	// this reason (no `capture' wrapper), not because the underlying
	// problem is unfixable.
	capture qui local __nwergm_estat_rcreset = 1
end

capture program drop nwergm_estat_gof
program define nwergm_estat_gof, rclass
	if "`e(estimate)'" == "Ego" {
		_nwergm_egogof `0'
		return add
		exit
	}
	_nwergm_gof `0'
	return add
end


/*
	Own copy of nwergm.ado's own ergm_bridge_from_netobj() (identical
	logic, distinct name). Found by direct trial that Mata functions
	defined at a DIFFERENT .ado file's own file scope do not reliably
	remain callable from a SEPARATE .ado file's own later, separate
	auto-load event, even after that first file's own command has
	already run successfully in the same session (confirmed: right
	after a successful `nwergm mynet, edges' call - which itself
	internally calls ergm_bridge_from_netobj() - a direct
	`mata: mata query'/`capture mata: mata which ergm_bridge_from_netobj()'
	check from the SAME session shows it no longer resolvable; it IS
	reliably available from a `run nwergm.ado' - as opposed to normal
	command auto-load - which is why this was missed until a plain
	cscript-style dev-mode test, not an ad hoc scratch script using
	`run', first exercised it). Each `.ado' file that needs this bridge
	must define its own copy at its own file scope, exactly like
	nwergm.ado's own copy - this is not a case of unwanted duplication,
	it is the same established, working pattern applied per-file.
*/
// The Mata block below is compiled when this file is loaded and uses classes of the Mata library of the package, so the
// library must be visible by then (Stata indexes the .mlib files once per session): index it first if needed.
capture quietly _nwergm_libcheck
capture mata: mata drop nwergm_estat_bridge_from_netobj()
mata:
void nwergm_estat_bridge_from_netobj(pointer(class nw_def scalar) scalar netobj,
	class ErgmGraph scalar G, real scalar directed){
	real scalar i, k
	real matrix nb

	for (i=1; i<=G.n; i++) {
		// sorted: the order in which the core returns the neighbors is not reproducible between sessions,
		// and the edge order of the starting network steers the MCMC (seed() would not reproduce a fit)
		nb = sort(netobj->neighbors(i), 1)
		for (k=1; k<=rows(nb); k++) {
			if (!directed & nb[k] <= i) continue
			G.toggle(i, nb[k])
		}
	}
}
end

// GOF-plot support (estat gof, plot): full degree and geodesic-distance
// DISTRIBUTIONS, not just the summary means the plain (non-plot) table
// above reports - the Statnet plot.gof() analogue. Computed directly in
// Mata from the same dense adjacency matrix already built for both the
// observed and each simulated draw, rather than round-tripping each
// draw through nwset/nwgeodesic/nwtriads again (as the summary-table
// code above does for a single mean) - nsim() draws x a full BFS each
// would otherwise mean nsim() more nw_def object creations per plot,
// pure overhead for a plot that only ever needed the raw distances.
capture mata: mata drop ergm_gof_degdist()
capture mata: mata drop ergm_gof_geodist()
mata:
real rowvector ergm_gof_degdist(real matrix M, real scalar maxdeg) {
	real scalar n, i, d
	real colvector deg
	real rowvector counts

	n = rows(M)
	deg = rowsum(M)
	counts = J(1, maxdeg+2, 0)
	for (i=1; i<=n; i++) {
		d = deg[i]
		if (d > maxdeg) d = maxdeg + 1
		counts[d+1] = counts[d+1] + 1
	}
	return(counts / n)
}

real rowvector ergm_gof_geodist(real matrix M, real scalar maxdist) {
	// Unweighted BFS from every node on the 0/1 adjacency matrix M
	// (symmetric for undirected). counts[1..maxdist] = proportion of
	// ordered pairs i!=j at that exact distance; counts[maxdist+1] =
	// unreached (including disconnected) pairs - the "NR" category
	// Statnet's own gof plot shows as its own final bar.
	real scalar n, s, i, j, d, npairs
	real colvector dist, frontier, newfrontier
	real rowvector counts

	n = rows(M)
	counts = J(1, maxdist+1, 0)
	for (s=1; s<=n; s++) {
		dist = J(n,1,.)
		dist[s] = 0
		frontier = s
		d = 0
		while (length(frontier) > 0 & d < maxdist) {
			d++
			newfrontier = J(0,1,0)
			for (i=1; i<=length(frontier); i++) {
				for (j=1; j<=n; j++) {
					if (M[frontier[i],j] & dist[j]==.) {
						dist[j] = d
						newfrontier = newfrontier \ j
					}
				}
			}
			frontier = newfrontier
		}
		for (j=1; j<=n; j++) {
			if (j==s) continue
			if (dist[j]==.) counts[maxdist+1] = counts[maxdist+1] + 1
			else counts[dist[j]] = counts[dist[j]] + 1
		}
	}
	npairs = n*(n-1)
	if (npairs > 0) counts = counts / npairs
	return(counts)
}

// Per-column (min, p25, median, p75, max) across simulated draws, via a
// plain nearest-rank method on the sorted column - not a claim to match
// any particular textbook quantile convention exactly (R's boxplot() and
// Stata's own `summarize, detail' each use their own), just enough to
// draw a representative box/whisker range for a visual GOF comparison.
real matrix ergm_gof_summary5(real matrix draws) {
	real scalar ncol, nrow, k, i
	real colvector col
	real matrix out

	nrow = rows(draws)
	ncol = cols(draws)
	out = J(ncol, 5, .)
	for (k=1; k<=ncol; k++) {
		col = sort(draws[.,k], 1)
		out[k,1] = col[1]
		out[k,2] = col[ceil(0.25*nrow)]
		out[k,3] = col[ceil(0.50*nrow)]
		out[k,4] = col[ceil(0.75*nrow)]
		out[k,5] = col[nrow]
	}
	return(out)
}
end


capture program drop nwergm_estat_ic
program define nwergm_estat_ic, rclass
	if "`e(method)'" == "bayes" {
		di as err "{p 0 0 2}{bf:estat ic} is not available after {bf:estimate(bayes)}: a Bayesian fit has no maximum-likelihood log-likelihood.{p_end}"
		exit 498
	}
	if "`e(estimate)'" == "Ego" {
		di as err "{p 0 0 2}{bf:estat ic} is not available after {bf:nwergm ego}: the estimator is moments-based and has no likelihood (R's ergm.ego gives none either).{p_end}"
		exit 498
	}
	if missing(e(ll)) {
		if "`e(method)'" == "mcmle" {
			di as err "{p 0 0 2}no log-likelihood was stored for this fit: it was fitted with the option {bf:nologlik}, which skips the bridge sampling of the log-likelihood{p_end}"
		}
		else {
			di as err "{p 0 0 2}no log-likelihood was stored for this fit{p_end}"
		}
		exit 498
	}
	tempname M
	matrix `M' = (e(N), e(ll_0), e(ll), e(df_m), e(aic), e(bic))
	matrix colnames `M' = N ll(null) ll(model) df AIC BIC
	matrix rownames `M' = `e(depvar)'
	di
	di as txt "Akaike's information criterion and Bayesian information criterion"
	di
	di as txt "{hline 13}{c TT}{hline 63}"
	di as txt %12s "Model" " {c |}" %9s "N" %13s "ll(null)" %13s "ll(model)" %6s "df" %10s "AIC" %10s "BIC"
	di as txt "{hline 13}{c +}{hline 63}"
	di as txt %12s abbrev("`e(depvar)'", 12) " {c |}" as res %9.0g e(N) %13.5g e(ll_0) %13.5g e(ll) %6.0f e(df_m) %10.5g e(aic) %10.5g e(bic)
	di as txt "{hline 13}{c BT}{hline 63}"
	di as txt "Note: BIC uses N = number of informative dyads."
	if e(ll_se) > 0 & e(ll_se) < . {
		di as txt "Monte Carlo standard error of the log-likelihood: " as res %7.5g e(ll_se)
	}
	return matrix S = `M'
end


// the frame with the draws of a Bayesian fit (recreated from the draws in memory if it has been dropped); returns its name in c_local
capture program drop _nwergm_estat_frame
program define _nwergm_estat_frame
	args mac
	local fr "`e(post_frame)'"
	if "`fr'" == "" local fr nwergm_bayes_draws
	capture frame `fr': confirm variable b1
	if _rc {
		capture mata: ErgmBayesFrame(__nwergm_bdraws, `=e(chains)', "`fr'")
		capture frame `fr': confirm variable b1
		if _rc {
			di as err "{p 0 0 2}the posterior draws of this fit are no longer available (the frame {bf:`fr'} was dropped and they are not in memory); re-fit the model.{p_end}"
			exit 498
		}
	}
	c_local `mac' "`fr'"
end

// trace and density plots of the posterior draws, one row of two panels per coefficient
capture program drop _nwergm_estat_bayesplot
program define _nwergm_estat_bayesplot
	syntax , FRAME(name) [NAME(string) WHAT(string) PARS(string) SAVing(string) EXPort(string asis) *]
	local __gopts `"`options'"'
	if "`name'" == "" local name "bayes"
	if "`what'" == "" local what both
	local names : colnames e(b)
	local K : word count `names'
	local nch = e(chains)
	tempname fr
	local plist ""
	forvalues k = 1/`K' {
		if e(sd)[1, `k'] > 0 local plist "`plist' `k'"
	}
	if "`pars'" != "" {
		local sel ""
		foreach q of local pars {
			local pos : list posof "`q'" in names
			if `pos' == 0 {
				di as err "estat posterior: no coefficient named `q'."
				exit 198
			}
			local sel "`sel' `pos'"
		}
		local plist "`sel'"
	}
	local ng 0
	local glist ""
	local cnt 0
	foreach k of local plist {
		local nm : word `k' of `names'
		local tr ""
		forvalues c = 1/`nch' {
			local tr `"`tr' (line b`k' iter if chain == `c', lwidth(vthin))"'
		}
		local g1 "n`name'_t`k'"
		local g2 "n`name'_d`k'"
		if inlist("`what'", "trace", "both") {
			frame `frame': twoway `tr', legend(off) title("`nm': trace", size(medsmall)) xtitle("") ytitle("") ylabel(, angle(horizontal) labsize(small)) nodraw name(`g1', replace) scheme(s2color)
			local glist "`glist' `g1'"
		}
		if inlist("`what'", "density", "both") {
			frame `frame': twoway kdensity b`k', title("`nm': posterior density", size(medsmall)) xtitle("") ytitle("") ylabel(, angle(horizontal) labsize(small)) legend(off) nodraw name(`g2', replace) scheme(s2color)
			local glist "`glist' `g2'"
		}
	}
	local np : word count `glist'
	if `np' == 0 exit
	local cols = cond("`what'" == "both", 2, 3)
	_nw_gfinish title "Bayesian ERGM: posterior draws", noblack gopts(`"`__gopts'"')
	local __ttl `"`r(t)'"'
	graph combine `glist', cols(`cols') name(`name', replace) `__ttl' `__gopts'
	_nw_gfinish save, name(`name') saving(`saving') export(`"`export'"')
	foreach g of local glist {
		capture graph drop `g'
	}
end

// estat posterior: summary of the posterior, the draws saved to a Stata data file, trace and density plots
capture program drop nwergm_estat_posterior
program define nwergm_estat_posterior, rclass
	syntax [, SAVing(string) REPLACE PLOT(string) NAME(string) PARS(string) Level(cilevel) noTABle GSAVing(string) EXPort(string asis) *]
	if "`plot'" != "" | `"`gsaving'`export'`options'"' != "" {
		_nwergm_corecheck "estat posterior, plot()"
		local __exopt ""
		if `"`export'"' != "" local __exopt `"export(`"`export'"')"'
		_nw_gfinish check, plot(`plot') name(`name') saving(`"`gsaving'"') `__exopt' gopts(`"`options'"') default(bayes) nameok cmd(estat posterior)
		local name `"`r(name)'"'
		local gsaving `"`r(saving)'"'
	}
	if `"`e(cmd)'"' != "nwergm" | "`e(method)'" != "bayes" {
		di as err "{p 0 0 2}{bf:estat posterior} is only available after {bf:nwergm, estimate(bayes)}.{p_end}"
		exit 301
	}
	_nwergm_estat_frame fr
	local names : colnames e(b)
	local K : word count `names'
	if "`level'" == "" local level = e(level)
	if `level' != e(level) {
		capture mata: ErgmBayesRequantile(`level')
	}
	if "`table'" == "" {
		nwergm, level(`level')
	}
	tempname b sd med ci ess rhat
	matrix `b' = e(b)
	matrix `sd' = e(sd)
	matrix `med' = e(median)
	matrix `ci' = e(ci)
	matrix `ess' = e(ess)
	matrix `rhat' = e(rhat)
	if `"`saving'"' != "" {
		tempname fr2
		capture frame drop `fr2'
		frame copy `fr' `fr2'
		local i 0
		foreach nm of local names {
			local ++i
			local vn = strtoname("`nm'")
			local vn = substr("`vn'", 1, 32)
			capture frame `fr2': rename b`i' `vn'
			if _rc {
				capture frame `fr2': rename b`i' coef`i'
			}
			capture frame `fr2': label variable `vn' "`nm'"
		}
		local rep = cond("`replace'" != "", ", replace", "")
		frame `fr2': save `saving' `rep'
		frame drop `fr2'
		di as txt "(draws saved: " as res `=e(ndraws)' as txt " rows, one per saved draw; chain and iter identify the chain and the iteration)"
	}
	if "`plot'" != "" {
		if !inlist("`plot'", "trace", "density", "both") {
			di as err "option plot() takes trace, density or both."
			exit 198
		}
		_nwergm_estat_bayesplot, frame(`fr') name(`name') what(`plot') pars(`pars') saving(`"`gsaving'"') export(`"`export'"') `options'
	}
	return matrix mean = `b'
	return matrix sd = `sd'
	return matrix median = `med'
	return matrix ci = `ci'
	return matrix ess = `ess'
	return matrix rhat = `rhat'
	return local frame "`fr'"
end

// estat mcmcdiag after a Bayesian fit: effective sample size, Monte Carlo standard error, Gelman-Rubin and Geweke statistics
capture program drop nwergm_estat_bayesdiag
program define nwergm_estat_bayesdiag, rclass
	syntax [, PLOT NAME(string) PARS(string) SAVing(string) EXPort(string asis) *]
	if "`plot'" != "" | `"`saving'`export'`options'"' != "" {
		_nwergm_corecheck "estat mcmcdiag, plot"
		local __exopt ""
		if `"`export'"' != "" local __exopt `"export(`"`export'"')"'
		_nw_gfinish check, plot(`plot') name(`name') saving(`saving') `__exopt' gopts(`"`options'"') default(bayes) nameok cmd(estat mcmcdiag)
		local name `"`r(name)'"'
		local saving `"`r(saving)'"'
	}
	_nwergm_estat_frame fr
	local names : colnames e(b)
	local K : word count `names'
	local nch = e(chains)
	tempname G
	mata: st_matrix("`G'", ErgmBayesGeweke(`nch'))
	tempname ess rhat rhatu sd
	matrix `ess' = e(ess)
	matrix `rhat' = e(rhat)
	matrix `rhatu' = e(rhat_upper)
	matrix `sd' = e(sd)
	di
	di as txt "Convergence diagnostics of the posterior sample (" as res e(chains) as txt " chains of " as res e(draws_per_chain) as txt " draws)"
	di
	local wn = 12
	foreach nm of local names {
		local wn = max(`wn', min(28, udstrlen("`nm'")))
	}
	di as txt "{hline `=`wn'+1'}{c TT}{hline 58}"
	di as txt %`wn's "Coefficient" " {c |}" %9s "ESS" %10s "MCSE" %9s "R-hat" %10s "R-hat up." %10s "Geweke z" %9s "Lag-1 ac"
	di as txt "{hline `=`wn'+1'}{c +}{hline 58}"
	forvalues k = 1/`K' {
		local nm : word `k' of `names'
		if `sd'[1, `k'] == 0 continue
		local mcse = `sd'[1, `k'] / sqrt(`ess'[1, `k'])
		di as txt %`wn's abbrev("`nm'", `wn') " {c |}" as res %9.0f `ess'[1, `k'] %10.5f `mcse' %9.4f `rhat'[1, `k'] %10.4f `rhatu'[1, `k'] %10.3f `G'[1, `k'] %9.3f `G'[2, `k']
	}
	di as txt "{hline `=`wn'+1'}{c BT}{hline 58}"
	di as txt "{p 0 0 2}MCSE: posterior standard deviation over the square root of the effective sample size. R-hat: Gelman-Rubin potential scale reduction (values near 1; below 1.1 is the usual rule), with its upper 95% limit. Geweke z: the largest absolute value over the chains (first 10% against last 50% of the chain). Lag-1 ac: mean lag-1 autocorrelation of the chains.{p_end}"
	di
	di as txt "Acceptance rate by chain:"
	tempname acc
	matrix `acc' = e(accept_chains)
	local line ""
	forvalues c = 1/`nch' {
		local line "`line' `=string(`acc'[1, `c'], "%5.3f")'"
	}
	di as res "`line'"
	di as txt "{p 0 0 2}Overall acceptance rate " as res %5.3f e(accept_rate) as txt "; the scale of the moves adapts during the burn-in towards " as res %4.2f e(targetaccept) as txt " (final factor " as res %6.4f e(gamma) as txt ").{p_end}"
	if "`plot'" != "" {
		_nwergm_estat_bayesplot, frame(`fr') name(`name') what(trace) pars(`pars') saving(`"`saving'"') export(`"`export'"') `options'
	}
	return matrix ess = `ess'
	return matrix rhat = `rhat'
	return matrix geweke = `G'
	return scalar accept_rate = e(accept_rate)
end
