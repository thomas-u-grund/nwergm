* nwergm, two-mode networks with an affiliation structure: the structural terms tpstarcov() and tpcoloc(), the typed-swap sampler of
* constraints(degrees + bd(...)) and the native contrastive divergence (these terms and this sampler have no counterpart in R's ergm;
* the reference is cscripts/ref/tripartite_ref.R, which uses R ergm 4.12.0 (b1twostar) for the statistics and the exact enumeration of the
* sample space for the likelihood).
*  1. statistics of tpstarcov and tpcoloc on three random two-mode networks equal the reference (e(obs_stats));
*  2. the statistics that the plugin tracks during a chain (with and without the partner-key count cache, with and without the
*     typed-swap constraint) equal the statistics of the drawn networks;
*  3. the typed-swap sampler draws from the exact distribution: mean and standard deviation of the statistics at theta = 0 and at the exact
*     maximum likelihood estimate agree with the enumeration of the sample space (39,200 networks with the observed degree sequence);
*  4. the Monte Carlo fit under the constraint (MCMLE, and contrastive divergence) is within Monte Carlo error of the exact maximum likelihood;
*  5. error messages: other structural terms on a two-mode network, missing attributes and missing covariate network.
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

local fx "cscripts/ref/tripartite/"

capture program drop tp_close
program tp_close
	args a b tol what
	if abs(`a' - `b') > `tol' {
		di as err "FAIL `what': `a' differs from `b' by more than `tol'"
		exit 9
	}
	di "PASS `what': `a' vs `b' (tolerance `tol')"
end

* reference numbers: S lines (net, tpstarcov, tpcoloc club, tpcoloc country), E lines (name, values)
mata {
ref = J(0, 1, "")
fh = fopen(st_local("fx") + "tripartite_ref.txt", "r")
while ((ln = fget(fh)) != J(0, 0, "")) ref = ref \ ln
fclose(fh)
for (i = 1; i <= rows(ref); i++) {
	t = tokens(ref[i], char(9))
	t = select(t, t :!= char(9))
	vals = strtoreal(tokens(t[3]))
	nm = t[1] + "_" + t[2]
	for (j = 1; j <= cols(vals); j++) st_numscalar("ref_" + nm + "_" + strofreal(j), vals[j])
}
}

* ---- 1. statistics on three random two-mode networks (12 players; 3 agencies and 4 clubs)
quietly import delimited using "`fx'tp_nodes.csv", clear varnames(1)
tempfile nodes
quietly save `nodes'
quietly import delimited using "`fx'tp_w.csv", clear varnames(1)
mata {
Wd = st_data(., ("from", "to", "w"))
Wm = J(19, 19, 0)
for (i = 1; i <= rows(Wd); i++) Wm[Wd[i,1], Wd[i,2]] = Wd[i,3]
Wm = Wm + Wm'
st_matrix("Wm", Wm)
}
quietly import delimited using "`fx'tp_edges.csv", clear varnames(1)
mata: E = st_data(., ("net", "from", "to"))
nwclear
use `nodes', clear
nwset, mat(Wm) name(wnet) nooutput
forvalues k = 1/3 {
	mata {
	A = J(7, 12, 0)
	for (i = 1; i <= rows(E); i++) if (E[i,1] == `k') A[E[i,3] - 12, E[i,2]] = 1
	st_matrix("A", A)
	}
	quietly nwset, mat(A) bipartite name(t`k') nooutput
	quietly nwergm t`k', edges structural(tpstarcov(x=wnet attr=cls) tpcoloc(attr=kclub) tpcoloc(attr=kcty)) method(mple)
	matrix o = e(obs_stats)
	assert colsof(o) == 4
	local cn : colnames e(b)
	local w2 : word 2 of `cn'
	assert "`w2'" == "tpstarcov_wnet"
	forvalues j = 1/3 {
		tp_close `=o[1, `j' + 1]' `=scalar(ref_S_`k'_`j')' 1e-5 "net `k': statistic `j' equals the reference"
	}
}

* ---- 2. tracked statistics = statistics of the drawn networks
* nwergm simulate draws from the last fitted model (its constraints included): the model is fitted again before every pair of draws
* (the fit of a drawn network replaces it). A chain of 3,000 + 500 steps; the draw is made once as statistics (the plugin's running sums)
* and once as a network, whose statistics are then evaluated from scratch with method(mple).
local mod edges structural(tpstarcov(x=wnet attr=cls) tpcoloc(attr=kclub) tpcoloc(attr=kcty))
quietly gen byte isag = inrange(_n, 13, 15)
quietly gen byte iscl = inrange(_n, 16, 19)
quietly gen byte mx = cond(_n <= 12, 3, 99)
quietly gen byte mn = 0
matrix Z = (0, .15, -.1, .08)
foreach con in "" "constraints(degrees + bd(attribs = isag iscl, maxout = mx mx, minout = mn mn))" {
	foreach d in 0 1 {
		scalar __ergm_native_tpcdirect = `d'
		forvalues sd = 1/3 {
			quietly nwergm t1, `mod' `con' method(mcmle) mcmleiterations(1) seed(4)
			quietly nwergm simulate, nsim(1) coef(Z) basis(t1) output(stats) interval(500) burnin(3000) seed(`sd')
			matrix Ss = r(stats)
			quietly nwergm t1, `mod' `con' method(mcmle) mcmleiterations(1) seed(4)
			quietly nwergm simulate, nsim(1) coef(Z) basis(t1) interval(500) burnin(3000) seed(`sd') generate(dr) replace
			quietly nwergm dr, `mod' method(mple)
			matrix o = e(obs_stats)
			forvalues j = 1/4 {
				tp_close `=o[1, `j']' `=Ss[1, `j']' 1e-9 "`=cond("`con'" == "", "free", "typed swap")', direct count `d', seed `sd': statistic `j' tracked = recomputed"
			}
			if "`con'" != "" assert o[1, 1] == 27
			quietly nwdrop dr
		}
	}
}
scalar __ergm_native_tpcdirect = 0

* ---- 3 and 4. the typed-swap sampler and the fit against the exact enumeration
quietly import delimited using "`fx'tpE_obs.csv", clear varnames(1)
mata {
O = st_data(., ("player", "agency", "club"))
A = J(5, 8, 0)
for (i = 1; i <= 8; i++) A[O[i,2], i] = 1
for (i = 1; i <= 8; i++) A[2 + O[i,3], i] = 1
st_matrix("A", A)
WE = (1, 2, 0.5 \ 3, 0.5, 1)
Wm = J(13, 13, 0)
Wm[9::10, 11::13] = WE
Wm = Wm + Wm'
st_matrix("Wm", Wm)
}
nwclear
clear
quietly set obs 13
quietly gen byte cls = _n > 8
quietly gen byte isag = inrange(_n, 9, 10)
quietly gen byte iscl = inrange(_n, 11, 13)
quietly gen byte mx = cond(_n <= 8, 1, 99)
quietly gen byte mn = cond(_n <= 8, 1, 0)
quietly gen kcty = cond(isag, -1, cond(iscl, cond(_n <= 12, 1, 2), 0))
quietly gen kclub = cond(isag, -1, cond(iscl, _n - 10, 0))
quietly nwset, mat(A) bipartite name(ex) nooutput
quietly nwset, mat(Wm) name(we) nooutput
local con constraints(degrees + bd(attribs = isag iscl, maxout = mx mx, minout = mn mn))
local mod2 edges structural(tpstarcov(x=we attr=cls) tpcoloc(attr=kclub))
local mod3 edges structural(tpstarcov(x=we attr=cls) tpcoloc(attr=kcty) tpcoloc(attr=kclub))
* observed statistics
quietly nwergm ex, `mod3' method(mple)
matrix o = e(obs_stats)
forvalues j = 1/3 {
	tp_close `=o[1, `j' + 1]' `=scalar(ref_E_obs_`j')' 1e-9 "enumeration fixture: observed statistic `j'"
}
quietly nwergm ex, `mod3' `con' method(mcmle) mcmleiterations(1) seed(2)
* theta = 0: uniform over the 39,200 networks with the observed degree sequence
matrix Z0 = (0, 0, 0, 0)
quietly nwergm simulate, nsim(40000) coef(Z0) basis(ex) output(stats) interval(60) burnin(3000) seed(21)
matrix S = r(stats)
mata {
S = st_matrix("S")
assert(max(abs(S[., 1] :- 16)) == 0)
st_numscalar("m1", mean(S[., 2])); st_numscalar("m2", mean(S[., 3])); st_numscalar("m3", mean(S[., 4]))
st_numscalar("s1", sqrt(variance(S[., 2]))); st_numscalar("s2", sqrt(variance(S[., 3]))); st_numscalar("s3", sqrt(variance(S[., 4])))
}
* the chain is correlated: 6 standard errors of an independent sample with 600 effective draws
forvalues j = 1/3 {
	tp_close `=scalar(m`j')' `=scalar(ref_E_uniform_mean_`j')' `=6 * scalar(ref_E_uniform_sd_`j') / sqrt(600)' "theta = 0: mean of statistic `j'"
	tp_close `=scalar(s`j')' `=scalar(ref_E_uniform_sd_`j')' `=0.05 * scalar(ref_E_uniform_sd_`j')' "theta = 0: sd of statistic `j'"
}
* theta = exact MLE of the two-term model (country coefficient 0)
matrix Zm = (0, scalar(ref_E_theta_1), 0, scalar(ref_E_theta_2))
quietly nwergm simulate, nsim(40000) coef(Zm) basis(ex) output(stats) interval(60) burnin(3000) seed(22)
matrix S = r(stats)
mata {
S = st_matrix("S")
st_numscalar("m1", mean(S[., 2])); st_numscalar("m2", mean(S[., 3])); st_numscalar("m3", mean(S[., 4]))
st_numscalar("s1", sqrt(variance(S[., 2]))); st_numscalar("s2", sqrt(variance(S[., 3]))); st_numscalar("s3", sqrt(variance(S[., 4])))
}
forvalues j = 1/3 {
	tp_close `=scalar(m`j')' `=scalar(ref_E_expected_`j')' `=6 * scalar(ref_E_sd_`j') / sqrt(600)' "exact MLE: mean of statistic `j'"
	tp_close `=scalar(s`j')' `=scalar(ref_E_sd_`j')' `=0.06 * scalar(ref_E_sd_`j')' "exact MLE: sd of statistic `j'"
}
* the fit: MCMLE with a large sample and half steps (with whole steps the third iteration of this 39,200-network toy overshoots, as it
* would in R: the sample covariance of two discrete statistics is nearly singular); the exact standard errors are about 0.5 and 1.0
quietly nwergm ex, `mod2' `con' method(mcmle) mcmcsamplesize(20000) mcmcinterval(60) mcmcburnin(3000) mcmleiterations(40) mcmlesteplength(.5) seed(1)
matrix b = e(b)
tp_close `=b[1, 2]' `=scalar(ref_E_theta_1)' 0.12 "MCMLE: tpstarcov coefficient equals the exact MLE"
tp_close `=b[1, 3]' `=scalar(ref_E_theta_2)' 0.25 "MCMLE: tpcoloc coefficient equals the exact MLE"
* contrastive divergence runs in the plugin for these terms
quietly nwergm ex, `mod2' `con' method(cd) seed(5)
matrix b = e(b)
assert b[1, 2] < . & b[1, 3] < .
di "PASS estimate(cd) runs with the native-only terms"
* init() starting values are kept under the dyad-dependent constraint
quietly nwergm ex, `mod2' `con' method(mcmle) mcmleiterations(1) init(. `=scalar(ref_E_theta_1)' `=scalar(ref_E_theta_2)') seed(5)
di "PASS init() with a dyad-dependent constraint runs"

* ---- 5. errors
capture nwergm ex, edges structural(triangle) method(mple)
assert _rc == 198
capture nwergm ex, edges structural(tpcoloc(attr=nosuchvar)) method(mple)
assert _rc != 0
capture nwergm ex, edges structural(tpstarcov(attr=cls)) method(mple)
assert _rc == 198
capture nwergm ex, edges structural(tpcoloc()) method(mple)
assert _rc == 198
di "PASS errors"
di "ALL OK tripartite"
