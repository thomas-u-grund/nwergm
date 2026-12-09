cscript

* nwergm multi, two-mode layers: b1dspL, b2dspL, gwb1dspL, gwb2dspL (R ergm.multi 0.3.0 with ergm 4.12.0; cscripts/ref/multi_bip_ref.R, fixture
* cscripts/ref/multi/bu_* with three two-mode layers of 6 and 9 nodes). The statistics (e(obs_stats), R: summary()) and the pseudolikelihood fits
* equal R's, the Monte Carlo fit is within Monte Carlo error, the native change statistics equal brute-force differences of the statistics.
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

capture program drop mb_load
program mb_load
	nwclear
	quietly import delimited using "cscripts/ref/multi/bu_nodes.csv", clear varnames(1)
	tempfile nodes
	quietly save `nodes'
	quietly import delimited using "cscripts/ref/multi/bu_edges.csv", clear varnames(1)
	mata: __E = st_data(., ("net","from","to"))
	use `nodes', clear
	local lname1 la
	local lname2 lb
	local lname3 lc
	forvalues k = 1/3 {
		mata {
			__A = J(9, 6, 0)
			for (__i=1; __i<=rows(__E); __i++) {
				if (__E[__i,1] == `k') __A[__E[__i,3] - 6, __E[__i,2]] = 1
			}
			st_matrix("__A", __A)
		}
		quietly nwset, mat(__A) bipartite name(`lname`k'') nooutput
	}
	mata: mata drop __E __A __i
	use `nodes', clear
end
capture program drop mb_close
program mb_close
	args a b tol what
	if abs(`a' - `b') > `tol' {
		di as err "`what': `a' differs from `b' by more than `tol'"
		exit 9
	}
end
capture program drop mb_stat
program mb_stat
	args key
	local ref `*'
	macro shift
	local ref `*'
	quietly nwergm multi la lb lc, layers lterms(`key') method(mple) nolog
	matrix __o = e(obs_stats)
	local n : word count `ref'
	assert colsof(__o) == `n'
	forvalues q = 1/`n' {
		local r : word `q' of `ref'
		if abs(__o[1,`q'] - `r') > 1e-6 * max(1, abs(`r')) {
			di as err "`key': statistic `q' is " __o[1,`q'] " but R has `r'"
			exit 9
		}
	}
end

mb_load
mb_stat `"b1dspL(0 1 2 3, ls(la ; lb))"' 2 4 6 3
mb_stat `"b2dspL(0 1 2 3, ls(la ; lb))"' 11 17 6 1
mb_stat `"b1dspL(0 1 2 3 4, ls(la & lb))"' 14 1 0 0 0
mb_stat `"b2dspL(0 1 2 3 4, ls(la | lb ; lc))"' 4 7 14 9 1
mb_stat `"b1dspL(0 1 2, ls(lc ; lc))"' 7 4 4
mb_stat `"b1dspL(0 1 2, ls(la))"' 4 5 3
mb_stat `"b2dspL(0 1 2 3, ls(lb & !la ; lc))"' 21 12 3 0
mb_stat `"gwb1dspL(0.5, ls(la ; lb))"' 17.00567843
mb_stat `"gwb2dspL(0.5, ls(la ; lb))"' 28.51830715
mb_stat `"gwb1dspL(1.2, ls(lb | lc ; la))"' 32.79073046
mb_stat `"L(edges, ls(la)) L(edges, ls(lb | lc))"' 24 25
mb_stat `"CMBL()"' -38.4514301
di "PASS statistics of the terms equal R"

capture program drop mb_fit
program mb_fit
	args calls b se ll
	quietly nwergm multi la lb lc, layers lterms(`calls') method(mple) nolog
	matrix __b = e(b)
	matrix __V = e(V)
	local n : word count `b'
	assert colsof(__b) == `n'
	forvalues q = 1/`n' {
		local x : word `q' of `b'
		local y : word `q' of `se'
		if abs(__b[1,`q'] - `x') > 2e-5 | abs(sqrt(__V[`q',`q']) - `y') > 1e-4 {
			di as err "`calls': coefficient `q' is " __b[1,`q'] " (se " sqrt(__V[`q',`q']) ") but R has `x' (se `y')"
			exit 9
		}
	}
	if abs(e(ll) - `ll') > 2e-4 {
		di as err "`calls': log-likelihood " e(ll) " but R has `ll'"
		exit 9
	}
end
mb_fit `"L(edges, ls(lc)) b1dspL(1, ls(la ; lb))"' `"-0.7777045685 -0.1374845768"' `"0.2930012916 0.2353600272"' -108.3249006
mb_fit `"L(edges, ls(la)) L(edges, ls(lb)) b2dspL(1 2, ls(la ; lb))"' `"-0.18818192484 -1.50107941629 0.43217509437 -0.08111345363"' `"0.3046912005 0.4768522493 0.2080593557 0.3069084565"' -97.47142764
mb_fit `"L(edges, ls(lc)) gwb1dspL(0.5, ls(la ; lb)) gwb2dspL(0.5, ls(la ; lb))"' `"-0.7777045685 -0.1551107715 -0.3599111320"' `"0.2930012916 0.3113126529 0.1469085235"' -102.5616145
mb_fit `"L(edges, ls(la | lb)) b1dspL(2, ls(lc)) CMBL()"' `"-0.3815886219 0.7897431283 0.3041271091"' `"0.3102161224 0.3840618767 0.2547302788"' -106.172658
di "PASS pseudolikelihood fits equal R"

* coefficient names
quietly nwergm multi la lb lc, layers lterms(L(edges, ls(lc)) b1dspL(1, ls(la ; lb)) gwb2dspL(0.5, ls(la ; lb))) method(mple) nolog
local nm : colnames e(b)
di "`nm'"
assert "`nm'" == "L(lc)~edges L(la,lb)~b1dsp1 L(la,lb)~gwb2dsp_.5"

* Monte Carlo maximum likelihood (R: -0.77495 -0.54365 with se 0.2958 0.1287), within Monte Carlo error
mb_load
set seed 31
nwergm multi la lb lc, layers lterms(L(edges, ls(lc)) gwb2dspL(0.5, ls(la ; lb))) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
mb_close `=_b[L(lc)~edges]' -.77495 .25 "L(lc)~edges"
mb_close `=_b[L(la,lb)~gwb2dsp_.5]' -.54365 .2 "gwb2dspL"
di "PASS MCMLE within Monte Carlo error of R"

* engine: the change statistics of the plugin equal brute-force differences of the Mata statistics, and after an MCMC run the statistics tracked by
* the plugin equal those of the final network (two-mode layers of 4 and 5 nodes, ties within a mode in the network do not count)
mata:
mata set matastrict off
void lspb_rand_graph(class ErgmGraph G, real scalar n1, real scalar n2, real scalar K, real scalar p)
{
	real scalar l, a, b, nl
	nl = n1 + n2
	G.init(nl * K, 0)
	for (l=0; l<K; l++) for (a=1; a<=n1; a++) for (b=n1+1; b<=nl; b++) {
		if (runiform(1,1) < p * (l == 0 ? 1.5 : 1)) G.toggle(l*nl + a, l*nl + b)
	}
}
real scalar lspb_check_mple(class ErgmModel M, class ErgmGraph G)
{
	real matrix D
	class ErgmGraph scalar H
	real rowvector s0, s1
	real scalar r, a, b, p, dmax, tied
	if (ErgmNativeSetup(M, 1, G) != 1) {
		printf("native setup refused the model\n")
		return(9e9)
	}
	D = ErgmNativeBuildMPLEData(M, G)
	p = M.nparam()
	r = 0
	dmax = 0
	for (a=1; a<=G.n; a++) for (b=a+1; b<=G.n; b++) {
		r++
		H = ergm_graph_clone(G)
		tied = H.has_edge(a,b)
		if (tied) {
			s1 = M.full_statistic(H)
			H.toggle(a,b)
			s0 = M.full_statistic(H)
		}
		else {
			s0 = M.full_statistic(H)
			H.toggle(a,b)
			s1 = M.full_statistic(H)
		}
		dmax = max((dmax, max(abs((s1 - s0)[2..p] - D[r, 2..p]))))
	}
	if (r != rows(D)) return(9e9)
	return(dmax)
}
real scalar lspb_check_mcmc(class ErgmModel M, class ErgmGraph G, real scalar nsamp)
{
	real matrix S
	real rowvector theta
	if (ErgmNativeSetup(M, 1, G) != 1) return(9e9)
	theta = J(1, M.nparam(), 0)
	theta[1] = -0.2
	S = ErgmMCMCSample(M, G, theta, 3000, 100, nsamp, &ergm_propose_uniform())
	return(max(abs((S[nsamp, .] - M.full_statistic(G))[2..M.nparam()])))
}
class ErgmModel scalar lspb_model(real rowvector num, real rowvector par, string rowvector nm)
{
	class ErgmModel scalar M
	class ErgmTermData scalar tdE, tdL
	tdE = ErgmTermData()
	tdL = ErgmTermData()
	tdL.opkind = "lsp"
	tdL.opnum = (num, cols(par), 4)
	tdL.opW = par
	M = ErgmModel()
	M.init()
	M.addterm("edges", 1, &stat_edges(), &change_edges(), tdE, ("edges"))
	M.addterm("op:lsp", cols(par), &ergm_lsp_stat(), &change_op(), tdL, nm)
	return(M)
}
real scalar lspb_all()
{
	class ErgmGraph scalar G
	class ErgmModel scalar M
	real scalar ty, gw, d1, d2, cnt, c, rep
	real matrix T
	real rowvector par
	string rowvector nm
	T = (240, 170, 204 \ 238, 34, 240 \ 204, 204, 170)
	cnt = 0
	for (rep=1; rep<=3; rep++) {
		G = ErgmGraph()
		lspb_rand_graph(G, 4, 5, 3, 0.3 + 0.1 * rep)
		for (c=1; c<=rows(T); c++) {
			for (ty=5; ty<=6; ty++) {
				for (gw=0; gw<=1; gw++) {
					if (gw == 0) {
						par = (0, 1, 2)
						nm = ("d0", "d1", "d2")
					}
					else {
						par = (0.5)
						nm = ("gw")
					}
					M = lspb_model((9, 3, 0, T[c,2], T[c,3], 0, ty, 0, 2, gw), par, nm)
					d1 = lspb_check_mple(M, G)
					d2 = lspb_check_mcmc(M, G, 25)
					if (d1 > 1e-9 | d2 > 1e-9) {
						printf("layers %g type %g gw %g: MPLE design %g, MCMC %g\n", c, ty, gw, d1, d2)
						return(0)
					}
					cnt++
				}
			}
		}
	}
	return(cnt)
}
end
set seed 20261208
mata: st_numscalar("lspb_ok", lspb_all())
di "  " scalar(lspb_ok) " configurations checked"
assert scalar(lspb_ok) >= 36
di "PASS native change statistics equal brute-force differences and the tracked statistics equal the final network"

* refused calls
mb_load
capture nwergm multi la lb lc, layers lterms(b1dspL(0 1)) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(b1dspL(0 1, ls(la ; lb) type(OTP))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(b1dspL(0 1, ls(la ; lb) lbase(lc))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(dspL(0 1, ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(espL(0 1, lbase(lc) ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(twostarL(ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(gwb1dspL(-1, ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(b1dspL(0 1, ls(la ; lx))) method(mple) nolog
assert _rc == 198
* layers of one-mode networks
nwclear
clear
set obs 5
generate x = 1
matrix __Z = J(5,5,0)
quietly nwset, mat(__Z) undirected name(oa) nooutput
quietly nwset, mat(__Z) undirected name(ob) nooutput
capture nwergm multi oa ob, layers lterms(b1dspL(0 1, ls(oa ; ob))) method(mple) nolog
assert _rc == 198
* layers with different modes
mata: A = J(5, 3, 0)
mata: A[1,1] = 1
mata: st_matrix("__A", A)
quietly nwset, mat(__A) bipartite name(ta) nooutput
mata: A = J(4, 4, 0)
mata: A[1,1] = 1
mata: st_matrix("__A", A)
quietly nwset, mat(__A) bipartite name(tb) nooutput
clear
set obs 8
generate x = 1
capture nwergm multi ta tb, layers lterms(b1dspL(0 1, ls(ta ; tb))) method(mple) nolog
assert _rc == 198
di "PASS refused calls"
di "ALL OK"
