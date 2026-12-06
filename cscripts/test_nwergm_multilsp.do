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
capture adopath ++ "lib/plugins/macos"
capture adopath ++ "lib/plugins/unix"
capture adopath ++ "lib/plugins/windows"


* nwergm multi, layers: layer-aware shared partner and two-star terms (twostarL, espL, dspL, nspL, gwespL, gwdspL, gwnspL; R ergm.multi 0.3.0 with ergm 4.12.0;
* cscripts/ref/multi_lsp_ref.R, fixtures ld_* (three directed layers of 14 nodes) and lu_* (undirected)). The old header line follows:
* nwergm multi, layers: multilayer networks (R ergm.multi 0.3.0 with ergm 4.12.0: Layer(), L(formula, Ls), mutualL(Ls=), CMBL();
* cscripts/ref/multi_layer_ref.R, fixtures cscripts/ref/multi/ld_* (three directed layers of 14 nodes) and lu_* (undirected)).
* The pseudolikelihood fits equal R's to 5 digits (coefficients, standard errors, log-likelihood), the MCMLE fits are within Monte Carlo error.
capture program drop ml_load
program ml_load
	args tag
	nwclear
	quietly import delimited using "cscripts/ref/multi/`tag'_nodes.csv", clear varnames(1)
	tempfile nodes
	quietly save `nodes'
	quietly import delimited using "cscripts/ref/multi/`tag'_edges.csv", clear varnames(1)
	mata: __E = st_data(., ("net","from","to"))
	use `nodes', clear
	local lname1 la
	local lname2 lb
	local lname3 lc
	forvalues k = 1/3 {
		mata {
			__A = J(14, 14, 0)
			for (__i=1; __i<=rows(__E); __i++) {
				if (__E[__i,1] == `k') __A[__E[__i,2], __E[__i,3]] = 1
			}
		}
		if "`tag'" == "lu" {
			mata: __A = (__A + __A') :!= 0
			mata: st_matrix("__A", __A)
			quietly nwset, mat(__A) undirected name(`lname`k'') nooutput
		}
		else {
			mata: st_matrix("__A", __A)
			quietly nwset, mat(__A) directed name(`lname`k'') nooutput
		}
	}
	mata: mata drop __E __A __i
	use `nodes', clear
end
capture program drop ml_close
program ml_close
	args a b tol what
	if abs(`a' - `b') > `tol' {
		di as err "`what': `a' differs from `b' by more than `tol'"
		exit 9
	}
end


* the statistics (e(obs_stats), R: summary()) of one call, compared with R's
capture program drop lsp_stat
program lsp_stat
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

ml_load ld
lsp_stat `"twostarL(ls(la ; lb) type(out))"' 36
lsp_stat `"twostarL(ls(la ; lb&lc) type(in) nodistinct)"' 25
lsp_stat `"twostarL(ls(lb ; lc) type(path))"' 43
lsp_stat `"twostarL(ls(la ; la) type(out))"' 34
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(la ; lb) type(OTP))"' 20 4 2 0
lsp_stat `"nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(OTP))"' 109 37 9 1
lsp_stat `"dspL(0 1 2 3, ls(la ; lb) type(OTP))"' 129 41 11 1
lsp_stat `"gwespL(0.5, lbase(lc) ls(la ; lb) type(OTP))"' 6.786938681
lsp_stat `"gwnspL(0.5, lbase(lc) ls(la ; lb) type(OTP))"' 51.08951152
lsp_stat `"gwdspL(0.5, ls(la ; lb) type(OTP))"' 57.87645021
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(la ; lb) type(ITP))"' 20 4 1 1
lsp_stat `"nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(ITP))"' 109 37 10 0
lsp_stat `"dspL(0 1 2 3, ls(la ; lb) type(ITP))"' 129 41 11 1
lsp_stat `"gwespL(0.5, lbase(lc) ls(la ; lb) type(ITP))"' 6.941756802
lsp_stat `"gwnspL(0.5, lbase(lc) ls(la ; lb) type(ITP))"' 50.9346934
lsp_stat `"gwdspL(0.5, ls(la ; lb) type(ITP))"' 57.87645021
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(la ; lb) type(OSP))"' 17 8 0 1
lsp_stat `"nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(OSP))"' 103 42 10 1
lsp_stat `"dspL(0 1 2 3, ls(la ; lb) type(OSP))"' 120 50 10 2
lsp_stat `"gwespL(0.5, lbase(lc) ls(la ; lb) type(OSP))"' 9.548287462
lsp_stat `"gwnspL(0.5, lbase(lc) ls(la ; lb) type(OSP))"' 57.48298086
lsp_stat `"gwdspL(0.5, ls(la ; lb) type(OSP))"' 67.03126833
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(la ; lb) type(ISP))"' 20 5 0 1
lsp_stat `"nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(ISP))"' 114 33 8 1
lsp_stat `"dspL(0 1 2 3, ls(la ; lb) type(ISP))"' 134 38 8 2
lsp_stat `"gwespL(0.5, lbase(lc) ls(la ; lb) type(ISP))"' 6.548287462
lsp_stat `"gwnspL(0.5, lbase(lc) ls(la ; lb) type(ISP))"' 45.69604218
lsp_stat `"gwdspL(0.5, ls(la ; lb) type(ISP))"' 52.24432965
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(la ; lb) inorder)"' 23 2 1 0
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(lb ; la) inorder)"' 21 4 1 0
lsp_stat `"nspL(0 1 2 3, lbase(lc) ls(la ; lb) type(ITP) inorder)"' 123 28 5 0
lsp_stat `"dspL(0 1 2 3, ls(la ; lb) type(OTP) inorder)"' 145 31 6 0
lsp_stat `"espL(0 1 2 3, lbase(lc))"' 20 4 2 0
lsp_stat `"espL(0 1 2 3, ls(la & lb))"' 14 1 0 0
lsp_stat `"espL(0 1 2, lbase(la | lb) ls(lc & !la ; lb))"' 28 8 0
lsp_stat `"dgwespL(0.7, lbase(lc) ls(la ; lb))"' 7.006829392
di "PASS statistics of the terms equal R (ld)"

ml_load lu
lsp_stat `"twostarL(ls(la ; lb))"' 23
lsp_stat `"twostarL(ls(la ; lb&lc) nodistinct)"' 13
lsp_stat `"espL(0 1 2 3, lbase(lc) ls(la ; lb))"' 12 5 0 0
lsp_stat `"nspL(0 1 2 3, lbase(lc) ls(la ; lb))"' 59 15 0 0
lsp_stat `"dspL(0 1 2 3, ls(la ; lb))"' 71 20 0 0
lsp_stat `"gwespL(0.5, lbase(lc) ls(la ; lb))"' 5
lsp_stat `"gwnspL(0.5, lbase(lc) ls(la ; lb))"' 15
lsp_stat `"gwdspL(0.5, ls(la ; lb))"' 20
lsp_stat `"espL(0 1 2, lbase(lc) ls(la & lb ; lc))"' 15 2 0
lsp_stat `"espL(0 1 2 3, ls(la))"' 6 0 0 0
di "PASS statistics of the terms equal R (lu)"

* pseudolikelihood fits: coefficients, standard errors and log-likelihood equal R's
capture program drop lsp_fit
program lsp_fit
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

ml_load ld
lsp_fit `"L(edges, ls(lc)) twostarL(ls(la ; lb) type(out))"' `"-1.7917594691 -0.9854251438"' `"0.21182830209 0.09618982108"' -233.9097091
lsp_fit `"L(edges, ls(la)) L(edges, ls(lb)) gwespL(0.5, lbase(lc) ls(la ; lb))"' `"-1.601999939 -1.389873944 -1.444698640"' `"0.2291298684 0.2117675051 0.2744584534"' -253.1898156
lsp_fit `"L(edges, ls(lc)) espL(1, lbase(lc) ls(la ; lb) type(OSP)) dspL(1, ls(la ; lb) type(ISP))"' `"-1.7617132584 -0.1126329172 -0.4455856043"' `"0.21578151331 0.15819153952 0.05535492615"' -274.1953979
lsp_fit `"L(edges, ls(lc)) gwnspL(0.5, lbase(lc) ls(la ; lb) type(ITP) inorder) twostarL(ls(la ; lc) type(path))"' `"-1.4394760135 -0.8076731091 -0.4092381532"' `"0.2605385950 0.1118977504 0.1071274919"' -252.8410962
di "PASS pseudolikelihood fits equal R (ld)"

ml_load lu
lsp_fit `"L(edges, ls(lc)) twostarL(ls(la ; lb)) gwespL(0.5, lbase(lc) ls(la ; lb))"' `"-1.5744055135 -0.8317785886  0.4264249589"' `"0.2861273695 0.1232881744 0.3594464759"' -117.4157422
lsp_fit `"L(edges, ls(lc)) espL(1, lbase(lc) ls(la ; lb)) dspL(1, ls(la ; lb))"' `"-1.5711687414  0.4142249633 -0.6776631059"' `"0.2793576951 0.2759516466 0.1140762797"' -142.7802815
di "PASS pseudolikelihood fits equal R (lu)"

* Monte Carlo maximum likelihood (R: -1.7987 -0.6241 with se 0.2107 0.0793), within Monte Carlo error
ml_load ld
set seed 31
nwergm multi la lb lc, layers lterms(L(edges, ls(lc)) twostarL(ls(la ; lb) type(out))) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
ml_close `=_b[L(lc)~edges]' -1.79865 .3 "L(lc)~edges"
ml_close `=_b[twostarL(la<>lb,distinct)]' -.62410 .2 "twostarL"
di "PASS MCMLE within Monte Carlo error of R"

* engine: the change statistics of the plugin equal brute-force differences of the Mata statistics; after an MCMC run the statistics
* tracked by the plugin equal those of the final network (this runs every type, base, order and the undirected case)
mata:
mata set matastrict off
void lsp_rand_graph(class ErgmGraph G, real scalar nl, real scalar K, real scalar dir, real scalar p)
{
	real scalar l, a, b
	G.init(nl * K, dir)
	for (l=0; l<K; l++) for (a=1; a<=nl; a++) for (b=1; b<=nl; b++) {
		if (a == b) continue
		if (!dir & b < a) continue
		if (runiform(1,1) < p * (l == 0 ? 1.5 : 1)) G.toggle(l*nl + a, l*nl + b)
	}
}
real scalar lsp_check_mple(class ErgmModel M, class ErgmGraph G)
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
	for (a=1; a<=G.n; a++) for (b=1; b<=G.n; b++) {
		if (a == b) continue
		if (!G.directed & b < a) continue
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
		dmax = max((dmax, max(abs((s1 - s0) - D[r, 1..p]))))
	}
	if (r != rows(D)) return(9e9)
	return(dmax)
}
real scalar lsp_check_mcmc(class ErgmModel M, class ErgmGraph G, real scalar nsamp)
{
	real matrix S
	real rowvector theta
	if (ErgmNativeSetup(M, 1, G) != 1) return(9e9)
	theta = J(1, M.nparam(), 0)
	theta[1] = -0.2
	S = ErgmMCMCSample(M, G, theta, 3000, 100, nsamp, &ergm_propose_uniform())
	return(max(abs(S[nsamp, .] - M.full_statistic(G))))
}
// the model: edges of the union network and one layer term
class ErgmModel scalar lsp_model(real rowvector num, real rowvector par, string rowvector nm)
{
	class ErgmModel scalar M
	class ErgmTermData scalar tdE, tdL
	tdE = ErgmTermData()
	tdL = ErgmTermData()
	tdL.opkind = "lsp"
	tdL.opnum = (num, cols(par))
	tdL.opW = par
	M = ErgmModel()
	M.init()
	M.addterm("edges", 1, &stat_edges(), &change_edges(), tdE, ("edges"))
	M.addterm("op:lsp", cols(par), &ergm_lsp_stat(), &change_op(), tdL, nm)
	return(M)
}
end

set seed 20261207
mata:
real scalar lsp_all()
{
	class ErgmGraph scalar G
	class ErgmModel scalar M
	real scalar dir, ty, sk, gw, io, d1, d2, cnt, c
	real matrix T, tb
	real rowvector par
	string rowvector nm
	// (base, path1, path2) as truth tables: lc, la, lb ; la|lb, la&!lb, lc ; lb, lb, la
	T = (240, 170, 204 \ 238, 34, 240 \ 204, 204, 170)
	cnt = 0
	for (dir=1; dir>=0; dir--) {
		G = ErgmGraph()
		lsp_rand_graph(G, 6, 3, dir, 0.3)
		for (c=1; c<=rows(T); c++) {
			for (ty=0; ty<=(dir ? 3 : 0); ty++) {
				for (sk=0; sk<=3; sk++) {
					for (gw=0; gw<=1; gw++) {
						for (io=0; io<=1; io++) {
							if (sk == 3 & (gw == 1 | (dir & ty == 0))) continue
							if (sk < 3 & io & dir & ty >= 2) continue
							if (sk < 3 & gw == 0) {
								par = (0, 1, 2)
								nm = ("d0", "d1", "d2")
							}
							else if (sk < 3) {
								par = (0.5)
								nm = ("gw")
							}
							else {
								par = (0)
								nm = ("ts")
							}
							M = lsp_model((6, 3, T[c,1], T[c,2], T[c,3], dir, (sk < 3 ? (dir ? ty : 4) : ty), io, sk, gw), par, nm)
							d1 = lsp_check_mple(M, G)
							d2 = lsp_check_mcmc(M, G, 25)
							if (d1 > 1e-9 | d2 > 1e-9) {
								printf("dir %g layers %g type %g sk %g gw %g inorder %g: MPLE design %g, MCMC %g\n", dir, c, ty, sk, gw, io, d1, d2)
								return(0)
							}
							cnt++
						}
					}
				}
			}
		}
	}
	return(cnt)
}
end
mata: st_numscalar("lsp_ok", lsp_all())
di "  " scalar(lsp_ok) " configurations checked"
assert scalar(lsp_ok) > 100
di "PASS native change statistics equal brute-force differences and the tracked statistics equal the final network"

* refused calls
ml_load ld
capture nwergm multi la lb lc, layers lterms(twostarL(ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(twostarL(ls(la) type(out))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(espL(0 1)) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(espL(0 1, lbase(lc) type(RTP))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(espL(0 1, lbase(lc) ls(la ; lb) type(OSP) inorder)) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(dspL(0 1, lbase(lc) ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(espL(0 1, lbase(lc) ls(la ; lx))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(gwespL(-1, lbase(lc))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(espL(1 -1, lbase(lc))) method(mple) nolog
assert _rc == 198
di "PASS refused calls"
