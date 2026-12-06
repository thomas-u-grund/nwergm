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

ml_load ld
* 1. L() on single layers = R: ergm(La ~ L(~edges, ~la) + L(~edges, ~lb) + L(~edges, ~lc), estimate = "MPLE")
nwergm multi la lb lc, layers lterms(L(edges, ls(la)) L(edges, ls(lb)) L(edges, ls(lc))) method(mple) nolog
assert e(T) == 3 & e(N) == 546 & "`e(multi)'" == "layers"
assert abs(_b[L(la)~edges] - (-1.93341)) < 2e-5 & abs(_se[L(la)~edges] - .22308) < 2e-5
assert abs(_b[L(lb)~edges] - (-1.70475)) < 2e-5 & abs(_se[L(lb)~edges] - .20544) < 2e-5
assert abs(_b[L(lc)~edges] - (-1.79176)) < 2e-5 & abs(_se[L(lc)~edges] - .21183) < 2e-5
assert abs(e(ll) - (-221.835)) < 2e-4
di "PASS L() on single layers equals R"

* 2. logical layers (la & lb), a layer-specific term, mutualL across layers
nwergm multi la lb lc, layers lterms(L(edges, ls(la)) L(edges mutual, ls(lb)) L(edges, ls(la & lb)) mutualL(ls(la ; lb))) method(mple) nolog
local cn : colnames e(b)
assert "`cn'" == "L(la)~edges L(lb)~edges L(lb)~mutual L(la&lb)~edges L(la,lb)~mutual"
assert abs(_b[L(la)~edges] - (-2.80691)) < 2e-5 & abs(_se[L(la)~edges] - .32617) < 2e-5
assert abs(_b[L(lb)~edges] - (-2.94790)) < 2e-5 & abs(_b[L(lb)~mutual] - 2.55740) < 2e-5 & abs(_se[L(lb)~mutual] - .61611) < 2e-5
assert abs(_b[L(la&lb)~edges] - 3.45791) < 2e-5 & abs(_se[L(la&lb)~edges] - .41424) < 2e-5
assert abs(_b[L(la,lb)~mutual] - (-1.42068)) < 2e-5 & abs(_se[L(la,lb)~mutual] - .56685) < 2e-5
assert abs(e(ll) - (-227.8373)) < 2e-4
di "PASS logical layers and mutualL equal R"

* 3. L() without Ls sums over the layers (R: L(.)); CMBL
nwergm multi la lb lc, layers lterms(L(edges mutual)) method(mple) nolog
assert abs(_b[L(.)~edges] - (-1.90039)) < 2e-5 & abs(_b[L(.)~mutual] - .56211) < 2e-5 & abs(_se[L(.)~mutual] - .31263) < 2e-5
assert abs(e(ll) - (-220.6207)) < 2e-4
nwergm multi la lb lc, layers lterms(L(edges) CMBL()) method(mple) nolog
assert abs(_b[L(.)~edges] - (-.94566)) < 2e-5 & abs(_b[CMBL(~.)] - 1.48200) < 2e-5 & abs(_se[CMBL(~.)] - .17168) < 2e-5
assert abs(e(ll) - (-181.3572)) < 2e-4
nwergm multi la lb lc, layers lterms(L(edges) CMBL(ls(la ; lb&lc))) method(mple) nolog
assert abs(_b[L(.)~edges] - (-1.61479)) < 2e-5 & abs(_b[CMBL(list(~la,~lb&lc))] - 2.62444) < 2e-5 & abs(_se[CMBL(list(~la,~lb&lc))] - .37719) < 2e-5
assert abs(e(ll) - (-191.3343)) < 2e-4
di "PASS L(.) and CMBL equal R"

* 4. MCMLE (R: -1.957 -1.730 -1.786 .163 with se .248 .219 .212 .590; and -1.021 .435 1.473)
set seed 21
nwergm multi la lb lc, layers lterms(L(edges, ls(la)) L(edges, ls(lb)) L(edges, ls(lc)) mutualL(ls(la ; lb))) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
ml_close `=_b[L(la)~edges]' -1.95663 .25 "L(la)~edges"
ml_close `=_b[L(lb)~edges]' -1.73049 .25 "L(lb)~edges"
ml_close `=_b[L(lc)~edges]' -1.78604 .25 "L(lc)~edges"
ml_close `=_b[L(la,lb)~mutual]' .16272 .6 "mutualL"
nwergm multi la lb lc, layers lterms(L(edges mutual) CMBL()) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
ml_close `=_b[L(.)~edges]' -1.02094 .3 "L(.)~edges"
ml_close `=_b[L(.)~mutual]' .43521 .5 "L(.)~mutual"
ml_close `=_b[CMBL(~.)]' 1.47276 .4 "CMBL"
di "PASS MCMLE within Monte Carlo error of R"

* 5. undirected layers
ml_load lu
nwergm multi la lb lc, layers lterms(L(edges, ls(la)) L(edges, ls(lb)) L(edges nodematch(x), ls(lc)) CMBL()) method(mple) nolog
assert abs(_b[L(la)~edges] - (-1.98685)) < 2e-5 & abs(_se[L(la)~edges] - .45108) < 2e-5
assert abs(_b[L(lc)~nodematch_x] - (-.47152)) < 2e-5 & abs(_se[L(lc)~nodematch_x] - .60103) < 2e-5
assert abs(_b[CMBL(~.)] - 1.48441) < 2e-5 & abs(e(ll) - (-86.9894)) < 2e-4
set seed 22
nwergm multi la lb lc, layers lterms(L(edges, ls(la)) L(edges, ls(lb)) L(edges, ls(lc)) CMBL()) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
ml_close `=_b[L(la)~edges]' -2.09018 .4 "u L(la)~edges"
ml_close `=_b[L(lb)~edges]' -.79419 .4 "u L(lb)~edges"
ml_close `=_b[CMBL(~.)]' 1.53118 .4 "u CMBL"
di "PASS undirected layers"

* 6. refused calls
capture nwergm multi la lb lc, layers lterms(L(edges, ls(la & !lx))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(L(edges, ls(!la))) method(mple) nolog
assert _rc != 0
capture nwergm multi la lb lc, layers lterms(mutualL(ls(la))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers lterms(twostarL(ls(la ; lb))) method(mple) nolog
assert _rc == 198
capture nwergm multi la lb lc, layers edges method(mple) nolog
assert _rc == 198
di "PASS refused calls"
