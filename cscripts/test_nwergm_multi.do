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

* nwergm multi (ERGM for a sample of networks, R: ergm.multi 0.3.0 with ergm 4.12.0; cscripts/ref/multi_ref.R, fixtures in
* cscripts/ref/multi/: four undirected networks of 12, 15, 10 and 14 nodes and four directed ones, with a node attribute x and a
* network-level covariate z = -1, -.5, .5, 1). Terms written as options are summed over the networks (R: Networks(...) ~ terms);
* nterms() is R's N(), with lm() and subset(). The maximum pseudolikelihood fits equal R's to 5 digits, the MCMLE fits are within
* Monte Carlo error.
capture program drop mx_load
program mx_load
	args tag
	nwclear
	quietly import delimited using "cscripts/ref/multi/`tag'_nodes.csv", clear varnames(1)
	tempfile nodes
	quietly save `nodes'
	quietly import delimited using "cscripts/ref/multi/`tag'_edges.csv", clear varnames(1)
	mata: __E = st_data(., ("net","from","to"))
	use `nodes', clear
	forvalues k = 1/4 {
		quietly count if net == `k'
		local n`k' = r(N)
		mata {
			__A = J(`n`k'', `n`k'', 0)
			for (__i=1; __i<=rows(__E); __i++) {
				if (__E[__i,1] == `k') __A[__E[__i,2], __E[__i,3]] = 1
			}
		}
		if "`tag'" == "u" {
			mata: __A = (__A + __A') :!= 0
			mata: st_matrix("__A", __A)
			quietly nwset, mat(__A) undirected name(`tag'`k') nooutput
		}
		else {
			mata: st_matrix("__A", __A)
			quietly nwset, mat(__A) directed name(`tag'`k') nooutput
		}
	}
	mata: mata drop __E __A __i
	use `nodes', clear
end
capture program drop mx_close
program mx_close
	args a b tol what
	if abs(`a' - `b') > `tol' {
		di as err "`what': `a' differs from `b' by more than `tol'"
		exit 9
	}
end

mx_load u
* 1. pooled MPLE (R: Networks(nets) ~ edges + nodematch("x"), estimate = "MPLE")
nwergm multi u1 u2 u3 u4, edges nodematch(x) method(mple) nolog
assert e(T) == 4 & e(N) == 307 & "`e(multi)'" == "pooled" & "`e(cmd)'" == "nwergm"
assert abs(_b[edges] - (-1.05376)) < 2e-5 & abs(_se[edges] - .18839) < 2e-5
assert abs(_b[nodematch_x] - (-.11267)) < 2e-5 & abs(_se[nodematch_x] - .26458) < 2e-5
assert abs(e(ll) - (-171.7174)) < 2e-4
di "PASS pooled MPLE equals R"

* 2. N(~edges + nodematch("x"), lm = ~z)
nwergm multi u1 u2 u3 u4, nterms(edges nodematch(x)) lm(z) method(mple) nolog
assert e(N) == 307 & "`e(multi)'" == "N"
assert abs(_b[N(1)~edges] - (-1.05838)) < 2e-5 & abs(_se[N(1)~edges] - .18908) < 2e-5
assert abs(_b[N(z)~edges] - .15328) < 2e-5 & abs(_se[N(z)~edges] - .23632) < 2e-5
assert abs(_b[N(1)~nodematch_x] - (-.10599)) < 2e-5 & abs(_se[N(1)~nodematch_x] - .26521) < 2e-5
assert abs(_b[N(z)~nodematch_x] - (-.02141)) < 2e-5 & abs(_se[N(z)~nodematch_x] - .33193) < 2e-5
assert abs(e(ll) - (-171.3471)) < 2e-4
* R's coefficient order: term by term
local cn : colnames e(b)
assert "`cn'" == "N(1)~edges N(z)~edges N(1)~nodematch_x N(z)~nodematch_x"
di "PASS N() with lm() equals R"

* 3. N(~edges, subset = ~I(z > 0))
nwergm multi u1 u2 u3 u4, nterms(edges) subset(z>0) method(mple) nolog
assert abs(_b[N(1)~edges] - (-.94738)) < 2e-5 & abs(_se[N(1)~edges] - .1911) < 2e-4
assert abs(e(ll) - (-199.0941)) < 2e-4
di "PASS N() with subset() equals R"

* 3b. one set of coefficients per network (R: ByNetDStats(~edges + nodematch("x")))
nwergm multi u1 u2 u3 u4, nterms(edges nodematch(x)) bynet method(mple) nolog
local cn : colnames e(b)
assert "`cn'" == "N_1~edges N_1~nodematch_x N_2~edges N_2~nodematch_x N_3~edges N_3~nodematch_x N_4~edges N_4~nodematch_x"
assert abs(_b[N_1~edges] - (-1.04982)) < 2e-5 & abs(_se[N_1~edges] - .43916) < 2e-5
assert abs(_b[N_3~nodematch_x] - (-.63431)) < 2e-5 & abs(_se[N_3~nodematch_x] - .67452) < 2e-5
assert abs(_b[N_4~edges] - (-.99040)) < 2e-5 & abs(e(ll) - (-170.2261)) < 2e-4
di "PASS per-network coefficients equal R"

* 4. MCMLE, pooled and N() with lm (R's: -1.222 .109 -.110 (se .282 .134 .264); -1.276 .030 .102 .059)
set seed 11
nwergm multi u1 u2 u3 u4, edges gwesp(0.5) nodematch(x) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
mx_close `=_b[edges]' -1.22206 .15 edges
mx_close `=_b[gwesp_0.5]' .10867 .08 gwesp
mx_close `=_b[nodematch_x]' -.10975 .08 nodematch
mx_close `=_se[edges]' .28235 .06 se_edges
nwergm multi u1 u2 u3 u4, nterms(edges gwesp(0.5)) lm(z) method(mcmle) mcmcsamplesize(5000) nolog
mx_close `=_b[N(1)~edges]' -1.27582 .2 "N(1)~edges"
mx_close `=_b[N(z)~edges]' .03042 .2 "N(z)~edges"
mx_close `=_b[N(1)~gwesp_0.5]' .10173 .08 "N(1)~gwesp"
mx_close `=_b[N(z)~gwesp_0.5]' .05935 .1 "N(z)~gwesp"
di "PASS MCMLE within Monte Carlo error of R"

* 5. dyadic covariates written with @ (one network per position); a sample of one network is the ordinary fit
capture program drop mx_ec
program mx_ec
	preserve
	forvalues k = 1/4 {
		local n : word `k' of 12 15 10 14
		mata: C = J(`n', `n', 0); for (i=1; i<=`n'; i++) for (j=1; j<=`n'; j++) C[i,j] = (i != j) * (mod(i + j + `k', 3) == 0); C = C :* (C' :== C); st_matrix("C", C)
		quietly nwset, mat(C) undirected name(ec`k') nooutput
	}
	restore
end
mx_ec
nwergm multi u1 u2 u3 u4, edges edgecov(ec@) method(mple) nolog
local cn : colnames e(b)
assert "`cn'" == "edges edgecov_ec"
mx_load u
mx_ec
keep if net == 2
nwergm multi u2, edges nodematch(x) edgecov(ec2) method(mple) nolog
local b1 = _b[edgecov_ec2]
local b2 = _b[nodematch_x]
nwergm u2, edges nodematch(x) edgecov(ec2) method(mple)
assert abs(_b[edgecov_ec2] - `b1') < 1e-8 & abs(_b[nodematch_x] - `b2') < 1e-8
di "PASS edgecov(@) and a sample of one network"

* 6. directed networks (R: Networks(nets) ~ edges + nodematch, N(~edges + nodematch, lm = ~z), N(~edges, subset))
mx_load d
nwergm multi d1 d2 d3 d4, edges nodematch(x) method(mple) nolog
assert e(N) == 614
assert abs(_b[edges] - (-1.11623)) < 2e-5 & abs(_se[edges] - .13304) < 2e-5 & abs(_b[nodematch_x] - (-.04353)) < 2e-5
assert abs(e(ll) - (-340.2148)) < 2e-4
nwergm multi d1 d2 d3 d4, nterms(edges nodematch(x)) lm(z) method(mple) nolog
assert abs(_b[N(1)~edges] - (-1.12640)) < 2e-5 & abs(_b[N(z)~edges] - (-.18155)) < 2e-5
assert abs(_b[N(1)~nodematch_x] - (-.03937)) < 2e-5 & abs(_b[N(z)~nodematch_x] - .39467) < 2e-5
assert abs(_se[N(z)~nodematch_x] - .23848) < 2e-5
assert abs(e(ll) - (-338.8287)) < 2e-4
nwergm multi d1 d2 d3 d4, nterms(edges) subset(z>0) method(mple) nolog
assert abs(_b[N(1)~edges] - (-1.09861)) < 2e-5 & abs(e(ll) - (-390.0115)) < 2e-4
set seed 12
nwergm multi d1 d2 d3 d4, edges mutual gwesp(0.5) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000) nolog
mx_close `=_b[edges]' -1.46675 .3 edges
mx_close `=_b[mutual]' .34477 .3 mutual
mx_close `=_b[gwesp_0.5]' .16064 .15 gwesp
nwergm multi d1 d2 d3 d4, nterms(edges mutual) lm(z) method(mcmle) mcmcsamplesize(5000) nolog
mx_close `=_b[N(1)~edges]' -1.2325 .25 "d N(1)~edges"
mx_close `=_b[N(1)~mutual]' .36156 .4 "d N(1)~mutual"
mx_close `=_b[N(z)~mutual]' .1637 .5 "d N(z)~mutual"
di "PASS directed networks"

* 7. refused calls
matrix M = J(12, 12, 0)
quietly nwset, mat(M) undirected name(uu1) nooutput
capture nwergm multi uu1 d2 d3 d4, edges nolog
assert _rc == 198
capture nwergm multi d1 d2 d3 d4, edges blockdiag(x) nolog
assert _rc == 198
capture nwergm multi d1 d2 d3 d4, edges lm(z) nolog
assert _rc == 198
capture nwergm multi d1 d2 d3 d4, nterms(edges) edges nolog
assert _rc == 198
generate double zbad = _n
capture nwergm multi d1 d2 d3 d4, nterms(edges) lm(zbad) nolog
assert _rc == 198
di "PASS refused calls"
