* test_nwergm_unify_sub: one syntax for the subcommands (temporal, ergmito, multi, stergm with cross()/change(), ego) and the bare term mutual.
*  (1) bare mutual inside structural() is the option mutual (same coefficients, names, order and log-likelihood); mutual(same=), mutual(by=) stay structural;
*  (2) nwergm temporal / ergmito / multi: terms inside structural() and structural terms as options, as in nwergm itself;
*  (3) nterms() and lterms() of multi, cross() and change() of stergm: structural() holds the option terms, structural terms may be written as words;
*  (4) nwergm ego: structural() holds the ego terms;
*  (5) duplicates stop with r(198); calls that already worked are returned unchanged by the rewriting.
cscript

local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
quietly do unw_ergm.do
capture adopath ++ "lib/plugins/macos"
capture adopath ++ "lib/plugins/unix"
capture adopath ++ "lib/plugins/windows"
set linesize 120

capture program drop _uni_cmp
program _uni_cmp
	args a b byname
	quietly `a'
	tempname bA VA bB VB
	matrix `bA' = e(b)
	matrix `VA' = e(V)
	local llA = e(ll)
	local cnA : colfullnames e(b)
	quietly `b'
	matrix `bB' = e(b)
	matrix `VB' = e(V)
	local llB = e(ll)
	local cnB : colfullnames e(b)
	assert colsof(`bA') == colsof(`bB')
	if "`byname'" == "" {
		assert `"`cnA'"' == `"`cnB'"'
		assert mreldif(`bA', `bB') < 1e-10
		assert mreldif(`VA', `VB') < 1e-10
	}
	else if "`byname'" == "vals" {
		* the option and the structural() term of the same name estimate the same model but name the coefficients
		* differently (degree_1 and degree1): same numbers, other names
		assert mreldif(`bA', `bB') < 1e-10
		assert mreldif(`VA', `VB') < 1e-10
		if `"`cnA'"' != `"`cnB'"' di "  (other names: `cnB')"
	}
	else {
		* a term moved between structural() and the options changes only the order of the columns
		foreach nm of local cnA {
			assert colnumb(`bB', "`nm'") < .
			assert reldif(`bA'[1, colnumb(`bA', "`nm'")], `bB'[1, colnumb(`bB', "`nm'")]) < 1e-10
			assert reldif(`VA'[colnumb(`bA', "`nm'"), colnumb(`bA', "`nm'")], `VB'[colnumb(`bB', "`nm'"), colnumb(`bB', "`nm'")]) < 1e-10
		}
	}
	assert (`llA' == . & `llB' == .) | reldif(`llA', `llB') < 1e-10
	di "  same: `cnA'"
end

capture program drop _uni_bad
program _uni_bad
	args rc cmd
	capture noisily `cmd'
	if _rc != `rc' {
		di as error "expected r(`rc') for: `cmd'   got r(" _rc ")"
		exit 9
	}
end


* returns 1 when the rewriting leaves the text as it is
capture program drop _uni_same
program _uni_same
	args txt
	_nwergm_unify `txt'
	assert `"`r(cmd)'"' == `"`txt'"'
end

* ---------------------------------------------------------------------------
* (1) bare mutual
* ---------------------------------------------------------------------------
nwwebuse lazega, nwclear
* exact log-likelihood of a directed model whose only dyad-dependent term is mutual: both forms
_uni_cmp "nwergm lazega_adv, edges mutual seed(1)"   "nwergm lazega_adv, structural(edges mutual) seed(1)"
_uni_cmp "nwergm lazega_adv, edges mutual seed(1)"   "nwergm lazega_adv, edges structural(mutual) seed(1)"
_uni_cmp "nwergm lazega_adv, edges mutual nodematch(officenum) nodecov(age) seed(1)"   "nwergm lazega_adv, structural(mutual) edges nodematch(officenum) nodecov(age) seed(1)"
_uni_cmp "nwergm lazega_adv, edges mutual gwesp(.5) nodematch(officenum) seed(1)"   "nwergm lazega_adv, structural(mutual) edges gwesp(.5) nodematch(officenum) seed(1)"
_uni_cmp "nwergm lazega_adv, edges mutual nodematch(officenum) method(mple)"   "nwergm lazega_adv, structural(mutual nodematch(officenum)) edges method(mple)"
* mutual(same=) and mutual(by=) are other statistics and stay structural terms
quietly nwergm lazega_adv, edges structural(mutual(same=officenum)) method(mple)
assert "`: colnames e(b)'" == "edges mutual_officenum"
_uni_same "nwergm lazega_adv, edges structural(mutual(same=officenum)) method(mple)"
_uni_bad 198 "nwergm lazega_adv, edges mutual structural(mutual)"
_uni_bad 198 "nwergm lazega_adv, edges structural(mutual mutual)"
di "PASS bare mutual"

* ---------------------------------------------------------------------------
* (2) temporal
* ---------------------------------------------------------------------------
nwclear
forvalues t = 1/6 {
	quietly import delimited using "cscripts/ref/btergm/bt_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) directed name(y`t') nooutput
}
quietly import delimited using "cscripts/ref/btergm/bt_x.csv", clear varnames(1)
local tt "bootstrap(10) seed(1) nolog"
_uni_cmp "nwergm temporal y1 y2 y3 y4, edges mutual nodecov(x) `tt'"   "nwergm temporal y1 y2 y3 y4, structural(edges mutual nodecov(x)) `tt'"
_uni_cmp "nwergm temporal y1 y2 y3 y4, edges nodematch(x) twopath `tt'"   "nwergm temporal y1 y2 y3 y4, edges nodematch(x) structural(twopath) `tt'" byname
_uni_cmp "nwergm temporal y1 y2 y3 y4, edges nodematch(x) twopath `tt'"   "nwergm temporal y1 y2 y3 y4, structural(edges nodematch(x) twopath) `tt'" byname
_uni_cmp "nwergm temporal y1 y2 y3 y4, edges nodematch(x) twopath memory(stability) `tt'"   "nwergm temporal y1 y2 y3 y4, structural(edges twopath) nodematch(x) memory(stability) `tt'" byname
_uni_cmp "nwergm temporal y1 y2 y3 y4, edges gwesp(.5) nodecov(x) `tt'"   "nwergm temporal y1 y2 y3 y4, structural(edges gwesp(decay=.5 fixed) nodecov(x)) `tt'"
_uni_bad 198 "nwergm temporal y1 y2 y3 y4, edges structural(edges) `tt'"
_uni_bad 198 "nwergm temporal y1 y2 y3 y4, edges twopath structural(twopath) `tt'"
_uni_same "temporal y1 y2 y3 y4, edges structural(twopath) memory(stability) bootstrap(10)"
di "PASS temporal"

* ---------------------------------------------------------------------------
* ergmito
* ---------------------------------------------------------------------------
nwclear
forvalues t = 1/6 {
	quietly import delimited using "cscripts/ref/ergmito/ito_`t'.csv", clear varnames(1)
	mata: st_matrix("A", st_data(., .))
	quietly nwset, mat(A) directed name(i`t') nooutput
}
_uni_cmp "nwergm ergmito i1 i2 i3 i4 i5 i6, edges mutual nolog"   "nwergm ergmito i1 i2 i3 i4 i5 i6, structural(edges mutual) nolog"
_uni_cmp "nwergm ergmito i1 i2 i3 i4 i5 i6, edges mutual nolog"   "nwergm ergmito i1 i2 i3 i4 i5 i6, structural(edges) mutual nolog" byname
_uni_cmp "nwergm ergmito i1 i2 i3 i4 i5 i6, edges mutual nolog"   "nwergm ergmito i1 i2 i3 i4 i5 i6, structural(mutual) edges nolog" byname
_uni_bad 198 "nwergm ergmito i1 i2 i3 i4 i5 i6, edges mutual structural(mutual) nolog"
_uni_bad 198 "nwergm ergmito i1 i2 i3 i4 i5 i6, edges structural(edges) nolog"
di "PASS ergmito"

* ---------------------------------------------------------------------------
* multi: pooled, nterms(), lterms()
* ---------------------------------------------------------------------------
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

mx_load u
_uni_cmp "nwergm multi u1 u2 u3 u4, edges nodematch(x) method(mple) nolog"   "nwergm multi u1 u2 u3 u4, structural(edges nodematch(x)) method(mple) nolog" byname
_uni_cmp "nwergm multi u1 u2 u3 u4, edges nodematch(x) twopath method(mple) nolog"   "nwergm multi u1 u2 u3 u4, structural(edges nodematch(x) twopath) method(mple) nolog" byname
_uni_cmp "nwergm multi u1 u2 u3 u4, edges twopath nodematch(x) method(mple) nolog"   "nwergm multi u1 u2 u3 u4, edges structural(twopath) nodematch(x) method(mple) nolog" byname
_uni_cmp "nwergm multi u1 u2 u3 u4, edges edgecov(u@) method(mple) nolog"   "nwergm multi u1 u2 u3 u4, structural(edges edgecov(u@)) method(mple) nolog"
_uni_bad 198 "nwergm multi u1 u2 u3 u4, edges nodematch(x) structural(nodematch(x)) method(mple) nolog"
* nterms(): each word is a term
_uni_cmp "nwergm multi u1 u2 u3 u4, nterms(edges nodematch(x)) lm(z) method(mple) nolog"   "nwergm multi u1 u2 u3 u4, nterms(structural(edges nodematch(x))) lm(z) method(mple) nolog"
_uni_cmp "nwergm multi u1 u2 u3 u4, nterms(edges twopath) lm(z) method(mple) nolog"   "nwergm multi u1 u2 u3 u4, nterms(edges structural(twopath)) lm(z) method(mple) nolog"
_uni_cmp "nwergm multi u1 u2 u3 u4, nterms(edges twopath) lm(z) method(mple) nolog"   "nwergm multi u1 u2 u3 u4, nterms(structural(edges twopath)) lm(z) method(mple) nolog"
_uni_bad 198 "nwergm multi u1 u2 u3 u4, nterms(edges structural(edges)) method(mple) nolog"
_uni_same "multi u1 u2 u3 u4, nterms(edges structural(twopath)) lm(z) method(mple) nolog"
nwclear
ml_load lu
_uni_cmp "nwergm multi la lb lc, layers lterms(L(edges nodematch(x), ls(la)) L(edges, ls(lb))) method(mple) nolog"   "nwergm multi la lb lc, layers lterms(L(structural(edges nodematch(x)), ls(la)) L(edges, ls(lb))) method(mple) nolog"
_uni_cmp "nwergm multi la lb lc, layers lterms(L(edges twopath, ls(la)) L(edges, ls(lb))) method(mple) nolog"   "nwergm multi la lb lc, layers lterms(L(edges structural(twopath), ls(la)) L(edges, ls(lb))) method(mple) nolog"
_uni_cmp "nwergm multi la lb lc, layers lterms(L(edges twopath, ls(la)) L(edges, ls(lb))) method(mple) nolog"   "nwergm multi la lb lc, layers lterms(L(structural(edges twopath), ls(la)) L(edges, ls(lb))) method(mple) nolog"
di "PASS multi"

* ---------------------------------------------------------------------------
* stergm
* ---------------------------------------------------------------------------
nwclear
forvalues t = 1/5 {
	quietly import delimited using "cscripts/ref/stergm/su_net`t'.csv", clear varnames(1)
	mata: A = J(25, 25, 0); X = st_data(., ("row","col")); for (i=1; i<=rows(X); i++) A[X[i,1], X[i,2]] = 1; st_matrix("A", A)
	quietly nwset, mat(A) undirected name(u`t') nooutput
}
quietly import delimited using "cscripts/ref/stergm/st_x.csv", clear varnames(1)
* form(), persist(), diss() take both forms (the terms go through nwergm)
_uni_cmp "nwergm stergm u1 u2 u3, form(edges nodematch(x)) persist(edges) nolog"   "nwergm stergm u1 u2 u3, form(structural(edges nodematch(x))) persist(edges) nolog"
_uni_cmp "nwergm stergm u1 u2 u3, form(edges twopath) persist(edges) method(mple) nolog"   "nwergm stergm u1 u2 u3, form(edges structural(twopath)) persist(edges) method(mple) nolog" byname
* cross() and change(): a joint model
_uni_cmp "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(nodematch(x)) nolog"   "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(structural(nodematch(x))) nolog"
_uni_cmp "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(structural(twopath)) method(mple) nolog"   "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(twopath) method(mple) nolog"
_uni_cmp "nwergm stergm u1 u2 u3, form(edges) persist(edges) change(structural(twopath)) method(mple) nolog"   "nwergm stergm u1 u2 u3, form(edges) persist(edges) change(twopath) method(mple) nolog"
_uni_cmp "nwergm stergm u1 u2 u3, form(structural(edges nodematch(x))) persist(edges) cross(structural(twopath)) method(mple) nolog"   "nwergm stergm u1 u2 u3, form(edges nodematch(x)) persist(edges) cross(twopath) method(mple) nolog"
_uni_cmp "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(nodematch(x) structural(twopath)) method(mple) nolog"   "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(structural(nodematch(x) twopath)) method(mple) nolog"
_uni_bad 198 "nwergm stergm u1 u2 u3, form(edges) persist(edges) cross(twopath structural(twopath)) method(mple) nolog"
_uni_same "stergm u1 u2 u3, form(edges) persist(edges) cross(structural(twopath)) method(mple) nolog"
di "PASS stergm"

* ---------------------------------------------------------------------------
* ego
* ---------------------------------------------------------------------------
nwclear
capture frame drop alt
frame create alt
frame alt: quietly import delimited using "cscripts/ego/mesa_alter.csv", clear case(preserve) varnames(1)
quietly import delimited using "cscripts/ego/mesa_ego.csv", clear case(preserve) varnames(1)
rename egoID egoid
frame alt: rename egoID egoid
local e "egoid(egoid) alters(alt) popsize(205) seed(11)"
capture program drop _uni_ego
program _uni_ego
	args a b
	quietly `a'
	tempname bA bB
	matrix `bA' = e(b)
	local cnA : colnames e(b)
	quietly `b'
	matrix `bB' = e(b)
	assert `"`cnA'"' == `"`: colnames e(b)'"'
	assert mreldif(`bA', `bB') < 1e-10
	di "  same: `cnA'"
end
_uni_ego "nwergm ego, edges nodematch(Race) absdist(Grade) `e'"   "nwergm ego, structural(edges nodematch(Race) absdist(Grade)) `e'"
_uni_ego "nwergm ego, edges nodematch(Race) absdist(Grade) `e'"   "nwergm ego, edges structural(nodematch(Race) absdiff(Grade)) `e'"
_uni_bad 198 "nwergm ego, edges nodematch(Race) structural(nodematch(Race)) `e'"
_uni_bad 198 "nwergm ego, edges structural(twopath) `e'"
_uni_same "ego, edges nodematch(Race) absdist(Grade) egoid(egoid) alters(alt)"
di "PASS ego"

* ---------------------------------------------------------------------------
* calls that worked before are returned as they came
* ---------------------------------------------------------------------------
_uni_same "lazega_adv, edges mutual nodematch(officenum) method(mple)"
_uni_same "lazega_adv, edges structural(twopath ttriple) method(mple)"
_uni_same "valued net, terms(sum nonzero) reference(poisson)"
_uni_same "temporal y1 y2 y3, edges mutual memory(stability) bootstrap(10)"
_uni_same "multi u1 u2 u3, edges nodematch(x) method(mple)"
di "PASS unchanged calls"
di "ALL OK test_nwergm_unify_sub"
