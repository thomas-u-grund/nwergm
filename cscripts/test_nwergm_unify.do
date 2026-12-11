* test_nwergm_unify: one syntax for the whole model.
*  (1) the terms that are options of nwergm (edges, nodematch(), gwesp(), ...) may be given inside structural(): the
*      fit is the one of the option form (coefficients, names, V, ll);
*  (2) the structural terms twopath, isolates, density, meandeg, transitive, cycle(), altkstar() may be
*      given as options: the fit is the one of the structural() form;
*  (3) both forms in one call; exactly the same term twice is an error (r(198)); other repeats are test_nwergm_repeat.
cscript

local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_ergm.do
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

nwwebuse lazega, nwclear
nwsymmetrize lazega_adv, generate(lazega_u) mode(max)
quietly nwsummarize lazega_u
di "undirected network lazega_u"

* ---------------------------------------------------------------------------
* (1) option terms inside structural(), directed network
* ---------------------------------------------------------------------------
local m "method(mple)"
_uni_cmp "nwergm lazega_adv, edges mutual `m'"   "nwergm lazega_adv, structural(edges mutual) `m'"
_uni_cmp "nwergm lazega_adv, edges nodematch(officenum) nodecov(age) `m'"   "nwergm lazega_adv, structural(edges nodematch(officenum) nodecov(age)) `m'"
_uni_cmp "nwergm lazega_adv, edges nodematch(officenum, diff) `m'"   `"nwergm lazega_adv, structural(edges nodematch("officenum", diff=TRUE)) `m'"'
_uni_cmp "nwergm lazega_adv, edges nodematch(gender) nodefactor(gender) `m'"   "nwergm lazega_adv, structural(edges + nodematch(gender) + nodefactor(gender)) `m'"
_uni_cmp "nwergm lazega_adv, edges nodematchdiff(officenum) absdist(age) `m'"   "nwergm lazega_adv, structural(edges nodematchdiff(officenum) absdiff(age)) `m'"
_uni_cmp "nwergm lazega_adv, edges nodeicov(age) nodeocov(age) nodeifactor(officenum) nodeofactor(officenum) `m'"   "nwergm lazega_adv, structural(edges nodeicov(age) nodeocov(age) nodeifactor(officenum) nodeofactor(officenum)) `m'"
_uni_cmp "nwergm lazega_adv, edges nodecov(ln(age)) nodemix(officenum) `m'"   "nwergm lazega_adv, structural(edges nodecov(ln(age)) nodemix(officenum)) `m'"
_uni_cmp "nwergm lazega_adv, edges edgecov(lazega_fr lazega_cow) `m'"   "nwergm lazega_adv, structural(edges edgecov(lazega_fr lazega_cow)) `m'"
_uni_cmp "nwergm lazega_adv, edges sender receiver `m'"   "nwergm lazega_adv, structural(edges sender receiver) `m'"
_uni_cmp "nwergm lazega_adv, edges esp(0 1 2) `m'"   "nwergm lazega_adv, structural(edges esp(d=0:2)) `m'"
_uni_cmp "nwergm lazega_adv, edges dsp(1 2) `m'"   "nwergm lazega_adv, structural(edges dsp(1 2)) `m'"
_uni_cmp "nwergm lazega_adv, edges gwesp(.5) `m'"   "nwergm lazega_adv, structural(edges gwesp(decay=.5 fixed)) `m'"
_uni_cmp "nwergm lazega_adv, edges gwesp(.5) type(ITP) `m'"   "nwergm lazega_adv, structural(edges gwesp(.5, fixed, type=ITP)) `m'"
_uni_cmp "nwergm lazega_adv, edges gwdsp(.7) gwnsp(.4) `m'"   "nwergm lazega_adv, structural(edges gwdsp(.7 fixed) gwnsp(.4 fixed)) `m'"
_uni_cmp "nwergm lazega_adv, edges gwespfree(.5) gwcutoff(20) `m'"   "nwergm lazega_adv, structural(edges gwesp(.5 cutoff=20)) `m'"
_uni_cmp "nwergm lazega_adv, edges gwodegree(.5) gwidegree(.5) `m'"   "nwergm lazega_adv, structural(edges gwodegree(.5 fixed) gwidegree(.5 fixed)) `m'"
_uni_cmp "nwergm lazega_adv, edges transitiveties cyclicalties `m'"   "nwergm lazega_adv, structural(edges transitiveties cyclicalties) `m'"
_uni_cmp "nwergm lazega_adv, edges hamming(lazega_fr) `m'"   "nwergm lazega_adv, structural(edges hamming(lazega_fr)) `m'"

* undirected network
_uni_cmp "nwergm lazega_u, edges gwdegree(.5) `m'"   "nwergm lazega_u, structural(edges gwdegree(.5 fixed)) `m'"
_uni_cmp "nwergm lazega_u, edges gwdegreefree(.5) `m'"   "nwergm lazega_u, structural(edges gwdegree(.5)) `m'"
_uni_cmp "nwergm lazega_u, edges gwesp(.5) nodematch(officenum) `m'"   "nwergm lazega_u, structural(edges gwesp(.5 fixed) nodematch(officenum)) `m'"

* ---------------------------------------------------------------------------
* mixed calls: both forms in one call
* ---------------------------------------------------------------------------
_uni_cmp "nwergm lazega_adv, edges mutual twopath gwesp(.5) nodematch(officenum) `m'"   "nwergm lazega_adv, edges mutual structural(twopath gwesp(.5 fixed) nodematch(officenum)) `m'"
_uni_cmp "nwergm lazega_adv, edges mutual twopath gwesp(.5) nodematch(officenum) `m'"   "nwergm lazega_adv, edges nodematch(officenum) structural(mutual twopath gwesp(.5 fixed)) `m'" byname
_uni_cmp "nwergm lazega_adv, edges mutual twopath gwesp(.5) nodematch(officenum) `m'"   "nwergm lazega_adv, structural(edges mutual) twopath gwesp(.5) nodematch(officenum) `m'" byname
_uni_cmp "nwergm lazega_adv, edges twopath cycle(3 4) nodecov(age) `m'"   "nwergm lazega_adv, edges nodecov(age) structural(cycle(k=3 4)) twopath `m'" byname

* MCMLE with a seed: the same random numbers
_uni_cmp "nwergm lazega_u, edges gwesp(.5) twopath mcmcburnin(2000) mcmcinterval(100) mcmcsamplesize(400) mcmleiterations(3) seed(7)" ///
	"nwergm lazega_u, structural(edges gwesp(.5 fixed) twopath) mcmcburnin(2000) mcmcinterval(100) mcmcsamplesize(400) mcmleiterations(3) seed(7)"

* ---------------------------------------------------------------------------
* (2) every structural() term as an option: option form == structural() form
*     _uni_t net "option text" "structural() text" [noedges]
* ---------------------------------------------------------------------------
capture program drop _uni_t
program _uni_t
	args net opt str noedges byname
	local e = cond("`noedges'" == "" | "`noedges'" == ".", "edges", "")
	_uni_cmp "nwergm `net', `e' `opt' method(mple)" "nwergm `net', `e' structural(`str') method(mple)" `byname'
end

* terms of both kinds of network
foreach net in lazega_adv lazega_u {
	_uni_t `net' "twopath" "twopath"
	_uni_t `net' "isolates" "isolates"
	_uni_t `net' "density" "density" noedges
	_uni_t `net' "meandeg" "meandeg" noedges
	_uni_t `net' "balance" "balance"
	_uni_t `net' "cycle(3)" "cycle(k=3)"
	_uni_t `net' "cycle(3 4)" "cycle(k=3 4)"
	_uni_t `net' "triangle" "triangle"
	_uni_t `net' "triangle(attr=officenum)" "triangle(attr=officenum)"
	_uni_t `net' "triangle(attr=officenum diff)" "triangle(attr=officenum diff)"
	_uni_t `net' "threetrail" "threetrail"
	_uni_t `net' "threepath" "threepath"
	_uni_t `net' "nsp(d=1 2)" "nsp(d=1 2)"
	_uni_t `net' "localtriangle(x=lazega_fr)" "localtriangle(x=lazega_fr)"
	_uni_t `net' "triadcensus" "triadcensus"
}
_uni_t lazega_adv "triadcensus(levels=102 021D)" "triadcensus(levels=102 021D)"
_uni_t lazega_u "triadcensus(levels=1 2)" "triadcensus(levels=1 2)"
* undirected networks
_uni_t lazega_u "isolatededges" "isolatededges"
_uni_t lazega_u "degree1.5" "degree1.5"
_uni_t lazega_u "degcrossprod" "degcrossprod"
_uni_t lazega_u "degcor" "degcor"
_uni_t lazega_u "opentriad" "opentriad"
_uni_t lazega_u "concurrent" "concurrent"
_uni_t lazega_u "concurrent(by=officenum)" "concurrent(by=officenum)"
_uni_t lazega_u "concurrentties" "concurrentties"
_uni_t lazega_u "concurrentties(by=officenum)" "concurrentties(by=officenum)"
_uni_t lazega_u "altkstar(lambda=2 fixed)" "altkstar(lambda=2 fixed)"
_uni_t lazega_u "tripercent" "tripercent"
_uni_t lazega_u "tripercent(attr=officenum diff)" "tripercent(attr=officenum diff)"
_uni_t lazega_u "degree(1 2)" "degree(d=1 2)" . vals
_uni_t lazega_u "degree(d=1 2 by=officenum)" "degree(d=1 2 by=officenum)"
_uni_t lazega_u "degree(d=1 by=officenum homophily)" "degree(d=1 by=officenum homophily)"
_uni_t lazega_u "degrange(from=0 to=2)" "degrange(from=0 to=2)"
_uni_t lazega_u "degrange(from=1 by=officenum)" "degrange(from=1 by=officenum)"
_uni_t lazega_u "kstar(2 3)" "kstar(k=2 3)" . vals
_uni_t lazega_u "kstar(k=2 attr=officenum)" "kstar(k=2 attr=officenum)"
_uni_t lazega_u "gwdegree(decay=.5 fixed attr=officenum)" "gwdegree(decay=.5 fixed attr=officenum)"
* directed networks
_uni_t lazega_adv "m2star" "m2star"
_uni_t lazega_adv "odegree1.5" "odegree1.5"
_uni_t lazega_adv "idegree1.5" "idegree1.5"
_uni_t lazega_adv "transitive" "transitive"
_uni_t lazega_adv "intransitive" "intransitive"
_uni_t lazega_adv "nearsimmelian" "nearsimmelian"
_uni_t lazega_adv "simmelian" "simmelian"
_uni_t lazega_adv "simmelianties" "simmelianties"
_uni_t lazega_adv "asymmetric" "asymmetric"
_uni_t lazega_adv "asymmetric(attr=officenum diff)" "asymmetric(attr=officenum diff)"
_uni_t lazega_adv "mutual" "mutual"
_uni_t lazega_adv "mutual(same=officenum)" "mutual(same=officenum)"
_uni_t lazega_adv "mutual(same=officenum diff)" "mutual(same=officenum diff)"
_uni_t lazega_adv "mutual(by=officenum)" "mutual(by=officenum)"
_uni_t lazega_adv "ttriple" "ttriple"
_uni_t lazega_adv "ttriple(attr=officenum diff)" "ttriple(attr=officenum diff)"
_uni_t lazega_adv "ctriple" "ctriple"
_uni_t lazega_adv "ctriple(attr=officenum diff)" "ctriple(attr=officenum diff)"
_uni_t lazega_adv "odegree(1 2)" "odegree(d=1 2)" . vals
_uni_t lazega_adv "idegree(1 2)" "idegree(d=1 2)" . vals
_uni_t lazega_adv "odegree(d=1 2 by=officenum)" "odegree(d=1 2 by=officenum)"
_uni_t lazega_adv "idegree(d=1 by=officenum homophily)" "idegree(d=1 by=officenum homophily)"
_uni_t lazega_adv "odegrange(from=0 to=2)" "odegrange(from=0 to=2)"
_uni_t lazega_adv "idegrange(from=1 to=3)" "idegrange(from=1 to=3)"
_uni_t lazega_adv "ostar(2 3)" "ostar(k=2 3)" . vals
_uni_t lazega_adv "istar(k=2 attr=officenum)" "istar(k=2 attr=officenum)"
_uni_t lazega_adv "ostar(k=2 attr=officenum)" "ostar(k=2 attr=officenum)"
_uni_t lazega_adv "transitiveties" "transitiveties"
_uni_t lazega_adv "cyclicalties" "cyclicalties"
_uni_t lazega_adv "transitiveties(attr=officenum)" "transitiveties(attr=officenum)"
_uni_t lazega_adv "cyclicalties(attr=officenum)" "cyclicalties(attr=officenum)"
_uni_t lazega_adv "gwodegree(decay=.5 fixed attr=officenum)" "gwodegree(decay=.5 fixed attr=officenum)"
_uni_t lazega_adv "gwidegree(decay=.5 fixed attr=officenum)" "gwidegree(decay=.5 fixed attr=officenum)"
_uni_t lazega_adv "cycle(3 4, semi)" "cycle(k=3 4 semi)"

* the curved altkstar (R's default, an estimated lambda) is a structural term as well: the same text in both places
_uni_cmp "nwergm lazega_u, edges altkstar(lambda=2) init(-2 1 2) method(mple)" "nwergm lazega_u, edges structural(altkstar(lambda=2)) init(-2 1 2) method(mple)"

* MCMLE with a seed: the same random numbers
_uni_cmp "nwergm lazega_u, edges isolates mcmcburnin(2000) mcmcinterval(100) mcmcsamplesize(400) mcmleiterations(3) seed(3)" ///
	"nwergm lazega_u, edges structural(isolates) mcmcburnin(2000) mcmcinterval(100) mcmcsamplesize(400) mcmleiterations(3) seed(3)"

* the old syntax is unchanged
_uni_cmp "nwergm lazega_adv, edges triangle twopath `m'"   "nwergm lazega_adv, edges triangle structural(twopath) `m'"

* mixed, all four kinds in one call
_uni_cmp "nwergm lazega_adv, edges mutual nodematch(officenum) gwesp(.5) twopath cycle(3) triangle(attr=officenum) `m'" ///
	"nwergm lazega_adv, structural(edges nodematch(officenum) gwesp(decay=.5 fixed) cycle(k=3)) mutual twopath triangle(attr=officenum) `m'" byname

* ---------------------------------------------------------------------------
* (3) duplicates and errors
* ---------------------------------------------------------------------------
_uni_bad 198 "nwergm lazega_adv, edges gwesp(.5) structural(gwesp(.5 fixed)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges nodematch(officenum) structural(nodematch(officenum)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(nodematch(officenum) nodematch(officenum)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(edges) `m'"
_uni_bad 198 "nwergm lazega_adv, edges sender structural(sender) `m'"
_uni_bad 198 "nwergm lazega_adv, edges twopath structural(twopath) `m'"
_uni_bad 198 "nwergm lazega_adv, edges cycle(3) structural(cycle(k=4)) `m'"
_uni_bad 198 "nwergm lazega_u, edges altkstar(lambda=2 fixed) structural(altkstar(lambda=3 fixed)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges cycle(3) cycle(4) `m'"
_uni_bad 198 "nwergm lazega_adv, edges twopath twopath `m'"
_uni_bad 198 "nwergm lazega_adv, edges triangle(attr=officenum) structural(triangle(attr=officenum)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(gwesp(.5 fixed type=ITP) gwdsp(.5 fixed type=OSP)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges type(OTP) structural(gwesp(.5 fixed type=ITP)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(gwesp(fixed)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(gwesp(.5 bogus=1)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(nodematch) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(sender(1)) `m'"
_uni_bad 198 "nwergm lazega_adv, edges structural(nosuchterm) `m'"
_uni_bad 121 "nwergm lazega_adv, edges cycle(x) `m'"
_uni_bad 100 "nwergm lazega_adv, edges structural(nodematch(officenum) `m'"
* without edges the usual message
_uni_bad 198 "nwergm lazega_adv, structural(twopath) `m'"
* a term that structural() never took keeps its message
_uni_bad 198 "nwergm lazega_adv, edges structural(degrangeto(2)) `m'"
* the term that needs the other kind of network
_uni_bad 198 "nwergm lazega_u, edges transitive `m'"
_uni_bad 198 "nwergm lazega_u, edges structural(transitive) `m'"

* ---------------------------------------------------------------------------
* nwergm simulate: the same, in both directions
* ---------------------------------------------------------------------------
capture program drop _uni_sim
program _uni_sim
	args a b
	nwclear
	clear
	set obs 15
	quietly `a' generate(sa) seed(4)
	quietly `b' generate(sb) seed(4)
	nwtomata sa_1, mat(__A1)
	nwtomata sb_1, mat(__A2)
	mata: assert(__A1 == __A2)
	mata: assert(sum(__A1) > 0)
	di "  same simulated network: `a'"
end
_uni_sim "nwergm simulate 15, edges twopath theta(-1.5 .02) nsim(2)" "nwergm simulate 15, edges structural(twopath) theta(-1.5 .02) nsim(2)"
_uni_sim "nwergm simulate 15, edges cycle(3) theta(-1.5 .02) nsim(2)" "nwergm simulate 15, edges structural(cycle(k=3)) theta(-1.5 .02) nsim(2)"
_uni_sim "nwergm simulate 15, edges isolates theta(-1.5 .1) nsim(2)" "nwergm simulate 15, structural(edges isolates) theta(-1.5 .1) nsim(2)"
_uni_sim "nwergm simulate 15, edges gwesp(.5) theta(-2 .3) nsim(2)" "nwergm simulate 15, structural(edges gwesp(decay=.5 fixed)) theta(-2 .3) nsim(2)"
_uni_sim "nwergm simulate 15, edges gwesp(.5) type(OTP) theta(-2 .3) nsim(2) directed" "nwergm simulate 15, structural(edges gwesp(decay=.5 fixed type=OTP)) theta(-2 .3) nsim(2) directed"
_uni_bad 198 "nwergm simulate 15, edges twopath structural(twopath) theta(-1.5 .02) nsim(2)"

di "PASS test_nwergm_unify"
