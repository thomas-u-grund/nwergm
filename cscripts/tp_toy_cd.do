* native CD (tripartite branch) vs Mata CD on the toy, and native CD with a native-only term
clear all
adopath ++ "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite"
adopath ++ "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite/lib/plugins/macos"
quietly do "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite/unw_ergm.do"
mata:
ag = (1,1,1,2,2,3,3,3,1,2,3,1)
cl = (1,2,2,1,3,3,3,2,1,1,3,2)
B = J(6,12,0)
for (p=1;p<=12;p++) B[ag[p],p]=1
for (p=1;p<=12;p++) B[3+cl[p],p]=1
st_matrix("B", B)
end
nwset, mat(B) bipartite name(tp) nooutput
set obs 18
gen isag = inrange(_n, 13, 15)
gen iscl = inrange(_n, 16, 18)
gen mx = cond(_n <= 12, 1, 99)
gen mn = cond(_n <= 12, 1, 0)
gen keycty = cond(isag, -1, cond(iscl, cond(_n <= 17, 1, 2), 0))
gen nat = cond(_n <= 12, mod(_n, 3) + 1, .)
gen type = cond(isag, 1, cond(iscl, 2, .))
local con constraints(degrees + bd(attribs = isag iscl, maxout = mx mx, minout = mn mn))
local t edges bdsp1(2) bnodematch1(nat, byattr(type))
* fit once to set up the native model, then test the CD sampler directly
nwergm tp, `t' `con' method(mcmle) mcmleiterations(1) seed(1)
mata:
void tp_cdtest(real rowvector ag, real rowvector cl)
{
	external class ErgmModel scalar __nwergm_last_M
	class ErgmGraph scalar G
	real matrix tin, tout, tout2, cd, ref
	real rowvector th
	real scalar p, k, p0, kk, ks, same, R, r
G.init(18, 0)
tin = J(0, 2, 0)
for (p = 1; p <= 12; p++) tin = tin \ (p, 12 + ag[p]) \ (p, 15 + cl[p])
G.set_bipartite((J(12,1,1) \ J(6,1,2)))
for (k = 1; k <= rows(tin); k++) G.toggle(tin[k,1], tin[k,2])
th = (0, 0.5, -0.3, 0.4)
p0 = cols(th)
rseed(11)
for (kk = 1; kk <= 3; kk++) {
	ks = (1, 3, 10)[kk]
	st_numscalar("__ergm_native_cdsteps", ks)
	cd = ErgmNativeSampleCore(__nwergm_last_M, G, th, 0, 1, 40000, J(1, p0, 0), tin, tout)
	st_numscalar("__ergm_native_cdsteps", 0)
	same = (sort(tout, (1,2)) == sort(tin, (1,2)))
	// reference: R separate ordinary runs of ks steps from the observed network
	R = 4000
	ref = J(R, p0, 0)
	for (r = 1; r <= R; r++) ref[r, .] = ErgmNativeSampleCore(__nwergm_last_M, G, th, 0, ks, 1, J(1, p0, 0), tin, tout2)
	printf("k=%g restored=%g\n", ks, same)
	printf("  CD mean / sd of mean:\\n"); mean(cd), sqrt(diagonal(variance(cd))' / 40000)
	printf("  ref mean / sd of mean:\\n"); mean(ref), sqrt(diagonal(variance(ref))' / R)
}
}
tp_cdtest(ag, cl)
end
