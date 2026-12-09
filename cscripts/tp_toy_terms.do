clear all
adopath ++ "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite"
adopath ++ "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite/lib/plugins/macos"
quietly do "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite/unw_ergm.do"
mata:
ag = (1,1,1,2,2,3,3,3)
cl = (1,2,2,1,3,3,3,2)
B = J(6,8,0)
for (p=1;p<=8;p++) B[ag[p],p]=1
for (p=1;p<=8;p++) B[3+cl[p],p]=1
st_matrix("B", B)
// agency x club covariate on node indices 9..11 (agencies) x 12..14 (clubs)
M = J(14,14,0)
W = (0.5, 1, 2 \ 3, 0, 1 \ 1, 1, 4)
M[9::11, 12::14] = W
Ms = M + M'
st_matrix("Ms", Ms)
// expected tpstarcov: sum over players of W[agency, club]
e = 0
for (p=1;p<=8;p++) e = e + W[ag[p], cl[p]]
printf("expected tpstarcov = %g\n", e)
// expected tpcoloc with club country: clubs 1,2 -> country 1, club 3 -> country 2
cty = (1,1,2)
e2 = 0
for (p=1;p<=8;p++) for (q=p+1;q<=8;q++) if (ag[p]==ag[q] & cty[cl[p]]==cty[cl[q]]) e2 = e2 + 1
printf("expected tpcoloc(country) = %g\n", e2)
e3 = 0
for (p=1;p<=8;p++) for (q=p+1;q<=8;q++) if (ag[p]==ag[q] & cl[p]==cl[q]) e3 = e3 + 1
printf("expected stacking = %g\n", e3)
end
nwset, mat(Ms) name(Wnet) nooutput
nwset, mat(B) bipartite name(tp) nooutput
set obs 14
gen isag = inrange(_n, 9, 11)
gen iscl = inrange(_n, 12, 14)
gen mx = cond(_n <= 8, 1, 99)
gen mn = cond(_n <= 8, 1, 0)
gen cls = cond(_n <= 8, 0, 1)
gen keyclub = cond(isag, -1, cond(iscl, _n - 11, 0))
gen keycty = cond(isag, -1, cond(iscl, cond(_n <= 13, 1, 2), 0))
nwergm tp, edges bdsp1(2) structural(tpcoloc(attr=keyclub) tpcoloc(attr=keycty) tpstarcov(x=Wnet attr=cls)) constraints(degrees + bd(attribs = isag iscl, maxout = mx mx, minout = mn mn)) method(mcmle) mcmleiterations(2) seed(5)
nwtomata tp, mat(T)
mata: Gobs = ErgmGraph(); Gobs.init(14, 0); Gobs.set_bipartite((J(8,1,1) \ J(6,1,2)))
mata:
for (i=1; i<=8; i++) {
	for (j=9; j<=14; j++) {
		if (T[i,j]) Gobs.toggle(i, j)
	}
}
end
mata: "observed (edges b1dsp2 tpcoloc_club tpcoloc_cty tpstarcov):"; __nwergm_last_M.full_statistic(Gobs)
matrix Z = J(1, 5, 0)
nwergm simulate, nsim(20000) coef(Z) basis(tp) output(stats) interval(100) burnin(5000) seed(6)
matrix S = r(stats)
mata: S = st_matrix("S"); mean(S); colmin(S); colmax(S)
mata: printf("cor(b1dsp2, tpcoloc_club) = %8.6f; max |diff| = %g\n", correlation(S[,2..3])[2,1], max(abs(S[,2]-S[,3])))
