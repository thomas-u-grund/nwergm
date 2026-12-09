clear all
adopath ++ "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite"
adopath ++ "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite/lib/plugins/macos"
quietly do "/Users/tgrund/FILES_NEW/SOFTWARE/nwergm_tripartite/unw_ergm.do"
* 8 players (mode 1), affiliations: 3 agencies + 3 clubs (mode 2). Matrix rows = affiliations, cols = players.
mata:
ag = (1,1,1,2,2,3,3,3)
cl = (1,2,2,1,3,3,3,2)
B = J(6,8,0)
for (p=1;p<=8;p++) B[ag[p],p]=1
for (p=1;p<=8;p++) B[3+cl[p],p]=1
st_matrix("B", B)
end
nwset, mat(B) bipartite name(tp) nooutput
nwsummarize tp
* node variables: rows = nodes 1..14 (players 1..8, then affiliations)
set obs 14
gen isag = inrange(_n, 9, 11)
gen iscl = inrange(_n, 12, 14)
gen mx = cond(_n <= 8, 1, 99)
gen mn = cond(_n <= 8, 1, 0)
nwergm tp, edges bdsp1(2) constraints(degrees + bd(attribs = isag iscl, maxout = mx mx, minout = mn mn)) method(mcmle) mcmleiterations(3) seed(5)
matrix Z = (0, 0)
matrix Z = (0, 0)
foreach sd in 6 77 {
mata: ErgmNativePluginPath()
nwergm simulate, nsim(20000) coef(Z) basis(tp) output(stats) interval(100) burnin(5000) seed(`sd')
matrix S = r(stats)
mata: S = st_matrix("S"); printf("seed `sd': mean %7.4f | P(0..4) %6.4f %6.4f %6.4f %6.4f %6.4f\n", mean(S[,2]), mean(S[,2]:==0), mean(S[,2]:==1), mean(S[,2]:==2), mean(S[,2]:==3), mean(S[,2]:==4))
}
