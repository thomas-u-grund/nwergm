{smcl}
{* *! version 1.22.2  14dec2026 nwergm_bipartite.sthlp  two-mode terms of nwergm}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{viewerjumpto "Syntax" "nwergm_bipartite##syntax"}{...}
{viewerjumpto "Terms" "nwergm_bipartite##terms"}{...}
{viewerjumpto "Behaviour" "nwergm_bipartite##behaviour"}{...}
{viewerjumpto "Affiliations" "nwergm_bipartite##affil"}{...}


{title:Title}

{p2colset 5 27 29 2}{...}
{p2col:{bf:nwergm (two-mode)} {hline 2}}Two-mode (bipartite) terms of {help nwergm}{p_end}
{p2colreset}{...}


{marker syntax}{...}
{title:Syntax}

{p 8 16 2}
{cmd:nwergm} {it:netname} {cmd:,} {opt edges} {it:bipartite_term}{cmd:(}{it:main} [{cmd:,} {it:suboptions}]{cmd:)} ... [{opt method(mple|mcmle)}]

{pstd}
The terms of R's {cmd:ergm} that carry a mode in their name keep their R meaning; the mode digit moves to the end of the Stata option name
(Stata does not allow a digit followed by a letter in an option name): {cmd:b1degree} is {cmd:bdegree1()}, {cmd:b2degree} is {cmd:bdegree2()}, and so on.
Arguments of R's terms become the first argument of the option, and R's named arguments become suboptions after a comma.
Level selections ({opt levels()}, {opt base()}) count positions in the sorted distinct values, as in R.
Node attributes are numeric variables in the observation order of the nodes (mode-1 nodes first).


{marker terms}{...}
{title:Terms}

{synoptset 34 tabbed}{...}
{synopthdr:option}
{synoptline}
{synopt:{opt bconcurrent1(all)} | {opt bconcurrent2(all)}}Nodes of the mode with degree 2 or more. {cmd:bconcurrent1(by(}{it:var}{cmd:)}
[{cmd:levels(}{it:numlist}{cmd:)}]{cmd:)} gives one statistic
per level of the attribute (R: {cmd:b1concurrent(by=)}){p_end}
{synopt:{opt bmindegree1(numlist)} | {opt bmindegree2(numlist)}}Nodes with degree of at least d (R: {cmd:b1mindegree}){p_end}
{synopt:{opt bdegrange1(numlist, to(numlist) by() levels() homophily)}}Nodes with degree in [from,to) ({cmd:.} in {opt to()} is infinity; R:
{cmd:b1degrange}); {opt bdegrange2()} for mode 2{p_end}
{synopt:{opt bdegree1(numlist, by() levels() homophily)}}{cmd:b1degree} with {cmd:by=}/{cmd:homophily=}; {opt bdegree2()} for mode 2{p_end}
{synopt:{opt bstar1(numlist, attr() levels())}}k-stars whose centre and leaves share the attribute value ({cmd:b1star(k, attr=)}); {opt bstar2()} for mode 2{p_end}
{synopt:{opt bcovrange1(varname)} | {opt bcovrange2(varname)}}Sum over nodes of the range of the neighbours' attribute ({cmd:b1covrange}, {cmd:b2covrange}){p_end}
{synopt:{opt bfactordistinct1(var, levels())} | {opt bfactordistinct2()}}Sum over nodes of the number of distinct attribute values among the neighbours{p_end}
{synopt:{opt bsociality1(numlist)} | {opt bsociality2(numlist)}}Degree of single nodes; the numbers are positions within the mode and negative
numbers exclude, so {cmd:bsociality1(-1)} (R's default)
leaves out the first node{p_end}
{synopt:{opt bstarmix1(k, attr(var) nodiff base())} | {opt bstarmix2()}}Mixing matrix of k-stars ({cmd:b1starmix}, {cmd:b2starmix}){p_end}
{synopt:{opt btwostar1(var, attr2(var) levels1() levels2() levels3() base())} | {opt btwostar2()}}Two-star census by the attributes of centre and leaves ({cmd:b1twostar}, {cmd:b2twostar}){p_end}
{synopt:{opt coincidence(all)} | {opt coincidence(active(#))}}Number of common mode-1 neighbours for each pair of mode-2 nodes; {opt active()} keeps the pairs observed more than # times{p_end}
{synopt:{opt bdsp1(numlist)} | {opt bdsp2(numlist)}}Pairs of nodes of the mode with exactly d shared partners ({cmd:b1dsp}, {cmd:b2dsp}){p_end}
{synopt:{opt bgwdsp1(decay)} | {opt bgwdsp2(decay)}}Geometrically weighted dyadwise shared partners, fixed decay ({cmd:gwb1dsp(fixed=TRUE)}){p_end}
{synopt:{opt bgwdegreefree1(decay)} | {opt bgwdegreefree2()} | {opt bgwdspfree1()} | {opt bgwdspfree2()}}The curved versions (R's default
{cmd:fixed=FALSE}); the number is the starting value of the
decay{p_end}
{synopt:{opt bgwdegree1(decay, attr(var) levels())}}{cmd:gwb1degree(decay, fixed=TRUE, attr=)}; plain {cmd:bgwdegree1(decay)} is the term described in {help nwergm}{p_end}
{synopt:{opt bnodematch1(var, diff alpha(#) beta(#) byattr(var) keep() levels())}}Full {cmd:b1nodematch}: {opt byattr()} is R's {cmd:byb2attr}; {opt bnodematch2()} takes the mode-1 attribute as
{opt byattr()}{p_end}
{synopt:{opt nodemix(var)}}On a two-mode network, edges between each level of the mode-1 and each level of the mode-2 attribute (the first cell is omitted, as R){p_end}
{synoptline}


{marker behaviour}{...}
{title:Behaviour as in R}

{pstd}
The undirected one-mode terms that R accepts on a two-mode network ({opt nodecov()}, {opt nodefactor()}, {opt nodematch()}, {opt absdist()}, {opt edgecov()}, {opt hamming()}, {opt degree()},
{opt kstar()}, {opt concurrent}, {opt degrange()}, {opt esp()}, {opt dsp()}, {opt gwesp()}, {opt gwdsp()}, {opt gwnsp()}, {opt triangle})
are computed over the whole node set and give the same numbers as R. The directed-only terms ({opt mutual}, {opt nodeicov()}, {opt nodeocov()}, {opt odegree()}, ...)
stop with R's message {it:Term may not be used with networks with directed==FALSE}, and {opt gwdegree()}, {opt gwodegree()}, {opt gwidegree()} with {it:bipartite > 0}.
The two-mode terms on a one-mode network stop with {it:Term may not be used with networks with bipartite==FALSE}.
The other covariate terms of {help nwergm_covterms} ({opt absdiffcat()}, {opt diff()}, {opt sociality()}, {opt mm()} ...) are not available for a
two-mode network; of {opt structural()} only {opt tpstarcov()} and {opt tpcoloc()} are ({help nwergm_bipartite##affil:below}).

{pstd}
{cmd:nwergm simulate} accepts the same options, except the curved {opt bgwdegreefree1()}, {opt bgwdegreefree2()}, {opt bgwdspfree1()} and {opt bgwdspfree2()}, together with
{opt bipartite(#)}, the number of mode-1 nodes.
{cmd:estat gof} after a two-mode model compares the degree distributions of both modes, the dyadwise shared partners and the geodesic distances
with simulated networks (observed, minimum, mean, maximum and Monte Carlo p-value), as R's {cmd:gof()}.
Constraints ({opt blockdiag()}, {opt freedyads()}) and {opt edgecov()} with a two-mode covariate network work on two-mode models.

{pstd}
The pseudolikelihood fit solves the logistic regression to a tighter tolerance than Stata's default so that the coefficients agree with R to about 1e-6 when the fit is well identified.
{p_end}


{marker affil}{...}
{title:Two-mode networks with two kinds of affiliations (terms and sampler not in R)}

{pstd}
A two-mode network may link actors (mode 1) to affiliations of two or more kinds, for example players to agencies and to clubs. Two structural terms count
configurations that involve the kinds; they are written in {opt structural()}, work on an undirected two-mode network, and have no counterpart in R.
Their statistics are evaluated in the native plugin only ({opt nonative} stops with an error).

{p2colset 5 34 36 2}{...}
{p2col:{cmd:tpstarcov(x=}{it:net}{cmd: attr=}{it:var}{cmd:)}}Sum over the actors of the values {it:net}[{it:u},{it:v}] of the covariate network over the unordered pairs {it:u}, {it:v} of
the partners of the actor. {it:var} is 0 for the actors and not 0 for the affiliations. The covariate network is used as given if it is symmetric and
as {it:M} + {it:M}' otherwise (each pair given once){p_end}
{p2col:{cmd:tpcoloc(attr=}{it:var}{cmd:)}}Number of pairs of actors {it:p}, {it:q} that have an affiliation {it:a} in common, summed over the pairs
of partners ({it:y} of {it:p}, {it:z} of {it:q})
with the same key greater than 0. {it:var} is 0 for the actors, -1 for the affiliations {it:a} that must be shared (the centres) and the key (1, 2, ...) for the affiliations that must match.
With the club as key it counts the pairs of actors who share an agency and a club; with the country of the club as key, the pairs who share an agency and the country of their clubs{p_end}
{p2colreset}{...}

{pstd}
The coefficient names are {cmd:tpstarcov_}{it:net} and {cmd:tpcoloc_}{it:var}. A missing value in {it:var} stops the command with return code 416.

{pstd}
{cmd:constraints(degrees + bd(}{it:...}{cmd:))} on a two-mode network (with {opt attribs()} naming the groups of affiliations, {opt minout()} and
{opt maxout()} the number of ties of each actor into each
group) draws networks with the observed degree of every node by a typed swap: two actors exchange one affiliation of the same group. The sample space is that of the networks with the observed
degree sequence in which every actor keeps within its bounds; the number of ties is constant, so {opt edges} drops out of the model.
{cmd:constraints(b1degrees + b2degrees + bd(}{it:...}{cmd:))} uses the same
swap. With a dyad-dependent constraint {cmd:method(mcmle)} and {cmd:method(cd)} do not compute the pseudolikelihood fit. They start from zeros, or from the values of
{opt init()}; with degree bounds {cmd:method(mcmle)} without {opt init()} starts from a contrastive-divergence fit. {cmd:method(cd)} runs in the plugin for models with {opt tpstarcov()} or {opt tpcoloc()}.

{phang2}{cmd:. nwergm ex, edges structural(tpstarcov(x=we attr=cls) tpcoloc(attr=kclub)) constraints(degrees + bd(attribs = isag iscl, maxout = mx mx, minout = mn mn)) method(mcmle)}{p_end}


{title:Compiled plugin, manual and version}

{pstd}
See {help nwergm##plugin:compiled plugin and Mata library}, {help nwergm##manual:manual} and {help nwergm##version:version} in {help nwergm}.


{title:Also see}

{pstd}
{help nwergm}

{hline}
{pstd}{it:nwergm version 1.22.2, 14 December 2026}{p_end}{* nwversion}
