{smcl}
{* *! version 1.21.1  10dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm temporal" "help nwergm_temporal"}{...}
{vieweralsosee "nwergm ergmito" "help nwergm_ergmito"}{...}
{vieweralsosee "nwergm operators" "help nwergm_operators"}{...}

{title:Title}

{p2colset 9 27 28 2}{...}
{p2col :nwergm multi {hline 2}}ERGM for a sample of networks (R: ergm.multi){p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}
{cmd:nwergm multi} {it:netlist} {cmd:,} {it:terms} [{it:options}]

{p 8 16 2}
{cmd:nwergm multi} {it:netlist} {cmd:,} {opt nt:erms(terms)} [{opt lm(varlist)} {opt subset(condition)} {opt by:net} {it:options}]

{p 8 16 2}
{cmd:nwergm multi} {it:layerlist} {cmd:,} {opt lay:ers} {opt lt:erms(calls)} [{it:options}]

{pstd}{it:netlist} is one or more one-mode networks of the same direction; they may have different numbers of nodes. The data in memory have one row per node of all networks,
stacked in the order of the list (with no data in memory, rows are created for the call), so that the node variables used in the terms ({cmd:nodematch(sex)}) are those of the stacked
nodes. {it:terms} and {it:options} are the terms and options of {helpb nwergm} ({cmd:edges}, {cmd:mutual}, {cmd:gwesp(0.5)}, {cmd:nodematch(x)}, {cmd:method()}, {cmd:mcmcsamplesize()}, ...).

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{synopt :{opt nt:erms(terms)}}terms evaluated on each network and combined with network-level covariates (R's {cmd:N()}); see below{p_end}
{synopt :{opt lm(varlist)}}network-level covariates of {cmd:nterms()}: variables that are constant within each network{p_end}
{synopt :{opt subset(condition)}}only the networks for which the condition (in network-level variables) is true enter the statistics{p_end}
{synopt :{opt by:net}}one set of coefficients for each network (R's {cmd:ByNetDStats()}); with {cmd:nterms()}{p_end}
{synopt :{opt lay:ers}}the networks are layers of one multilayer network; the model is written in {cmd:lterms()}{p_end}
{synopt :{opt lt:erms(calls)}}calls {cmd:L()}, {cmd:mutualL()} and {cmd:CMBL()} (R's layer terms); see below{p_end}
{synopt :{opt edgecov(list)}}dyadic covariates; a {cmd:@} in a name stands for the position of the network in the list ({cmd:edgecov(c@)} is {cmd:c1 c2 ...}){p_end}
{synopt :{opt nolog}}suppress the line that names the sample{p_end}
{synoptline}

{pstd}Every term of {helpb nwergm_structural} is an option here, and a word of {opt nterms()} and of {cmd:L()} in {opt lterms()}, as in {cmd:nwergm}.{p_end}

{title:Description}

{pstd}
{cmd:nwergm multi} estimates one ERGM for a sample of networks with a common parameter vector, as R's ergm.multi does for {cmd:Networks(...)}. The networks are stacked into one network
whose adjacency matrix is block diagonal; the dyads between networks are fixed at zero ({cmd:blockdiag} constraint). A term written as an option is evaluated on the stacked network, so its
statistic is the sum over the networks (R: {cmd:Networks(nets) ~ edges + nodematch("x")}), and the model is estimated by pseudolikelihood or Monte Carlo maximum likelihood like any other
({cmd:method()}, as in {helpb nwergm_estimation}). Statistics that depend on the size of the network (for example, the number of dyads in the denominator) are those of the stacked network.

{pstd}
{cmd:nterms()} is R's {cmd:N(formula, lm=, subset=)}. The terms are evaluated on each network separately (operator {cmd:S()}, see {helpb nwergm_operators}) and the statistic of a
term is the sum over the networks of the network's statistic times the covariates of {cmd:lm()}: one coefficient for the constant (named {cmd:N(1)~}{it:term}) and one for each variable
({cmd:N(z)~}{it:term}), in R's order, term by term. {cmd:subset()} keeps the networks for which the condition holds; the dyads of the other networks stay in the pseudolikelihood with zero
statistics, as in R. Terms inside {cmd:nterms()} must not have a free decay parameter (use {cmd:gwesp(0.5)}), and dyadic covariates cannot be used inside {cmd:nterms()}.
Terms outside {cmd:nterms()} cannot be combined with it.

{pstd}
With {cmd:bynet}, each network has its own coefficients, named {cmd:N_1~}{it:term}, {cmd:N_2~}{it:term}, ... (R: {cmd:ByNetDStats(~terms)}, whose coefficients are named {cmd:N#1~}{it:term}); with a
dyad-independent model they are the estimates of the networks fitted one by one, and the log-likelihood is their sum.

{pstd}
The block diagonal network is kept with the name {cmd:__nwm_union} and is what {cmd:e(depvar)} names. {cmd:blockdiag()}, {cmd:freedyads()}, {cmd:constraints()}, {cmd:obsconstraints()},
{cmd:operators()} and {cmd:fixdensity} cannot be used. With {cmd:nterms()} the dyads between networks are part of the sample space of the Monte Carlo sampler, which then uses a longer
default {cmd:mcmcinterval()} (scaled by the share of dyads that lie between networks); the log-likelihood of an MCMLE fit with {cmd:nterms()} is not computed. The log-likelihood
and deviances of a pseudolikelihood fit count only the dyads within networks.

{title:Multilayer networks}

{pstd}
With {cmd:layers}, {it:layerlist} names two to five networks that have the same nodes and the same direction (or the same two modes, see below):
the layers of one multilayer network (R: {cmd:Layer(a=..., b=...)}); the data in
memory have one row per node (the actors), and node variables are those of the actors. The model is written in {cmd:lterms()} as a list of calls, separated by blanks. Layers are referred to by the
names of the networks.
A {it:logical layer} is a Boolean expression of layers, written with {cmd:!} (not), {cmd:&} (and), {cmd:|} (or) and parentheses, for example {cmd:la & !lb}; it has a tie in a dyad when the expression
is true for the layers that have a tie
there. An expression that is true for a dyad without a tie in any layer ({cmd:!la}) is not allowed, as in R.

{p2colset 5 36 38 2}{...}
{p2col :{cmd:L(}{it:terms}[{cmd:, ls(}{it:logic}[{cmd: ; }{it:logic} ...]{cmd:)}]{cmd:)}}the terms evaluated on each logical layer, summed (R: {cmd:L(~terms, Ls)}). Without {cmd:ls()} the sum is over
the layers themselves ({cmd:L(.)}).
Coefficients are named {cmd:L(la&!lb)~edges}; a list of logical layers gives {cmd:L((la,lb&lc))~edges}. Any term of {cmd:nwergm} without a free decay parameter can be used; its statistic
is that of the logical layer{p_end}
{p2col :{cmd:mutualL(ls(}{it:l1}{cmd: ; }{it:l2}{cmd:))}}directed layers: the number of dyads in which a tie of the logical layer {it:l1} is reciprocated by a tie of {it:l2} and vice versa
(R: {cmd:mutualL(Ls=list(~l1, ~l2))}); coefficient {cmd:L(l1,l2)~mutual}{p_end}
{p2col :{cmd:CMBL(}[{cmd:ls(}{it:l1}{cmd: ; }{it:l2}{cmd: ; }...{cmd:)}]{cmd:)}}Conway-Maxwell-binomial dependence among layers (R: {cmd:CMBL(Ls)}); all layers by default, coefficient
{cmd:CMBL(~.)}{p_end}
{p2colreset}{...}

{pstd}
Each logical layer is a network on the actors that the plugin keeps up to date with every toggle of a tie in a layer; the model is estimated by pseudolikelihood or Monte Carlo maximum likelihood, and
a model whose logical layers are single layers is dyad-independent. As with {cmd:nterms()}, the dyads between layers belong to the sample space of the sampler and are accounted for in the
log-likelihood and in the default
{cmd:mcmcinterval()}; the log-likelihood of an MCMLE fit is not computed.
{cmd:mutualL()} has no {cmd:same()}, {cmd:diff()}, {cmd:by()} or {cmd:keep()}, and layer weights ({cmd:L(~terms, ~2*la)}) are not available.

{title:Shared partners and two-stars across layers}

{pstd}
R's layer-aware terms that read several layers at once are calls of {cmd:lterms()} as well. A tie of a {it:path} layer and a tie of a second path layer form a two-path (or a shared partnership), and
the statistic counts the
dyads of a {it:base} layer by the number of these two-paths. Logical layers are written as above; coefficients are named {cmd:L(}{it:path}{cmd:|}{it:base}{cmd:)~esp_OTP1}
(R: {cmd:L(pth=(la,lb),bse=lc,inord=FALSE)~esp.OTP1}; the names are
shortened because Stata allows 32 characters in the name of a matrix column).

{p2colset 5 36 38 2}{...}
{p2col :{cmd:espL(}{it:d}{cmd:, lbase() ls() type() inorder)}}for each {it:d}, the number of dyads with a tie in the base layer that have exactly {it:d} shared partners
(R: {cmd:espL(d, L.base, Ls.path, type, L.in_order)}){p_end}
{p2col :{cmd:nspL(}{it:d}{cmd:, lbase() ls() type() inorder)}}the same for the dyads without a tie in the base layer (R: {cmd:nspL}){p_end}
{p2col :{cmd:dspL(}{it:d}{cmd:, ls() type() inorder)}}the same for all dyads (R: {cmd:dspL}); there is no base layer{p_end}
{p2col :{cmd:gwespL(}{it:decay}{cmd:, ...)}}{cmd:gwnspL()}, {cmd:gwdspL()}: the geometrically weighted forms with a fixed decay parameter (R: {cmd:gwespL(decay, fixed=TRUE, ...)}); coefficient
{cmd:L(la,lb|lc)~gwesp_OTP_0.5}{p_end}
{p2col :{cmd:twostarL(ls(}{it:l1}{cmd: ; }{it:l2}{cmd:) type() nodistinct)}}the number of two-stars or two-paths with one tie in the logical layer {it:l1} and one in {it:l2};
{cmd:type(out)}, {cmd:type(in)} or {cmd:type(path)} for directed networks (required there), no {cmd:type()} for undirected ones; {cmd:nodistinct} lets the two ties lead to the same node
(R: {cmd:twostarL(Ls, type, distinct)}); coefficient {cmd:twostarL(la<>lb,distinct)}{p_end}
{p2colreset}{...}

{pstd}
{cmd:ls(}{it:p1}{cmd: ; }{it:p2}{cmd:)} gives the layers of the two ties of the two-path ({cmd:ls(}{it:p}{cmd:)} uses the same layer for both); {cmd:lbase()} the base layer. A missing {cmd:lbase()} is
the first path layer, a missing
{cmd:ls()} is the base layer, and one of the two is required (R: {cmd:L.base}, {cmd:Ls.path}).
The {cmd:d} variants of R's names ({cmd:despL}, {cmd:dnspL}, {cmd:dgwespL}, ...) are accepted as well. {cmd:type()} is {cmd:OTP} (default), {cmd:ITP}, {cmd:OSP} or
{cmd:ISP} for directed networks and is ignored for undirected ones; {cmd:RTP} is not available, as in R. Unless {cmd:inorder} is given, a vertex {it:k} is a shared partner of (i,j) when the two ties
join them in either order (the first
tie in {it:p1} and the second in {it:p2}, or the other way round); with {cmd:inorder} (types {cmd:OTP} and {cmd:ITP}) only the first is counted. The decay parameter of the {cmd:gw} terms is fixed (a
curved model with
{cmd:fixed=FALSE} is not available for layers). These terms make the model dyad-dependent; estimation is by Monte Carlo maximum likelihood ({cmd:method(mcmle)}), or a pseudolikelihood for a first
look. The numbers of shared
partners are kept up to date by the plugin with every toggle of a tie in a layer.

{title:Two-mode layers}

{pstd}
The layers may be two-mode networks with the same two modes (the same numbers of nodes in the first and in the second mode); the data in memory then have one row per node of both modes. Only the
dyads between the modes belong to a layer. Four terms of R's {cmd:ergm.multi} count pairs of nodes of one mode by their shared partners in the other mode:

{p2colset 5 36 38 2}{...}
{p2col :{cmd:b1dspL(}{it:d}{cmd:, ls())}}for each {it:d}, the number of pairs of nodes of the first mode with exactly {it:d} shared partners in the second mode (R: {cmd:b1dspL(d, Ls.path)}){p_end}
{p2col :{cmd:b2dspL(}{it:d}{cmd:, ls())}}the same for the pairs of nodes of the second mode, with shared partners in the first mode (R: {cmd:b2dspL}){p_end}
{p2col :{cmd:gwb1dspL(}{it:decay}{cmd:, ls())}}{cmd:gwb2dspL()}: the geometrically weighted forms with a fixed decay parameter (R: {cmd:gwb1dspL(decay, fixed=TRUE, Ls.path)}){p_end}
{p2colreset}{...}

{pstd}
{cmd:ls(}{it:p1}{cmd: ; }{it:p2}{cmd:)} gives the layers of the two ties of a shared partnership, as for {cmd:dspL()}: a node is a shared partner of a pair when the two ties join them in either
order. {cmd:ls(}{it:p}{cmd:)} uses the same logical layer for both ties, and one of the two forms is required. There is no base layer, no {cmd:type()} and no {cmd:inorder}.
Coefficients are named {cmd:L(la,lb)~b1dsp1} and {cmd:L(la,lb)~gwb1dsp_0.5}. {cmd:L()} and {cmd:CMBL()} work for two-mode layers with the terms of an ordinary network that
do not refer to the modes; {cmd:mutualL()} is for directed layers. The terms for one-mode layers ({cmd:dspL()}, {cmd:espL()}, {cmd:nspL()}, {cmd:twostarL()})
stop with an error for two-mode layers, and the two-mode terms for one-mode layers.

{title:Stored results}

{pstd}As {helpb nwergm}, and {cmd:e(T)} (the number of networks), {cmd:e(networks)} (the list) and {cmd:e(multi)} ({cmd:pooled} or {cmd:N}).

{title:Examples}

{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set seed 1}{p_end}
{phang2}{cmd:. nwrandom 12, prob(0.3) name(g1)}{p_end}
{phang2}{cmd:. nwrandom 15, prob(0.2) name(g2)}{p_end}
{phang2}{cmd:. nwrandom 10, prob(0.35) name(g3)}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set obs 37}{p_end}
{phang2}{cmd:. generate x = 1 + mod(_n, 2)}{p_end}
{phang2}{cmd:. generate z = cond(_n <= 12, -1, cond(_n <= 27, 0, 1))}{p_end}
{phang2}{cmd:. nwergm multi g1 g2 g3, edges nodematch(x) method(mple)}{p_end}
{phang2}{cmd:. nwergm multi g1 g2 g3, nterms(edges nodematch(x)) lm(z) method(mple)}{p_end}
{phang2}{cmd:. nwergm multi g1 g2 g3, nterms(edges) subset(z > -1) method(mple)}{p_end}

{pstd}A multilayer network of three directed layers on 12 actors:{p_end}

{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set seed 2}{p_end}
{phang2}{cmd:. nwrandom 12, prob(0.15) name(la) directed}{p_end}
{phang2}{cmd:. nwrandom 12, prob(0.12) name(lb) directed}{p_end}
{phang2}{cmd:. nwrandom 12, prob(0.1) name(lc) directed}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set obs 12}{p_end}
{phang2}{cmd:. nwergm multi la lb lc, layers lterms(L(edges, ls(la)) L(edges, ls(lb)) mutualL(ls(la ; lb))) method(mple)}{p_end}
{phang2}{cmd:. nwergm multi la lb lc, layers lterms(L(edges mutual) CMBL()) method(mple)}{p_end}
{phang2}{cmd:. nwergm multi la lb lc, layers lterms(L(edges, ls(lc)) twostarL(ls(la ; lb) type(out)) espL(1, lbase(lc) ls(la ; lb) type(OSP))) method(mple)}{p_end}
{phang2}{cmd:. nwergm multi la lb lc, layers lterms(L(edges, ls(lc)) gwespL(0.5, lbase(lc) ls(la ; lb))) method(mcmle) mcmcsamplesize(5000) mcmcinterval(1000)}{p_end}

{pstd}Three two-mode layers with 6 and 9 nodes:{p_end}

{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set seed 3}{p_end}
{phang2}{cmd:. forvalues k = 1/3 {c -(}}{p_end}
{phang2}{cmd:.     matrix A = J(9, 6, 0)}{p_end}
{phang2}{cmd:.     forvalues i = 1/9 {c -(}  forvalues j = 1/6 {c -(}  matrix A[`i', `j'] = (runiform() < 0.3)  {c )-}  {c )-}}{p_end}
{phang2}{cmd:.     nwset, mat(A) bipartite name(t`k') nooutput}{p_end}
{phang2}{cmd:. {c )-}}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set obs 15}{p_end}
{phang2}{cmd:. generate x = 1}{p_end}
{phang2}{cmd:. nwergm multi t1 t2 t3, layers lterms(L(edges, ls(t3)) b1dspL(1, ls(t1 ; t2)) gwb2dspL(0.5, ls(t1 ; t2))) method(mple)}{p_end}

{title:Also see}

{psee}
{helpb nwergm}, {helpb nwergm_temporal}, {helpb nwergm_ergmito}, {helpb nwergm_operators}

{hline}
{pstd}{it:nwergm version 1.21.1, 10 December 2026}{p_end}{* nwversion}
