{smcl}
{* *! version 1.17.1  01dec2026 author: Thomas Grund}{...}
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
{cmd:nwergm multi} {it:netlist} {cmd:,} {opt nt:erms(terms)} [{opt lm(varlist)} {opt subset(condition)} {it:options}]

{pstd}{it:netlist} is one or more one-mode networks of the same direction; they may have different numbers of nodes. The data in memory have one row per node of all networks,
stacked in the order of the list (with no data in memory, rows are created for the call), so that the node variables used in the terms ({cmd:nodematch(sex)}) are those of the stacked
nodes. {it:terms} and {it:options} are the terms and options of {helpb nwergm} ({cmd:edges}, {cmd:mutual}, {cmd:gwesp(0.5)}, {cmd:nodematch(x)}, {cmd:method()}, {cmd:mcmcsamplesize()}, ...).

{synoptset 22 tabbed}{...}
{synopthdr}
{synoptline}
{synopt :{opt nt:erms(terms)}}terms evaluated on each network and combined with network-level covariates (R's {cmd:N()}); see below{p_end}
{synopt :{opt lm(varlist)}}network-level covariates of {cmd:nterms()}: variables that are constant within each network{p_end}
{synopt :{opt subset(condition)}}only the networks for which the condition (in network-level variables) is true enter the statistics{p_end}
{synopt :{opt edgecov(list)}}dyadic covariates; a {cmd:@} in a name stands for the position of the network in the list ({cmd:edgecov(c@)} is {cmd:c1 c2 ...}){p_end}
{synopt :{opt nolog}}suppress the line that names the sample{p_end}
{synoptline}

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
The block diagonal network is kept with the name {cmd:__nwm_union} and is what {cmd:e(depvar)} names. {cmd:blockdiag()}, {cmd:freedyads()}, {cmd:constraints()}, {cmd:obsconstraints()},
{cmd:operators()} and {cmd:fixdensity} cannot be used. With {cmd:nterms()} the dyads between networks are part of the sample space of the Monte Carlo sampler, which then uses a longer
default {cmd:mcmcinterval()} (scaled by the share of dyads that lie between networks); the log-likelihood of an MCMLE fit with {cmd:nterms()} is not computed. The log-likelihood
and deviances of a pseudolikelihood fit count only the dyads within networks.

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

{title:Also see}

{psee}
{helpb nwergm}, {helpb nwergm_temporal}, {helpb nwergm_ergmito}, {helpb nwergm_operators}

{hline}
{pstd}{it:nwergm version 1.17.1, 1 December 2026}{p_end}{* nwversion}
