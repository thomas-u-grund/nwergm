{smcl}
{* *! version 1.19.0  08dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm estimation" "help nwergm_estimation"}{...}


{title:Title}

{p2colset 9 29 30 2}{...}
{p2col :nwergm temporal {hline 2}}Temporal ERGM for a sequence of networks: pooled pseudolikelihood with a bootstrap over the time steps{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 17 2}
{cmd:nwergm temporal} {it:net1 net2 ... netT}{cmd:,} {opt edges} [{it:terms}] [{it:temporal options}]

{synoptset 30 tabbed}{...}
{synopthdr:temporal options}
{synoptline}
{synopt:{opt mem:ory(type)}}memory term: {opt autoregression}, {opt stability}, {opt innovation} or {opt loss}{p_end}
{synopt:{opt memlag(#)}}lag of the memory term in time steps; default 1{p_end}
{synopt:{opt delrecip}}delayed reciprocity: the transposed previous network as a dyadic covariate{p_end}
{synopt:{opt delrlag(#)}}lag of {opt delrecip}; default 1{p_end}
{synopt:{opt delrmut:uality}}in {opt delrecip}, a missing tie of the previous network counts as -1 (mutuality){p_end}
{synopt:{opt boot:strap(#)}}number of bootstrap replications; default 500{p_end}
{synopt:{opt seed(#)}}random-number seed of the bootstrap{p_end}
{synopt:{opt level(#)}}confidence level of the percentile intervals; default 95{p_end}
{synopt:{opt nolog}}suppress the progress lines{p_end}
{synoptline}
{p 4 6 2}
{it:terms} are the terms of {help nwergm} that a pseudolikelihood can use ({opt mutual}, {opt nodematch()}, {opt nodecov()}, {opt gwesp()}, {opt triangle},
{opt structural()}, {opt edgecov()}, and so on). A {cmd:@} in the name of a variable or network stands for the number of the time step (the position of the network
in the list): {cmd:nodecov(income@)} uses {cmd:income3} for the third network, {cmd:edgecov(trade@)} the network {cmd:trade3}.


{pstd}The terms may be written as options or inside {opt structural()} (one syntax, see {helpb nwergm_structural}); a term is given once.{p_end}

{title:Description}

{pstd}
{cmd:nwergm temporal} fits one exponential-family random graph model to several networks of the same nodes observed one after the other. The coefficients are
the maximum pseudolikelihood estimates of the model for the dyads of all time steps taken together, with the lagged networks entering as covariates. The standard
errors and intervals come from a bootstrap over the time steps: every replication draws as many time steps as there are, with replacement, and refits the model.
This is the temporal ERGM estimated by pseudolikelihood that Leifeld, Cranmer and Desmarais (2018) describe and that the R package {it:btergm} provides; the
coefficients equal those of {it:btergm}'s {cmd:btergm()} for the same model.

{pstd}
Each network in the list is a time step and is modelled with the terms of the model. A term with a lag ({opt memory()}, {opt delrecip}) needs the network
that many positions earlier, so the first {it:lag} networks only serve as the lagged covariates and the model is fitted to the remaining networks.
With several lags, the largest decides which networks are dropped. The memory terms are dyadic covariates built from the network {opt memlag()} positions earlier:

{p2colset 9 30 31 2}{...}
{p2col:{opt autoregression}}the tie of the earlier network (1 or 0){p_end}
{p2col:{opt stability}}1 if the tie was present, -1 if it was absent{p_end}
{p2col:{opt innovation}}1 if the tie was absent, 0 if it was present{p_end}
{p2col:{opt loss}}-1 if the tie was present, 0 if it was absent{p_end}
{p2colreset}{...}

{pstd}
The coefficient of the memory term is named {cmd:memory}, that of delayed reciprocity {cmd:delrecip}. Models without a lagged term use all networks.

{pstd}
The standard errors are the root mean squared deviation of the bootstrap estimates from the estimate; the percentile intervals interpolate between the ordered
bootstrap estimates as {cmd:boot.ci()} of the R package {it:boot} does. Both rest on the number of time steps: with few time steps the intervals are rough
and the bootstrap may not be reliable. {cmd:e(R_ok)} is the number of replications without a missing estimate.

{pstd}
The networks must have the same nodes in the same order and the same direction, and must be one-mode. Nodal covariates are variables of the data in memory (one
row per node), as in {help nwergm}. A network that serves as a dyadic covariate is created with {help nwset} or {help nwgen}. The method is the
pseudolikelihood; {cmd:method()}, {cmd:offset()}, {cmd:constraints()} and the options of the MCMC are not available. After the fit, {cmd:nwergm} without arguments
shows the results again; {cmd:estat} and {cmd:predict} are not available.


{title:Stored results}

{pstd}
{cmd:nwergm temporal} stores in {cmd:e()}:

{synoptset 22 tabbed}{...}
{p2col 5 22 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of dyads of all time steps{p_end}
{synopt:{cmd:e(T)}}number of time steps in the model{p_end}
{synopt:{cmd:e(R)}}bootstrap replications{p_end}
{synopt:{cmd:e(R_ok)}}replications without a missing estimate{p_end}
{synopt:{cmd:e(level)}}level of the percentile intervals{p_end}
{synopt:{cmd:e(nodes)}}number of nodes{p_end}
{p2col 5 22 26 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:nwergm}{p_end}
{synopt:{cmd:e(estimate)}}{cmd:Temporal}{p_end}
{synopt:{cmd:e(memory)}}type of the memory term{p_end}
{synopt:{cmd:e(depvar)}}the networks{p_end}
{p2col 5 22 26 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}pooled pseudolikelihood coefficients{p_end}
{synopt:{cmd:e(V)}}bootstrap covariance matrix about the estimate{p_end}
{synopt:{cmd:e(boot)}}bootstrap estimates, one row per replication{p_end}
{synopt:{cmd:e(ci_lo)}, {cmd:e(ci_hi)}}ends of the percentile intervals{p_end}
{p2colreset}{...}


{title:Examples}

{pstd}Six random networks of 20 actors (in a real study: the observed networks of one group at six points in time) and a person variable{p_end}
{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. forvalues t = 1/6 {c -(}}{p_end}
{phang2}{cmd:.     nwrandom 20, prob(.12) name(y`t') directed}{p_end}
{phang2}{cmd:.     nwrandom 20, prob(.10) name(trade`t') directed}{p_end}
{phang2}{cmd:. {c )-}}{p_end}
{phang2}{cmd:. generate x = rnormal()}{p_end}

{pstd}Mutuality, a person effect and a memory term (the first network is only the lag, so five time steps are modelled){p_end}
{phang2}{cmd:. nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual nodeocov(x) memory(stability) bootstrap(200) seed(1)}{p_end}

{pstd}Add delayed reciprocity and a dyadic covariate with one network per time step (trade1, ..., trade6){p_end}
{phang2}{cmd:. nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual delrecip memory(autoregression) edgecov(trade@) bootstrap(200) seed(1)}{p_end}

{pstd}No lagged term: all six networks are time steps{p_end}
{phang2}{cmd:. nwergm temporal y1 y2 y3 y4 y5 y6, edges mutual gwesp(0.5) bootstrap(200) seed(1)}{p_end}


{title:References}

{phang}
Leifeld, P., S. J. Cranmer and B. A. Desmarais. 2018. Temporal exponential random graph models with btergm: estimation and bootstrap confidence intervals. {it:Journal of Statistical Software}
83(6): 1-36.{p_end}
{phang}
Desmarais, B. A. and S. J. Cranmer. 2012. Statistical mechanics of networks: estimation and uncertainty. {it:Physica A} 391: 1865-1876.{p_end}


{title:Also see}

{psee}{help nwergm}, {help nwergm_estimation}, {help nwergm_estat}{p_end}

{hline}
{pstd}{it:nwergm version 1.19.0, 8 December 2026}{p_end}{* nwversion}
