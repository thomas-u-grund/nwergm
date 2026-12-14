{smcl}
{* *! version 1.22.2  14dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm postestimation" "help nwergm_estat"}{...}


{title:Title}

{p2colset 9 31 32 2}{...}
{p2col :nwergm estimation methods {hline 2}}Estimation methods, controls, simulation and diagnostics of {helpb nwergm}{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 17 2}
{cmd:nwergm} [{it:netname}]{cmd:,} {opt edges} [{it:terms}]
[{opt est:imate(mle|mple|cd)} {opt mainmethod(mcmle|sa)} {opt mpletype(glm|penalized)} {opt mplecheck(on|off)} {opt mplecov:ariance(invhess|godambe|bootstrap)} {opt init(numlist)}
{it:mcmle controls}]

{p 8 17 2}
{cmd:nwergm simulate} [{cmd:,} {opt nsim(#)} {opt out:put(network|stats|edgelist)} {opt basis(netname)} {opt noseq:uential} {opt seed(#)} {opt burn:in(#)} {opt inter:val(#)} {opt coef(matname)}
{opt gen:erate(name)} {opt clear}]

{p 8 17 2}
{cmd:estat gof} [{cmd:,} {opt gof(statistics)} {opt nsim(#)} {opt seed(#)} {opt gofburnin(#)} {opt gofinterval(#)} {opt plot} {opt maxdeg(#)} {opt maxdist(#)} {opt name(string)}]


{title:Description}

{pstd}
The options below follow the arguments of R's {cmd:ergm()} and {cmd:control.ergm()}; the names of the R arguments are given in
parentheses.


{title:Estimation method}

{phang}
{opt est:imate(mle|mple|cd)} ({cmd:estimate=}) chooses the estimator. {cmd:mle} (the default) is the maximum pseudolikelihood fit for dyad-independent models and Monte Carlo maximum likelihood
otherwise,
{cmd:mple} is the maximum pseudolikelihood estimate and {cmd:cd} is contrastive divergence (CD.nsteps proposals from the observed network per draw, started from zeros; the
covariance in {cmd:e(V)} is that of the CD sample, R reports it as missing). {cmd:method(mple|mcmle|cd)} is a synonym.
With a dyad-dependent constraint, {cmd:cd} and {cmd:mcmle} do not fit the pseudolikelihood first. {cmd:cd} starts from zeros (or from {opt init()}); so does {cmd:mcmle},
except with degree bounds ({opt bd()}), where it takes its starting values from a contrastive-divergence fit when {opt init()} is not given.

{phang}
{opt mainmethod(mcmle|sa)} ({cmd:main.method=}) chooses the Monte Carlo algorithm: Monte Carlo maximum likelihood or Stochastic-Approximation
(Snijders 2002: phase 1 gain estimation, four phase-2 sub-phases, a phase-3 sample and a Newton step). Options {opt saburn:in(#)}, {opt sainter:val(#)}, {opt saphase3(#)}, {opt sagain(#)} and
{opt sansub(#)}
set SA.burnin, SA.interval, SA.phase3_n, SA.initial_gain and SA.nsubphases (defaults 16384, 1024, 1000, 0.1 and 4).

{phang}
{opt init(numlist)} ({cmd:control.ergm(init=)}) gives one value per coefficient, in the order of the coefficient table; {cmd:.} or {cmd:NA} leaves a value to be estimated. Values for
{opt offset()} coefficients replace those of {opt offset()}; other values are starting values for the Monte Carlo fit (and are held fixed in the pseudolikelihood step that finds the missing ones). If
every
value is given the pseudolikelihood start is skipped. With {cmd:estimate(mple)} only the offset values are used.
With a curved (free-decay) term, {cmd:init()} is available for {cmd:method(mple)} and needs one value (or
{cmd:.}) for each parameter of the model, the curved term's weight and decay or lambda last; it is the starting point of the pseudolikelihood fit. A value given for an
{opt offset()} parameter replaces its {opt offset()} value.


{title:Maximum pseudolikelihood}

{phang}
{opt mpletype(glm|penalized)} ({cmd:MPLE.type=}) {cmd:penalized} is the Firth (Jeffreys-prior) penalised fit, which is finite when the ordinary MPLE does not exist. On a network whose dyads are all
untied (or all tied) the penalised fit is finite only when every model statistic varies over the dyads (for example {opt edges} alone); otherwise {cmd:nwergm} stops with an explanation (error
2000). R's {cmd:ergm} 4.12 fails on such networks. It cannot be combined with
{opt offset()}.

{phang}
{opt mplecheck(on|off)} ({cmd:MPLE.check=}) tests whether the MPLE exists (Konis 2007, a linear programme solved by a simplex routine). If it does not, {cmd:nwergm} warns
{cmd:The MPLE does not exist!}
and, with {cmd:estimate(mple)}, reports the iterate of R's {cmd:glm()} (huge coefficients, standard errors in the thousands), as R does; R's {cmd:ergm} shows such coefficients as {cmd:-Inf} or
{cmd:Inf}. The estimate is then not a converged fit: {cmd:e(mple_exists)} is 0, {cmd:e(converged)} is 0 and a warning says that the estimates are not reliable
(not with {cmd:mpletype(penalized)}, which is finite by construction). With {cmd:estimate(mle)} the pseudolikelihood is only the starting value: {cmd:e(mple_exists)} is 0.
The maximum likelihood estimate may not exist either (for example a coefficient of {opt triangle} on a network without triangles); {cmd:nwergm} then sets {cmd:e(mle_exists)} and {cmd:e(converged)} to
0 and warns:
an observed statistic is at the boundary of the simulated statistics (no simulated draw lies below it, or none above it), as in R's {cmd:ergm}, which fits such a coefficient at -Inf or +Inf. Otherwise
{cmd:e(converged)} is the result of the MCMLE
convergence test. With {cmd:mplecheck(off)} the {cmd:glm()} iterate is reported
without the test, so nothing is known about the existence and {cmd:e(mple_exists)} is not posted.

{phang}
{opt mplecov:ariance(invhess|godambe|bootstrap)} ({cmd:MPLE.covariance.method=}) replaces the inverse-Hessian covariance of a pseudolikelihood fit of a dyad-dependent model by the Godambe sandwich or
the bootstrap covariance from
500 networks simulated at the MPLE (burn-in 1024, interval 1024).


{title:Monte Carlo maximum likelihood controls}

{phang}
{opt mcmleiterations(#)} ({cmd:MCMLE.maxit}, default 60), {opt mcmleconf:idence(#)} ({cmd:MCMLE.confidence}, 0.99), {opt mcmleterm:ination(confidence|hummel|hotelling|none)}
({cmd:MCMLE.termination}), {opt mcmlestepl:ength(#)} and {opt mcmlestepm:argin(#)} ({cmd:MCMLE.steplength}, 1, and {cmd:MCMLE.steplength.margin}, 0.05; margin {cmd:.} switches the Hummel
step length off), {opt mcmleeff:ectivesize(#)} ({cmd:MCMLE.effectiveSize}, 64),
{opt mcmcburnin()}, {opt mcmcinterval()} and {opt mcmcsamplesize()} ({cmd:MCMLE.burnin}, {cmd:MCMLE.interval}, {cmd:MCMLE.samplesize}).{p_end}

{phang}
{opt par:allel(#)} ({cmd:parallel}) draws the MCMC sample with # chains in separate processes, each with its own burn-in and
random-number stream and a share of the draws, started from the current network; the last chain's final network starts the next iteration. Available on macOS and Linux; on Windows the option is
ignored and one chain is used. # may be 2 to 256.{p_end}

{phang}
{opt mcmlemet:ric(lognormal|logtaylor|median.likelihood|ef.likelihood|naive)} ({cmd:MCMLE.metric}, default lognormal) chooses the approximation of the log-likelihood that each MCMLE iteration
maximises:
the log-normal approximation has a closed-form step; the other metrics are maximised numerically with the same trust-region Newton method as R. They are not available for models with curved terms.
{opt mcmledamp:ening} ({cmd:MCMLE.dampening}) with {opt mcmledampminess(#)} (20) and {opt mcmledamplevel(#)} (0.1) rejects steps of the logtaylor metric for which the effective sample size of the
importance weights would fall below the minimum.
With {cmd:confidence} (the default) the fit stops when a Hotelling-type test puts the estimating equations inside the tolerance region at the given confidence; as in R, its covariance is that of the
multivariate autoregressive spectral density of the sample ({cmd:spectrum0.mvar()}) with n/inflation - 1 degrees of freedom, and the sample size is raised by up to {cmd:MCMLE.confidence.boost} (2)
while the test is not passed.
{cmd:hummel} and {cmd:hotelling} stop after the criterion has held in two successive iterations, the sample size being raised by {cmd:MCMLE.last.boost} (4) after the first; {cmd:none} runs all
iterations.
Contrastive divergence uses {opt cdns:teps(#)} (CD.nsteps, 8), {opt cdsample:size(#)} (default CD.samplesize.per_theta = 128 times the number of free coefficients) and {opt mcmleiterations()} for
CD.maxit.
If the statistics of the sample do not vary at all the fit stops with the error of R: unconstrained MCMC sampling did not mix at all.


{title:nwergm simulate}

{pstd}
Without a number of nodes, {cmd:nwergm simulate} draws from the model of the last {cmd:nwergm} fit (R {cmd:simulate.ergm()}), starting from the last network of the fit or from {opt basis()}, at the
fitted coefficients or at {opt coef()}. The chain is sequential (burn-in once, {opt interval()} proposals between draws) unless {opt nosequential} restarts every draw from the starting network.
{opt nsim()} (default 1) is the number of draws. {opt output(network)} (the default) creates networks {it:generate}_1, {it:generate}_2, ... ({it:generate} alone when {opt nsim(1)}; default
{it:generate} is {cmd:sim}; a network that you name and that exists needs {opt replace}; {opt name()} is the same as {opt generate()}); {opt output(stats)} only returns the
statistics; {opt output(edgelist)} replaces the data with variables {cmd:_sim _tail _head} (specify {opt clear}).
The statistics of the draws are returned in {cmd:r(stats)} with every {opt output()}, together with {cmd:r(nsim)}, {cmd:r(burnin)} and {cmd:r(interval)}.
{opt burnin()} and {opt interval()} default to {cmd:e(mcmc_burnin)} and {cmd:e(mcmc_interval_final)} of the fit (16,384 and 1,024 after {opt method(mple)}). The constraints of the fit (dyad
restrictions, fixed density) stay in force.
The simulated networks have the node names of the starting network ({opt basis()} or the fitted network), and node {it:i} of a draw is node {it:i} of that network;
{cmd:_tail} and {cmd:_head} are these node positions.
Every simulation starts from the same network: the fit's last network is not changed by {cmd:nwergm simulate}, so the same {opt seed()} gives the same draws however often it is run.
A sequential chain with {opt output(stats)} is drawn in one pass of the sampler; {opt output(network)} and {opt output(edgelist)} keep every network and call the sampler once per draw.
The two follow the same chain rules but use the random numbers differently, so the same {opt seed()} gives different (equally distributed) draws with {opt output(stats)} and with
{opt output(network)}.


{title:estat gof}

{pstd}
{cmd:estat gof} follows {cmd:gof.ergm()}: the fit is simulated {opt nsim()} times (default 100, burn-in and interval of the fit, the interval rescaled by sample size / nsim as in R) and for each
statistic the observed value,
the minimum, mean and maximum of the simulations and the Monte Carlo p-value 2 min(P(sim >= obs), P(sim <= obs)) are shown; rows that are zero throughout are left out. {opt gof(statistics)} chooses
among
{cmd:degree idegree odegree b1degree b2degree espartners dspartners distance triadcensus model} (a minus sign drops {cmd:model}); the default is the R default for the type of network. The tables are
returned
in {cmd:r(gof_}{it:statistic}{cmd:)}. The summary values ({cmd:r(obs_meandeg)}, {cmd:r(sim_avgpath)}, {cmd:r(obs_triad_}{it:cat}{cmd:)} ...) of {help nwergm_estat} are also returned.


{title:estat mcmcdiag}

{pstd}
With the option {opt report}, {cmd:estat mcmcdiag} prints after the summary of the final sample the report of {cmd:mcmc.diagnostics()}: mean, standard deviation, naive and time-series standard error
and quantiles of the centered
statistics, the test that the sample statistics differ from the observed ones (with the Hotelling omnibus test), cross-correlations, autocorrelations at lags of {cmd:interval} proposals, and the
Geweke
statistic with individual and joint p-values. The matrices are returned in {cmd:r(mc_summary)}, {cmd:r(mc_quantiles)}, {cmd:r(mc_obstest)}, {cmd:r(mc_crosscorr)}, {cmd:r(mc_autocorr)} and
{cmd:r(mc_geweke)}.


{title:References}

{phang}
Hummel, R. M., Hunter, D. R. and Handcock, M. S. 2012. Improving simulation-based algorithms for fitting ERGMs. {it:Journal of Computational and Graphical Statistics} 21: 920-939.{p_end}
{phang}
Konis, K. 2007. {it:Linear Programming Algorithms for Detecting Separated Data in Binary Logistic Regression Models}. DPhil thesis, University of Oxford.{p_end}
{phang}
Snijders, T. A. B. 2002. Markov chain Monte Carlo estimation of exponential random graph models. {it:Journal of Social Structure} 3(2).{p_end}


{title:Compiled plugin, manual and version}

{pstd}
See {help nwergm##plugin:compiled plugin and Mata library}, {help nwergm##manual:manual} and {help nwergm##version:version} in {help nwergm}.


{title:Also see}

{pstd}
{help nwergm}

{hline}
{pstd}{it:nwergm version 1.22.2, 14 December 2026}{p_end}{* nwversion}
