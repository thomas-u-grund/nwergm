{smcl}
{* *! version 1.17.1  01dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm temporal" "help nwergm_temporal"}{...}

{title:Title}

{p2colset 9 27 28 2}{...}
{p2col :nwergm valued {hline 2}}ERGMs for networks with valued (count) ties (R: ergm with {cmd:response=} and ergm.count){p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}
{cmd:nwergm valued} {it:net} {cmd:,} {opt terms(string)} [{opt ref:erence(string)} {opt summary} {opt samples:ize(#)} {opt int:erval(#)} {opt burnin(#)}
{opt maxit(#)} {opt seed(#)} {opt init(numlist)} {opt level(#)} {opt nolog}]

{pstd}{it:net} is a one-mode network, directed or undirected, whose tie values are the counts (or bounded integers) to be modelled; a missing tie is a value of 0.

{title:Description}

{pstd}
{cmd:nwergm valued} fits an exponential-family random graph model to the {it:values} of the ties, as {cmd:ergm(..., response=, reference=)} does in R with the package ergm.count. The density of the network is
proportional to {it:prod h(y_ij) * exp(theta * s(y))}, where {it:h} is the reference measure and {it:s} the statistics of the terms. Estimation is by Monte Carlo maximum likelihood with a Metropolis sampler that changes one
tie value at a time; the standard errors come from the covariance of the sampled statistics at the estimate. All computation is native Mata.

{title:Options}

{phang}{opt terms(string)} the model terms, separated by blanks; arguments go in parentheses, separated by blanks or commas (see below).

{phang}{opt reference(string)} the reference measure: {cmd:poisson} (default), {cmd:geometric}, {cmd:binomial} {it:trials}, or {cmd:discunif} {it:lo hi}
(for example {cmd:reference(binomial 5)}, {cmd:reference(discunif 0 4)}). Tie values must be integers in its support.

{phang}{opt summary} only evaluates the statistics of the terms for the observed network (R: {cmd:summary()}) and stores them in {cmd:e(stats)}; nothing is estimated.

{phang}{opt samplesize(#)}, {opt interval(#)} and {opt burnin(#)} set the number of sampled networks per iteration (default 1000), the number of proposals between two samples (default twice the number of
dyads) and the burn-in (default ten times the number of dyads). {opt maxit(#)} is the maximum number of iterations (default 25); {opt seed(#)} sets the seed; {opt init(numlist)} gives starting values (the default
starts the {cmd:sum} coefficient at the value that fits the mean tie value of the reference measure and the others at 0).

{title:Terms}

{pstd}Dyad-independent terms: {cmd:sum}[{cmd:(}{it:pow}{cmd:)}] (sum of the values), {cmd:nonzero}, {cmd:atleast(}{it:t}{cmd:)}, {cmd:atmost(}{it:t}{cmd:)}, {cmd:greaterthan(}{it:t1 t2 ...}{cmd:)},
{cmd:smallerthan(}{it:t1 ...}{cmd:)}, {cmd:equalto(}{it:v} [{it:tolerance}]{cmd:)}, {cmd:ininterval(}{it:lo hi} [{it:openlo openhi}]{cmd:)} (the last two numbers are 1 for an open end, the default),
{cmd:cmp} (sum of log(y!), Conway-Maxwell-Poisson dispersion), {cmd:cmb(}{it:trials}{cmd:)} (sum of log(y!) + log((trials-y)!), Conway-Maxwell-Binomial dispersion),
{cmd:nodecov(}{it:var}{cmd:)}, {cmd:nodeicov(}{it:var}{cmd:)}, {cmd:nodeocov(}{it:var}{cmd:)}, {cmd:absdiff(}{it:var} [{it:pow}]{cmd:)}, {cmd:diff(}{it:var} [{it:pow}]{cmd:)} (directed),
{cmd:nodematch(}{it:var} [{cmd:diff}]{cmd:)}, {cmd:nodefactor(}{it:var}{cmd:)}, {cmd:edgecov(}{it:net}{cmd:)}, {cmd:sender} and {cmd:receiver} (directed). The covariate terms sum the covariate times the
tie value over the dyads; add the word {cmd:nonzero} to count the ties that are not 0 instead (R: {cmd:form="nonzero"}), for example {cmd:nodecov(x nonzero)}.

{pstd}Dyad-dependent terms: {cmd:mutual}[{cmd:(}{it:form}{cmd:)}] with form {cmd:min} (default), {cmd:nabsdiff}, {cmd:product} or {cmd:geometric} (directed);
{cmd:nodecovar} (undirected), {cmd:nodeicovar} and {cmd:nodeocovar} (directed), optionally with the words {cmd:center} and {cmd:sqrt} (R: {cmd:center=TRUE}, {cmd:transform="sqrt"});
{cmd:transitiveweights(}{it:twopath combine affect}{cmd:)} and {cmd:cyclicalweights(}{it:twopath combine affect}{cmd:)} (directed), with {it:twopath} {cmd:min} or {cmd:geomean},
{it:combine} {cmd:max} or {cmd:sum}, {it:affect} {cmd:min} or {cmd:geomean}.

{pstd}Statistics equal R's {cmd:summary()} exactly. Variable terms read the node variable from the first rows of the data in memory. Coefficient names follow R's with dots replaced by underscores
({cmd:sum}, {cmd:nonzero}, {cmd:mutual_min}, {cmd:nodecov_sum_x}, {cmd:transwt_min_max_min} for {cmd:transitiveweights}, ...).

{title:Stored results}

{pstd}{cmd:e(b)}, {cmd:e(V)}, {cmd:e(obsstats)} (observed statistics), {cmd:e(converged)}, {cmd:e(iterations)}, {cmd:e(maxz)}
(largest difference between the observed and the simulated mean statistics at the estimate, in standard deviations of the statistic).

{title:Examples}

{phang2}{cmd:. nwergm valued trade, terms(sum nonzero mutual) reference(poisson) seed(1)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nodecov(gdp) transitiveweights) reference(geometric)}{p_end}
{phang2}{cmd:. nwergm valued ratings, terms(sum nodematch(group) atleast(3)) reference(binomial 5)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero mutual) summary}{p_end}

{hline}
{pstd}{it:nwergm version 1.17.1, 1 December 2026}{p_end}{* nwversion}
