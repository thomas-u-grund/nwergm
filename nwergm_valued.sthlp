{smcl}
{* *! version 1.22.0  12dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm temporal" "help nwergm_temporal"}{...}

{title:Title}

{p2colset 9 27 28 2}{...}
{p2col :nwergm valued {hline 2}}ERGMs for networks with valued (count) ties (R: ergm with {cmd:response=} and ergm.count){p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}
{cmd:nwergm valued} {it:net} {cmd:,} {opt terms(string)} [{opt ref:erence(string)} {opt summary} {opt samples:ize(#)} {opt int:erval(#)} {opt burnin(#)}
{opt maxit(#)} {opt seed(#)} {opt init(numlist)} {opt level(#)} {opt nolog}
{opt fixallbut(net)} {opt fixed(net)} {opt blockd:iag(var)} {opt off:set(coefname # ...)} {opt coef(numlist)} {opt sim:ulate(#)} {opt sav:ing(name)} {opt gof} {opt gofsims(#)} {opt par:allel(#)}]

{pstd}{it:net} is a one-mode network, directed or undirected, or a two-mode network, whose tie values are the counts (or bounded integers) to be modelled. A missing tie is not observed (see
{it:Missing ties});
the dyads of a one-mode network without a tie have the value 0.

{title:Description}

{pstd}
{cmd:nwergm valued} fits an exponential-family random graph model to the {it:values} of the ties, as {cmd:ergm(..., response=, reference=)} does in R with the package ergm.count. The density of the
network is
proportional to {it:prod h(y_ij) * exp(theta * s(y))}, where {it:h} is the reference measure and {it:s} the statistics of the terms. Estimation is by Monte Carlo maximum likelihood with a Metropolis
sampler that changes one
tie value at a time; the standard errors come from the covariance of the sampled statistics at the estimate. The statistics and the sampler are native code (the plugin that
{cmd:nwergm} uses for binary networks), so that networks of 100 nodes and more can be fitted.

{title:Options}

{phang}{opt terms(string)} the model terms, separated by blanks; arguments go in parentheses, separated by blanks or commas (see below).

{phang}{opt reference(string)} the reference measure: {cmd:poisson} (default), {cmd:geometric}, {cmd:bernoulli} (ties 0 or 1, the same as {cmd:discunif 0 1}; R's {cmd:~Bernoulli} works for binary
networks only, and {cmd:~DiscUnif(0,1)} is its valued equivalent), {cmd:binomial} {it:trials}, or {cmd:discunif} {it:lo hi}
(for example {cmd:reference(binomial 5)}, {cmd:reference(discunif 0 4)}). Tie values must be integers in its support. {cmd:stdnormal} (the standard normal density) and {cmd:unif} {it:lo hi} (uniform
on the
interval) are continuous reference measures for real-valued ties (R: {cmd:reference=~StdNormal}, {cmd:~Unif(lo,hi)}); {cmd:cmp} and {cmd:cmb} need integer values.

{phang}{opt summary} only evaluates the statistics of the terms for the observed network (R: {cmd:summary()}) and stores them in {cmd:e(stats)}; nothing is estimated.

{phang}{opt samplesize(#)}, {opt interval(#)} and {opt burnin(#)} set the number of sampled networks per iteration (default 1000), the number of proposals between two samples (default twice the number
of
dyads) and the burn-in (default ten times the number of dyads). {opt maxit(#)} is the maximum number of iterations (default 25); {opt seed(#)} sets the seed; {opt init(numlist)} gives starting values
(the default
starts the {cmd:sum} coefficient at the value that fits the mean tie value of the reference measure and the others at 0).

{phang}{opt parallel(#)} runs the sampling of each iteration in # processes at the same time (macOS and Linux; R: {cmd:parallel=}). Each process has its own burn-in
and random-number stream and draws a share of the {opt samplesize()} networks, so the fit takes about 1/# of the time on a computer with # free cores; for networks of 100
nodes and more the difference is large. The estimates are those of a sample of the same size, but not the same numbers as a serial run with the same {opt seed()}.

{phang}{opt fixallbut(net)}, {opt fixed(net)} and {opt blockdiag(var)} are constraints (R: {cmd:constraints=~fixallbut(...)}, {cmd:~fixedas(...)}, {cmd:~blockdiag(...)}). With {cmd:fixallbut()} only
the dyads in
which the network {it:net} has a non-zero tie are sampled, with {cmd:fixed()} the dyads in which {it:net} has a non-zero tie are held at their observed values, with {cmd:blockdiag()} only the dyads
between
nodes with the same value of the node variable are sampled. Held dyads keep their observed values and still count in the statistics.

{phang}{opt offset(coefname # ...)} holds coefficients fixed at the given values, as the offset terms of R ({cmd:offset()} in the formula with {cmd:offset.coef=}): name and value pairs, the name being
the
name of the coefficient, for example {cmd:offset(nonzero -0.3)}. The offset coefficients appear in {cmd:e(b)} with a zero variance, the other coefficients are estimated given them. Simulation and
goodness of
fit use the offset values.

{phang}{opt coef(numlist)} gives the coefficients of the model, one per statistic, and skips the estimation: use it with {opt simulate()} or {opt gof} to simulate from a given model.

{phang}{opt simulate(#)} draws {it:#} networks from the model at the estimate (or at {opt coef()}) and stores the statistics of the draws in {cmd:e(simstats)} ({it:#} times the number of statistics);
{opt saving(name)} also saves the networks as {it:name}1, ..., {it:name}{it:#}. {opt burnin()} and {opt interval()} apply. {opt gof} compares the observed network with {opt gofsims(#)} (default 100)
simulated networks,
for the statistics of the model and for the cumulative distribution of the tie values (the number of dyads with a value up to each point of a grid, term {cmd:cdf}); the tables are stored in
{cmd:e(gof_model)} and
{cmd:e(gof_cdf)} (observed, minimum, mean, maximum, Monte Carlo p-value).

{title:Missing ties}

{pstd}A tie that is missing in {it:net} is not observed (R: {cmd:NA} in the response). The estimation uses the observed-data constraint as {cmd:ergm} does for networks with missing dyads: the sampler
also draws
networks in which only the missing dyads vary and the observed dyads are held, the statistics of the data are replaced by the mean of those draws, and the information matrix is the difference of the
covariance
matrices of the unconstrained and the constrained draws. The number of missing dyads is stored in {cmd:e(nmissing)}. {cmd:summary}, {cmd:simulate()} and {cmd:gof} treat a missing tie as 0.

{title:Two-mode networks}

{pstd}A two-mode network (declared with {cmd:nwset ..., bipartite} or {cmd:twomode}) is modelled on the dyads between the two modes only; the statistics of the terms and the sampler follow R's
bipartite networks.
Terms: {cmd:sum}, {cmd:nonzero}, {cmd:atleast}, {cmd:atmost}, {cmd:greaterthan}, {cmd:smallerthan}, {cmd:equalto}, {cmd:ininterval}, {cmd:cmp}, {cmd:cmb}, {cmd:nodecov}, {cmd:nodefactor},
{cmd:nodematch}, {cmd:absdiff},
{cmd:edgecov}, and the two-mode terms {cmd:b1cov(}{it:var}{cmd:)}, {cmd:b2cov(}{it:var}{cmd:)}, {cmd:b1factor(}{it:var}{cmd:)}, {cmd:b2factor(}{it:var}{cmd:)} (one statistic for each level of the mode
except the
first), {cmd:nodemix(}{it:var}{cmd:)} (one statistic for each pair of levels, the first pair left out; coefficient {cmd:mix_}{it:var}{cmd:_}{it:l1}{cmd:_}{it:l2} with the level {it:l1} of the first
and {it:l2} of the second mode),
{cmd:sociality}, {cmd:b1sociality} and {cmd:b2sociality} (one statistic for each node except the first), each with the word {cmd:nonzero} for the count of non-zero ties, and
{cmd:B(b1degree(}{it:d ...}{cmd:), nonzero)}, {cmd:B(b2degree()...)}, {cmd:B(b1star(}{it:k}{cmd:), nonzero)}, {cmd:B(b2star()...)}, {cmd:B(kstar()...)}, {cmd:B(edges, nonzero)}. The node variables
hold the nodes of the first
mode first. {cmd:simulate()} with {cmd:saving()} creates two-mode networks. The terms for the dyads within a mode ({cmd:mutual}, {cmd:nodecovar}, {cmd:transitiveweights}, ...) are not available.

{title:Terms}

{pstd}Dyad-independent terms: {cmd:sum}[{cmd:(}{it:pow}{cmd:)}] (sum of the values), {cmd:nonzero}, {cmd:atleast(}{it:t}{cmd:)}, {cmd:atmost(}{it:t}{cmd:)}, {cmd:greaterthan(}{it:t1 t2 ...}{cmd:)},
{cmd:smallerthan(}{it:t1 ...}{cmd:)}, {cmd:equalto(}{it:v} [{it:tolerance}]{cmd:)}, {cmd:ininterval(}{it:lo hi} [{it:openlo openhi}]{cmd:)} (the last two numbers are 1 for an open end, the default),
{cmd:cmp} (sum of log(y!), Conway-Maxwell-Poisson dispersion), {cmd:cmb(}{it:trials}{cmd:)} (sum of log(y!) + log((trials-y)!), Conway-Maxwell-Binomial dispersion),
{cmd:nodecov(}{it:var}{cmd:)}, {cmd:nodeicov(}{it:var}{cmd:)}, {cmd:nodeocov(}{it:var}{cmd:)}, {cmd:absdiff(}{it:var} [{it:pow}]{cmd:)}, {cmd:diff(}{it:var} [{it:pow}]{cmd:)} (directed),
{cmd:nodematch(}{it:var} [{cmd:diff}]{cmd:)}, {cmd:nodefactor(}{it:var}{cmd:)}, {cmd:edgecov(}{it:net}{cmd:)}, {cmd:sender} and {cmd:receiver} (directed). The covariate terms sum the covariate times
the
tie value over the dyads; add the word {cmd:nonzero} to count the ties that are not 0 instead (R: {cmd:form="nonzero"}), for example {cmd:nodecov(x nonzero)}.

{pstd}Dyad-dependent terms: {cmd:mutual}[{cmd:(}{it:form}{cmd:)}] with form {cmd:min} (default), {cmd:nabsdiff}, {cmd:product} or {cmd:geometric} (directed);
{cmd:nodecovar} (undirected), {cmd:nodeicovar} and {cmd:nodeocovar} (directed), optionally with the words {cmd:center} and {cmd:sqrt} (R: {cmd:center=TRUE}, {cmd:transform="sqrt"});
{cmd:transitiveweights(}{it:twopath combine affect}{cmd:)} and {cmd:cyclicalweights(}{it:twopath combine affect}{cmd:)} (directed or undirected; in an undirected network the statistic sums over the
pairs of nodes, and the two terms are equal, as in R),
with {it:twopath} {cmd:min} or {cmd:geomean},
{it:combine} {cmd:max} or {cmd:sum}, {it:affect} {cmd:min} or {cmd:geomean}.

{pstd}Further covariate terms (directed and undirected networks; each takes the word {cmd:nonzero} for the count of non-zero ties, and {cmd:levels(}{it:l1 l2 ...}{cmd:)} selects the levels):
{cmd:nodemain(}{it:var}{cmd:)} (the same as {cmd:nodecov}), {cmd:match(}{it:var}{cmd:)} (the same as {cmd:nodematch}), {cmd:nodeifactor(}{it:var}{cmd:)} and {cmd:nodeofactor(}{it:var}{cmd:)}
(directed; one statistic for each
level except the first),
{cmd:absdiffcat(}{it:var} [{cmd:base(}{it:k}{cmd:)}]{cmd:)} (one statistic for each distinct non-zero absolute difference of the variable; {cmd:base(}{it:k}{cmd:)} leaves out the {it:k}-th),
{cmd:attrcov(}{it:var matname}{cmd:)} (the covariate of a pair of nodes is the entry of the Stata matrix {it:matname} at the levels of {it:var}, one row and column for each level),
{cmd:mm(}{it:var}{cmd:)} and {cmd:nodemix(}{it:var}{cmd:)} (one statistic for each pair of levels, the first pair left out: ordered pairs, tail level before head level, in a directed network, pairs
with the lower level first in an
undirected one; the coefficients are named {cmd:mm_sum_}{it:var}{cmd:_}{it:l1}{cmd:_}{it:var}{cmd:_}{it:l2} and {cmd:mix_}{it:var}{cmd:_}{it:l1}{cmd:_}{it:l2}),
{cmd:sociality(nodes(}{it:i j ...}{cmd:))} (undirected: the selected nodes only), {cmd:nodesqrtcovar} (undirected), {cmd:nodeisqrtcovar} and {cmd:nodeosqrtcovar} (directed; the same as
{cmd:nodecovar}, {cmd:nodeicovar} and
{cmd:nodeocovar} with {cmd:sqrt}), and {cmd:transitiveties(}{it:t}{cmd:)} (directed: the number of ties with value above {it:t} that are completed by a two-path whose weaker leg is above
{it:t}; default {it:t} = 0).
{cmd:transitiveties} is not available for undirected networks, because R's value for an undirected valued network depends on the order of the nodes; R's {cmd:cyclicalties} does not work for valued
networks and is not available either.

{pstd}Binary terms of the network of the non-zero ties and operators (R: the operator terms of ergm):

{p2colset 9 38 39 2}{...}
{p2col :{cmd:B(}{it:terms}[{cmd:,} {it:form}]{cmd:)}}binary terms on the valued network. With form {cmd:nonzero} the terms are evaluated on the network of the non-zero ties: {cmd:edges}, {cmd:mutual},
{cmd:triangle}
(undirected), {cmd:ttriple}, {cmd:ctriple}, {cmd:twopath}, {cmd:istar(}{it:k}{cmd:)}, {cmd:ostar(}{it:k}{cmd:)}, {cmd:kstar(}{it:k}{cmd:)} (undirected), {cmd:degree(}{it:d1 d2 ...}{cmd:)}
(undirected), {cmd:idegree()}, {cmd:odegree()},
{cmd:isolates}, {cmd:concurrent} (undirected), and the dyad-independent {cmd:nodecov}, {cmd:nodeicov}, {cmd:nodeocov}, {cmd:nodematch}, {cmd:nodefactor}, {cmd:absdiff}, {cmd:diff}, {cmd:edgecov},
{cmd:sender}, {cmd:receiver}.
With form {cmd:sum} (default) only the dyad-independent terms are available and each tie counts with its value. Example: {cmd:B(mutual, nonzero)}.{p_end}
{p2col :{cmd:Sum(}{it:terms}{cmd:,} {it:label}[{cmd:,} {it:w}]{cmd:)}}linear combinations of statistics: {it:w} is {cmd:sum}, {cmd:mean}, or one weight per statistic (one number scales all); without
{it:w} the
statistics pass through under the new label. Several sets of terms separated by {cmd:|} are added. Example: {cmd:Sum(nonzero atleast(3), tot, sum)}.{p_end}
{p2col :{cmd:Exp(}{it:terms}{cmd:)}, {cmd:Log(}{it:terms}[{cmd:,} {it:log0}]{cmd:)}}exponential and natural logarithm of each statistic (the logarithm of 0 is {it:log0}, default -1/sqrt(2.2e-16) as in
R).{p_end}
{p2col :{cmd:Prod(}{it:terms}{cmd:,} {it:label}[{cmd:,} {it:w}]{cmd:)}}the exponential of the sum (w = {cmd:prod}) or mean ({cmd:geomean}) of the logarithms of the statistics.{p_end}
{p2col :{cmd:cdf}[{cmd:(}{it:min max by}{cmd:)}]}the number of dyads with a value up to each point of a grid (R: {cmd:cdf}); the default grid covers the observed values.{p_end}
{p2colreset}{...}
{pstd}More operators (R: the operator terms of ergm; each takes terms that are sums over the dyads, which are all the terms above except the dyad-dependent ones, and can be nested in the operators
above):

{p2colset 9 38 39 2}{...}
{p2col :{cmd:S(}{it:terms}{cmd:,} {it:cond}[{cmd:~} {it:cond2}]{cmd:)}}the terms on the subgraph of the nodes for which the Stata condition {it:cond} (on the node variables, for example {cmd:(g==1)})
is true; the levels of the variables are those of the subgraph. With
{it:cond2} the terms count the ties from the nodes of {it:cond} to the nodes of {it:cond2} (disjoint sets). The coefficients are named {cmd:S(}{it:cond}{cmd:)~}{it:term}, so that {cmd:S(sum, (g==1))}
has R's name {cmd:S((g==1))~sum}.{p_end}
{p2col :{cmd:Symmetrize(}{it:terms}[{cmd:,} {it:rule}]{cmd:)}}the terms on the symmetrized (undirected) network, rule {cmd:weak} (the larger of the two values, default), {cmd:strong} (the smaller),
{cmd:upper} or {cmd:lower}; directed networks only.{p_end}
{p2col :{cmd:Label(}{it:terms}{cmd:,} {it:label}[{cmd:,} {it:pos}]{cmd:)}}renames the coefficients: {it:pos} {cmd:paren} (default: {it:label}{cmd:(}{it:name}{cmd:)}), {cmd:prepend}, {cmd:append} or
{cmd:replace}.{p_end}
{p2col :{cmd:I(}{it:terms}{cmd:)}, {cmd:Passthrough(}{it:terms}[{cmd:, label}]{cmd:)}}the terms unchanged (with {cmd:label} the names get the prefix {cmd:Passthrough~}).{p_end}
{p2col :{cmd:For(}{it:terms}{cmd:,} {it:i}{cmd:=}{it:values} [{cmd:,} {it:j}{cmd:=}{it:values}]{cmd:)}}repeats the terms for every value of the counters (a range {it:a}{cmd:/}{it:b} or
{it:a}{cmd::}{it:b}, or a list of numbers), the first counter being the outer loop; the counter is replaced as a whole word in the terms: {cmd:For(atleast(i), i=1:3)}.{p_end}
{p2col :{cmd:Curve(}{it:terms}{cmd:,} {it:params}{cmd:,} {it:map}{cmd:)}}the coefficients of the terms are a linear function of the parameters {it:params} (names): {it:map} is {cmd:rep} (the
parameters are repeated over the terms) or the name of a Stata matrix with one row for each
statistic and one column for each parameter (R: {cmd:Curve()} with a numeric {cmd:map}). {cmd:Parametrize()} is the same. The statistics are those of the parameters, so that {cmd:summary} shows their
sums.{p_end}
{p2colreset}{...}
S() and Symmetrize() are available for the terms that sum over the dyads ({cmd:sum}, {cmd:nonzero}, the threshold terms, {cmd:nodecov}, {cmd:nodematch}, {cmd:nodefactor}, {cmd:nodemix},
{cmd:absdiff}, {cmd:edgecov}, {cmd:sociality}, ...), not for
{cmd:mutual}, {cmd:nodecovar}, {cmd:transitiveweights} or the binary terms of {cmd:B()}.

{pstd}Operators may be nested, for example {cmd:Exp(Sum(Log(sum nonzero), s, sum))}. Names follow R's ({cmd:B(nonzero)~mutual}, {cmd:Sum~tot}, {cmd:Exp~sum}, ...).

{pstd}Statistics equal R's {cmd:summary()} exactly. Variable terms read the node variable from the first rows of the data in memory. Coefficient names follow R's with dots replaced by underscores
({cmd:sum}, {cmd:nonzero}, {cmd:mutual_min}, {cmd:nodecov_sum_x}, {cmd:transwt_min_max_min} for {cmd:transitiveweights}, ...).

{title:Stored results}

{pstd}{cmd:e(b)}, {cmd:e(V)}, {cmd:e(obsstats)} (observed statistics), {cmd:e(nmissing)} (number of missing dyads, when there are any), {cmd:e(converged)}, {cmd:e(iterations)}, {cmd:e(maxz)}
(largest difference between the observed and the simulated mean statistics at the estimate, in standard deviations of the statistic).

{title:Examples}

{phang2}{cmd:. nwergm valued trade, terms(sum nonzero mutual) reference(poisson) seed(1)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nodecov(gdp) transitiveweights) reference(geometric)}{p_end}
{phang2}{cmd:. nwergm valued ratings, terms(sum nodematch(group) atleast(3)) reference(binomial 5)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero mutual) summary}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum B(mutual, nonzero) B(ttriple, nonzero)) reference(poisson)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero) gof gofsims(200)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero) coef(0.2 -0.3) simulate(100) saving(sim)}{p_end}
{phang2}{cmd:. nwergm valued scores, terms(sum mutual(product)) reference(stdnormal)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero) blockdiag(region)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero nodeocov(gdp)) offset(nonzero -0.3)}{p_end}
{phang2}{cmd:. nwergm valued membership, terms(sum nonzero b1cov(age) b2cov(size) nodemix(type)) reference(poisson)}{p_end}
{phang2}{cmd:. nwergm valued friends, terms(sum nonzero transitiveweights) reference(geometric)}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero nodeifactor(region) nodeofactor(region) absdiffcat(rank))}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum nonzero mm(region levels(1 2 3)) transitiveties(1))}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum S(nonzero, (region==1)) Symmetrize(nonzero, strong))}{p_end}
{phang2}{cmd:. nwergm valued trade, terms(sum Label(nonzero nodecov(gdp), t, prepend) For(atleast(i), i=2:3))}{p_end}
{phang2}{cmd:. nwergm valued votes, terms(sum nonzero) reference(bernoulli)}{p_end}

{hline}
{pstd}{it:nwergm version 1.22.0, 12 December 2026}{p_end}{* nwversion}
