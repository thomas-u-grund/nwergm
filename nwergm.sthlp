{smcl}
{* *! version 1.18.3  08dec2026 author: Thomas Grund}{...}
{marker topic}
{helpb nwtopical##analysis_statmodels:[NW-2.6.6] Statistical Estimation of Networks}


{title:Title}

{p2colset 9 21 22 2}{...}
{p2col :nwergm {hline 2}}Exponential-family random graph model (ERGM) estimation{p_end}
{p2colreset}{...}

{pstd}
Estimation methods (MPLE variants, contrastive divergence, stochastic approximation), the {cmd:init()} option, the MCMLE controls, {cmd:nwergm simulate} from a fit and the goodness-of-fit and
diagnostic reports are described in {help nwergm_estimation}.{p_end}


{title:Syntax}

{p 8 17 2}
{cmdab: nwergm}
[{it:{help netname}}]
{cmd:,}
{opt edges}
[{it:{help nwergm##covariate_effects:covariate_effects}}
{it:{help nwergm##bipartite_effects:bipartite_effects}}
{it:{help nwergm##gw_effects:gw_effects}}
{it:{help nwergm##degree_effects:degree_effects}}
{it:{help nwergm##triad_effects:triad_effects}}
{it:{help nwergm##directed_covariate_effects:directed_covariate_effects}}
{it:{help nwergm##star_range_effects:star_range_effects}}
{it:{help nwergm##sharedpartner_effects:sharedpartner_effects}}
{it:{help nwergm##triad_effects_directed:triad_effects_directed}}
{it:{help nwergm##nodelevel_effects:nodelevel_effects}}
{it:{help nwergm##estimation_control:estimation_control}}]

{synoptset 26}{...}
{p2col:{it:options}}Description{p_end}
{p2line}
{p2col:{it:{help nwergm##covariate_effects:covariate_effects}}}node and dyadic covariate main effects ({opt mutual}, {opt nodematch()}, {opt nodecov()}, {opt edgecov()}, {opt nodefactor()},
{opt nodemix()}, etc.){p_end}
{p2col:{it:{help nwergm##bipartite_effects:bipartite_effects}}}two-mode (bipartite) network terms{p_end}
{p2col:{it:{help nwergm##gw_effects:gw_effects}}}geometrically weighted shared-partner/degree terms, fixed and curved decay{p_end}
{p2col:{it:{help nwergm##degree_effects:degree_effects}}}degree-distribution terms{p_end}
{p2col:{it:{help nwergm##triad_effects:triad_effects}}}triad-closure terms ({opt triangle}, {opt ctriple}){p_end}
{p2col:{it:{help nwergm##directed_covariate_effects:directed_covariate_effects}}}directed-only covariate factor terms{p_end}
{p2col:{it:{help nwergm##star_range_effects:star_range_effects}}}k-star and semi-open degree-range terms{p_end}
{p2col:{it:{help nwergm##sharedpartner_effects:sharedpartner_effects}}}fixed (non-geometric) shared-partner count terms, and the directed shared-partner {opt type()} selector{p_end}
{p2col:{it:{help nwergm##triad_effects_directed:triad_effects_directed}}}directed triad-closure existence-indicator terms{p_end}
{p2col:{it:{help nwergm##nodelevel_effects:nodelevel_effects}}}dyadic-covariate and per-node fixed-effect terms{p_end}
{p2col:{opt structural(termlist)}}R-style termlist for the whole model: the structural terms of R's ergm ({opt twopath}, {opt transitive}, {opt cycle()}, {opt altkstar()}, {opt degree()} with
{opt by()} ...)
and also every term that is an option below ({opt edges}, {opt nodematch()}, {opt gwesp()} ...); conversely, every structural term can be given as an option of the same name, with the same fit; a
term is given once, in one
place; see {help nwergm_structural}{p_end}
{p2col:{opt operators(oplist)}}operator terms of R's ergm ({opt Sum}, {opt Prod}, {opt S}, {opt F}, {opt NodematchFilter}, {opt Symmetrize}, {opt Project}, {opt I}, {opt For}, {opt Label}, {opt Log},
{opt Exp}, {opt Offset}, {opt Curve}) and the statistic transforms {opt logstat()}/{opt expstat()}, see {help nwergm_operators}{p_end}
{p2col:{it:{help nwergm##estimation_control:estimation_control}}}estimation method, MCMC tuning, constraints, and output control{p_end}

{synoptset 27 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Required}
{synopt:{opt edges}}Include the {cmd:edges} term (density/intercept); required, unless {opt structural()} contains {cmd:density} or {cmd:meandeg} (or one of them is given as an option), which
stand in for it; may also be written {cmd:structural(edges ...)}{p_end}

{marker covariate_effects}{...}
{syntab:Node and dyadic covariate effects}
{synopt:{opt mutual}}Reciprocated-tie count; directed networks only{p_end}
{synopt:{it:structural terms}}{opt twopath}, {opt isolates}, {opt density}, {opt meandeg}, {opt cycle()}, {opt transitive}, {opt opentriad}, {opt threetrail}, {opt triadcensus}, {opt nsp()} and
the other
terms of {opt structural()} can be given as options of the same name, with the same arguments and the same fit; the terms above that are options already ({opt degree()}, {opt kstar()},
{opt mutual}, {opt triangle}, {opt concurrent}, ...) are read as the term of {opt structural()} when their arguments are written as {it:name}{cmd:=}{it:value}, for example {cmd:degree(d=1 by=sex)}.
The table of {help nwergm_structural} shows every term in both forms{p_end}
{synopt:{opth nodematch(varlist)}}Pooled homophily on each listed categorical node attribute (exact match, one coefficient per variable). The categorical terms ({opt nodematch()}, {opt nodefactor()},
{opt nodemix()} and their relatives) also take a string variable, given by its full name: its levels are the strings in sorted order, as after {cmd:encode}; the other attribute terms need {it:numeric}
variables. The attribute options take a {it:varlist} (ranges such as {cmd:x1-x3} and wildcards such as {cmd:x*}
follow Stata's varlist rules); a token that is not a varlist is read as an expression (e.g. {cmd:nodecov(x^2)}){p_end}
{synopt:{opth nodematchdiff(varlist)}}Differential homophily: one coefficient PER DISTINCT LEVEL of each listed attribute, rather than pooled across levels{p_end}
{synopt:{opth nodecov(varlist)}}Continuous node covariate main effect (sum over tie endpoints){p_end}
{synopt:{opth nodeicov(varlist)}}Directed receiver-covariate effect; directed networks only{p_end}
{synopt:{opth nodeocov(varlist)}}Directed sender-covariate effect; directed networks only{p_end}
{synopt:{opt edgecov(netnames)}}Dyadic covariate effect, taken from an already-loaded network's own tie values; one coefficient per network. Several
networks go into ONE {opt edgecov()}, for example {cmd:edgecov(lazega_fr lazega_cow)}; giving the option twice ({cmd:edgecov(lazega_fr) edgecov(lazega_cow)})
is an error. The same holds for every option: list all variables or networks of a term in one option{p_end}
{synopt:{it:more covariate terms}}{opt absdiffcat()}, {opt diff()}, {opt smalldiff()}, {opt sociality()}, {opt attrcov()}, {opt dyadcov()}, {opt mm()}, {opt nodecovrange()},
{opt nodefactordistinct()}, level selection ({opt levels()}, {opt base()}) and {opt coeflabel()}: see {help nwergm_covterms}{p_end}
{synopt:{opth absdist(varlist)}}Absolute-difference effect on a continuous node covariate: sum over ties of |x_i - x_j|{p_end}
{synopt:{opth nodefactor(varlist)}}One coefficient per NON-BASE distinct level of each listed categorical attribute (the lowest-sorted level is omitted, matching R ergm's own default, to avoid exact
collinearity with edges), each counting total degree among nodes at that level. An attribute with a single level has no
level left; as in R, the term is dropped with a note{p_end}
{synopt:{opth nodemix(varlist)}}Categorical mixing matrix as in R ergm: ordered (tail, head) level cells on a directed network, cells with row level before column level on an undirected one, first
cell dropped by default; see {help nwergm_covterms}{p_end}

{marker bipartite_effects}{...}
{syntab:Two-mode (bipartite) effects}
{synopt:{it:further two-mode terms}}b1/b2 concurrent, mindegree, degrange, covrange, factordistinct, sociality, starmix, twostar, coincidence, dsp and gwdsp, curved versions, sub-arguments such as
{cmd:by()} - see {help nwergm_bipartite:nwergm (two-mode)}{p_end}
{synopt:{opth bcov1(varlist)}}Bipartite (two-mode) networks only: the {cmd:b1cov()} term from R's own {cmd:ergm} package (renamed to {cmd:bcov1()} because Stata's {cmd:syntax} command rejects an
option name with a digit followed by a letter, e.g. {cmd:b1cov}) - continuous node covariate main effect for the MODE-1 endpoint only (sum, over ties, of the mode-1 endpoint's own covariate value; the
mode-2 endpoint's value is never added). Reported coefficient name keeps R's own {cmd:b1cov_}{it:varname} spelling{p_end}
{synopt:{opth bcov2(varlist)}}Bipartite networks only: the {cmd:b2cov()} term - the {opt bcov1()} mirror for the MODE-2 endpoint. Reported coefficient name: {cmd:b2cov_}{it:varname}{p_end}
{synopt:{opth bfactor1(varlist)}}Bipartite networks only: the {cmd:b1factor()} term - one coefficient per NON-BASE distinct level of each listed categorical attribute (lowest-sorted level omitted,
same convention as {opt nodefactor()}), each counting the number of ties whose MODE-1 endpoint carries that level (the mode-2 endpoint never gets credit, unlike {opt nodefactor()}'s own both-endpoints
convention). Reported coefficient name: {cmd:b1factor_}{it:varname}{cmd:_}{it:level}{p_end}
{synopt:{opth bfactor2(varlist)}}Bipartite networks only: the {cmd:b2factor()} term - the {opt bfactor1()} mirror for the MODE-2 endpoint. Reported coefficient
name: {cmd:b2factor_}{it:varname}{cmd:_}{it:level}{p_end}
{synopt:{opt bdegree1(numlist)}}Bipartite networks only: the {cmd:b1degree()} term - one coefficient per listed degree value, counting the number of MODE-1 nodes with that exact (total) degree (the
mode-2 endpoint never contributes). Dyad-DEPENDENT (needs {opt method(mcmle)}), unlike {opt bcov1()}/{opt bfactor1()}. Reported coefficient name: {cmd:b1degree_}{it:d}{p_end}
{synopt:{opt bdegree2(numlist)}}Bipartite networks only: the {cmd:b2degree()} term - the {opt bdegree1()} mirror for the MODE-2 endpoint{p_end}
{synopt:{opt bstar1(numlist)}}Bipartite networks only: the {cmd:b1star()} term - one coefficient per listed k, counting the number of distinct k-stars centered on a MODE-1 node (C(degree,k) summed
over mode-1 nodes only). Dyad-DEPENDENT (needs {opt method(mcmle)}). Note: {opt bstar1(1)} equals {opt bstar2(1)} equals {opt edges} (R ergm's own documented identity). Reported coefficient
name: {cmd:b1star_}{it:k}{p_end}
{synopt:{opt bstar2(numlist)}}Bipartite networks only: the {cmd:b2star()} term - the {opt bstar1()} mirror for the MODE-2 endpoint{p_end}
{synopt:{opth bnodematch1(varlist)}}Bipartite networks only: the {cmd:b1nodematch()} term - pooled homophily (default-parameter scope: no {cmd:diff()}/{cmd:alpha()}/{cmd:beta()}/{cmd:byb2attr()}) on
each listed categorical attribute, counting only ties whose MODE-1 endpoint carries the matching level. Dyad-DEPENDENT (needs {opt method(mcmle)}), unlike {opt bcov1()}/{opt bfactor1()}. Reported
coefficient name: {cmd:b1nodematch_}{it:varname}{p_end}
{synopt:{opth bnodematch2(varlist)}}Bipartite networks only: the {cmd:b2nodematch()} term - the {opt bnodematch1()} mirror for the MODE-2 endpoint. Reported coefficient
name: {cmd:b2nodematch_}{it:varname}{p_end}
{synopt:{opt bgwdegree1(real)}}Bipartite networks only: the {cmd:gwb1degree()} term - geometrically weighted degree, fixed decay, counting only MODE-1 nodes' own degree. Dyad-DEPENDENT (needs
{opt method(mcmle)}); the curved (estimated-decay) counterpart is {opt bgwdegreefree1()}, see {help nwergm_bipartite:nwergm (two-mode)}. Reported coefficient name: {cmd:bgwdegree1_}{it:decay}{p_end}
{synopt:{opt bgwdegree2(real)}}Bipartite networks only: the {cmd:gwb2degree()} term - the {opt bgwdegree1()} mirror for the MODE-2 endpoint. Reported coefficient
name: {cmd:bgwdegree2_}{it:decay}{p_end}

{marker gw_effects}{...}
{syntab:Geometrically weighted effects}
{synopt:}The decay of every geometrically weighted term (fixed decay, or starting value of an estimated one) must be zero or positive; a negative decay is refused (error 198; R gives no number){p_end}
{synopt:{opt gwesp(real)}}Geometrically weighted edgewise shared partners, fixed decay; undirected (UTP) or directed (shared-partner definition set by {opt type()}, default OTP){p_end}
{synopt:{opt gwespfree(real)}}Geometrically weighted edgewise shared partners with an ESTIMATED (curved) decay parameter; undirected (UTP), or directed (shared-partner definition set by {opt type()},
default OTP - all five of OTP/ITP/OSP/ISP/RTP supported). The argument is only a starting value for decay, not a fixed value. Both {bf:method(mple)} and {bf:method(mcmle)} are supported (default
{bf:mcmle}, as for any other dyad-dependent term - see {opt method()} below) - reports {bf:gwesp_weight}/{bf:gwesp_decay} in place of a single {opt gwesp()} coefficient. Cannot be combined with
{opt gwesp()}, {opt esp()}, or another curved term{p_end}
{synopt:{opt gwdegreefree(real)}}Geometrically weighted degree with an ESTIMATED (curved) decay parameter, undirected networks only; the argument is only a starting value for decay, not a fixed
value. Both {bf:method(mple)} and {bf:method(mcmle)} are supported (default {bf:mcmle}) - reports {bf:gwdegree_weight}/{bf:gwdegree_decay} in place of a single {opt gwdegree()} coefficient. Cannot be
combined with {opt gwdegree()}, {opt degree()}, or another curved term{p_end}
{synopt:{opt gwdspfree(real)}}Geometrically weighted dyadwise shared partners with an ESTIMATED (curved) decay parameter; undirected (UTP) or directed (see {opt type()}); the argument is only a
starting value for decay, not a fixed value. Both {bf:method(mple)} and {bf:method(mcmle)} are supported (default {bf:mcmle}) - reports {bf:gwdsp_weight}/{bf:gwdsp_decay} in place of a single
{opt gwdsp()} coefficient. Cannot be
combined with {opt gwdsp()}, {opt dsp()}, or another curved term{p_end}
{synopt:{opt gwodegreefree(real)}}Geometrically weighted out-degree with an ESTIMATED (curved) decay parameter, directed networks only; the argument is only a starting value for decay, not a fixed
value. Both {bf:method(mple)} and {bf:method(mcmle)} are supported (default {bf:mcmle}) - reports {bf:gwodegree_weight}/{bf:gwodegree_decay} in place of a single {opt gwodegree()} coefficient. Cannot
be combined with {opt gwodegree()}, {opt odegree()}, or another curved term{p_end}
{synopt:{opt gwidegreefree(real)}}Geometrically weighted in-degree with an ESTIMATED (curved) decay parameter, directed networks only; the argument is only a starting value for decay, not a fixed
value. Both {bf:method(mple)} and {bf:method(mcmle)} are supported (default {bf:mcmle}) - reports {bf:gwidegree_weight}/{bf:gwidegree_decay} in place of a single {opt gwidegree()} coefficient. Cannot
be combined with {opt gwidegree()}, {opt idegree()}, or another curved term{p_end}
{synopt:{opt gwnspfree(real)}}Geometrically weighted nonedgewise shared partners with an ESTIMATED (curved) decay parameter; undirected (UTP) or directed (see {opt type()}); the argument is only a
starting value for decay, not a fixed value. Both {bf:method(mple)} and {bf:method(mcmle)} are supported (default {bf:mcmle}) - reports {bf:gwnsp_weight}/{bf:gwnsp_decay} in place of a single
{opt gwnsp()} coefficient. Cannot
be combined with {opt gwnsp()} or another curved term{p_end}
{synopt:{opt gwdsp(real)}}Geometrically weighted dyadwise shared partners, fixed decay; undirected (UTP) or directed (see {opt type()}){p_end}
{synopt:{opt gwdegree(real)}}Geometrically weighted degree, fixed decay{p_end}
{synopt:{opt gwodegree(real)}}Geometrically weighted out-degree, fixed decay; directed networks only{p_end}
{synopt:{opt gwidegree(real)}}Geometrically weighted in-degree, fixed decay; directed networks only{p_end}
{synopt:{opt gwnsp(real)}}Geometrically weighted NONedgewise (untied-dyad) shared partners, fixed decay; undirected (UTP) or directed (see {opt type()}). Satisfies gwdsp = gwesp + gwnsp{p_end}

{marker degree_effects}{...}
{syntab:Degree-distribution effects}
{synopt:{opt degree(numlist)}}One coefficient per listed degree value: count of nodes with that exact (total) degree; undirected only{p_end}
{synopt:{opt odegree(numlist)}}One coefficient per listed value: count of nodes with that exact out-degree; directed networks only{p_end}
{synopt:{opt idegree(numlist)}}One coefficient per listed value: count of nodes with that exact in-degree; directed networks only{p_end}
{synopt:{opt concurrent}}Count of nodes with (total) degree 2 or higher; undirected only{p_end}

{marker triad_effects}{...}
{syntab:Triad-closure effects}
{synopt:{opt triangle}}Count of triangles (mutually tied triples); on a directed network, as in R, the number of transitive plus cyclic triples (sets of ties i->j, j->k and either k->i or i->k){p_end}
{synopt:{opt ctriple}}Count of cyclic triples ((i->j),(j->k),(k->i)); directed networks only{p_end}

{marker directed_covariate_effects}{...}
{syntab:Directed covariate effects}
{synopt:{opth nodeofactor(varlist)}}Directed analogue of nodefactor(): one coefficient per NON-BASE distinct level, each counting OUT-degree among nodes at that level; directed networks only{p_end}
{synopt:{opth nodeifactor(varlist)}}Directed analogue of nodefactor(): one coefficient per NON-BASE distinct level, each counting IN-degree among nodes at that level; directed networks only{p_end}

{marker star_range_effects}{...}
{syntab:Star and degree-range effects}
{synopt:{opt kstar(numlist)}}One coefficient per listed k value: count of k-stars ((total) degree choose k, summed over nodes); undirected only{p_end}
{synopt:{opt ostar(numlist)}}One coefficient per listed k value: count of out-k-stars; directed networks only{p_end}
{synopt:{opt istar(numlist)}}One coefficient per listed k value: count of in-k-stars; directed networks only{p_end}
{synopt:{opt degrange(numlist)}}Semi-open-interval degree count: one coefficient per FROM value in this numlist, counting nodes with (total) degree in [from,to); pair with {opt degrangeto()};
undirected only{p_end}
{synopt:{opt degrangeto(numlist)}}TO values pairing with {opt degrange()}, same order/length; omit for an open-ended upper bound{p_end}
{synopt:{opt odegrange(numlist)}}Semi-open-interval OUT-degree count, paired with {opt odegrangeto()}; directed networks only{p_end}
{synopt:{opt odegrangeto(numlist)}}TO values pairing with {opt odegrange()}{p_end}
{synopt:{opt idegrange(numlist)}}Semi-open-interval IN-degree count, paired with {opt idegrangeto()}; directed networks only{p_end}
{synopt:{opt idegrangeto(numlist)}}TO values pairing with {opt idegrange()}{p_end}

{marker sharedpartner_effects}{...}
{syntab:Shared-partner count effects}
{synopt:{opt esp(numlist)}}One coefficient per listed d value: count of TIED dyads with exactly d shared partners (fixed, non-geometric alternative to {opt gwesp()}); undirected (UTP) or directed (see
{opt type()}){p_end}
{synopt:{opt dsp(numlist)}}One coefficient per listed d value: count of ALL dyads (tied or not) with exactly d shared partners (fixed, non-geometric alternative to {opt gwdsp()}); undirected (UTP) or
directed (see {opt type()}). An EXHAUSTIVE d-range (covering every shared-partner value a toggle can produce) is exactly collinear across its own columns - list a subset, not every achievable
value{p_end}
{synopt:{opt type(OTP|ITP|OSP|ISP|RTP)}}Shared-partner definition used by every {opt gwesp()}/{opt gwdsp()}/{opt gwnsp()}/{opt esp()}/{opt dsp()}/{opt gwespfree()}/{opt gwdspfree()}/{opt gwnspfree()}
term in the model, on a DIRECTED network only (default {bf:OTP}; ignored with a note when {bf:netname} is undirected - see the {bf:Remarks} section below for the five definitions){p_end}
{synopt:{opt gwcutoff(#)}}Cutoff of the curved terms with an estimated decay ({opt gwespfree()}, {opt gwdspfree()}, {opt gwnspfree()}, {opt gwdegreefree()}, {opt gwodegreefree()},
{opt gwidegreefree()}, {opt bgwdegreefree1()}, {opt bgwdegreefree2()}, {opt bgwdspfree1()}, {opt bgwdspfree2()}); an integer of 1 or more, default 30 (R: the term argument {cmd:cutoff}). In a fit that
simulates networks the curved block has min(#, nodes - 2) counts (nodes - 1 for a degree term): the numbers of dyads with 1, 2, ... shared partners (nodes of degree 1, 2, ...). As in R, the fit stops
with return code 498 when the observed or a simulated network has a count above the cutoff (a dyad with more shared partners, a node of higher degree); raise {opt gwcutoff()} then. A value of the
number of nodes or more uses every count that can occur. The pseudolikelihood ignores it{p_end}

{marker triad_effects_directed}{...}
{syntab:Triad-closure effects (directed)}
{synopt:{opt transitiveties}}Count of TIED arcs i->j for which there also exists a two-path i->k->j (an existence/threshold indicator, not a count - contrast with {opt gwesp()}/{opt esp()}); directed
networks only{p_end}
{synopt:{opt cyclicalties}}Count of TIED arcs i->j for which there also exists a return two-path j->k->i, closing a directed 3-cycle; directed networks only{p_end}

{marker nodelevel_effects}{...}
{syntab:Dyadic covariate and node-level effects}
{synopt:{opth hamming(netname)}}Hamming distance to a reference network: count of dyads whose tie state differs from that dyad's tie state in {it:netname}{p_end}
{synopt:{opth hamweight(netname)}}Weights for {opt hamming()} (R's {cmd:cov=} and {cmd:attrname=}): the term becomes the sum over dyads of w_ij |y_ij - x_ij|, where w_ij is the value of the dyad in
{it:netname}; dyads without a
tie in {it:netname} weigh 0, as R's default weight. The coefficient is that of the weighted distance; the statistic reported by {cmd:estat} and the goodness of fit is the weighted distance minus the
sum of the weights of the ties
of the reference network{p_end}
{synopt:{opt sender}}One coefficient per node (except a base node) equal to that node's own out-degree; directed networks only{p_end}
{synopt:{opt receiver}}One coefficient per node (except a base node) equal to that node's own in-degree; directed networks only{p_end}

{marker estimation_control}{...}
{syntab:Estimation control}
{synopt:{opt method(mple|mcmle|cd)}}Estimation method; default {it:mcmle} unless the model is dyad-independent, in which case MPLE already is the MLE; {cmd:cd} is contrastive divergence. Further
estimation options ({opt estimate()}, {opt mainmethod()}, {opt init()}, the MPLE and MCMLE controls) are described in {help nwergm_estimation}; {cmd:estimate(bayes)} fits the model by Bayesian
inference ({help nwergm_bayes}); {cmd:nwergm temporal} fits a model to a sequence of networks ({help nwergm_temporal}); {cmd:nwergm stergm} fits separate formation and persistence models to a sequence
of networks ({help nwergm_stergm}); {cmd:nwergm ego} fits a model to egocentrically sampled data, without a network ({help nwergm_ego}){p_end}
{synopt:{opth offset(coefname # [coefname # ...])}}Hold one or more named coefficients fixed at a given value rather than estimating them, matching R ergm's own {cmd:offset()} formula
wrapper. {bf:coefname} must be a coefficient this model would otherwise report (an option must still be typed to register the term, e.g. {opt triangle}, before {opt offset(triangle #)} can fix its own
coefficient - {opt offset()} names an EXISTING coefficient, it does not add a second copy of the term). Works with both {opt method(mple)} and {opt method(mcmle)}. At least one coefficient in the
model must remain free. In a model with a curved (free-decay) term the names are those of the coefficient table: the weight and the decay of the curved term
(e.g. {bf:gwesp_weight} and {bf:gwesp_decay}) can be fixed together or one at a time, and other coefficients can be fixed while the curved term is estimated; a decay must not be negative. The fixed
coefficient is reported at exactly the given value with standard error exactly 0 (matching
R's own real output) and a zero row/column in {bf:e(V)} - see {bf:Remarks} below{p_end}
{synopt:{opt mcll}}Evaluate the log-likelihood of an {opt method(mcmle)} fit by bridge sampling (a Monte Carlo value with its standard error {cmd:e(ll_se)}) even when the model has no dyad-dependent
terms. By default the log-likelihood of such a model, and of a directed model whose only dyad-dependent term is {opt mutual}, is computed exactly at the estimate (the sum over the dyads, or over the
pairs of dyads for {opt mutual}, of the log-likelihood of the dyad or pair; {cmd:e(ll_se)} is 0), as {cmd:logLik()} of R's ergm does for a dyad-independent model; AIC and BIC follow.{p_end}
{synopt:{opt exactll}}Evaluate the log-likelihood exactly also after {opt method(mple)} for a model with {opt mutual} (otherwise the pseudolikelihood is reported); error r(198) for models with other
dyad-dependent terms, for {opt mutual} with missing dyads or constraints, and together with {opt nologlik} or {opt mcll}{p_end}
{synopt:{opt targetstats(numlist)}}Fit the model to given statistics instead of those of the network (R's {cmd:target.stats}): one value for each coefficient of the model, in the order of the
coefficient table. Needs
{cmd:method(mcmle)}; the log-likelihood is not evaluated. The Monte Carlo sampler starts from the observed network and draws networks until the expected statistics equal the targets; use it, for
example, to fit a model that
reproduces a density or a clustering level, or statistics taken from a survey{p_end}
{synopt:{opt san(netname)}}Simulated annealing (R's {cmd:san()}): instead of fitting, change the network {it:netname} given to {cmd:nwergm} until the statistics of the model terms are close to
{opt targetstats()}, and store the
result as the new network {it:netname}. The model terms give the statistics; the annealing makes {opt sansteps()} single-tie moves (default 200,000) with a temperature that falls from {opt santau()}
(default 1) to 0, accepting a
move that increases the weighted squared distance to the targets with probability exp(-increase/temperature). Statistics that are integer counts are usually reached exactly. Not available with curved
terms or constraints; needs
the native plugin{p_end}
{synopt:{opt sansteps(#)}}Number of annealing moves of {opt san()}; default 200000{p_end}
{synopt:{opt godfather(matname)}}Statistics after a list of changes (R's {cmd:ergm.godfather()}): {it:matname} is a Stata matrix with the columns time, tail and head (R: one two-column matrix of tail
and head for each time) and,
optionally, a fourth column with the new value of the dyad (0 or 1; R's third column): without it the dyads are toggled; the changes are applied in the order of the times and the
statistics of the model terms are
stored after each distinct time in {cmd:e(godfather)} (one row for each time, columns as the coefficients; the times are in {cmd:e(godfather_time)}). Nothing is estimated{p_end}
{synopt:{opt santau(#)}}Starting temperature of {opt san()}; default 1{p_end}
{synopt:{opt nologlik}}Do not evaluate the log-likelihood of an MCMLE fit by bridge sampling (R: {cmd:eval.loglik=FALSE}); {cmd:e(ll)}, AIC and BIC are then missing{p_end}
{synopt:{opt bridgesteps(#)}}Number of bridges for the log-likelihood evaluation; default 16 (R: {cmd:bridge.nsteps}){p_end}
{synopt:{opt bridgesamplesize(#)}}Draws per bridge; default the sample size of the last MCMLE iteration (with {cmd:mcmleeffectivesize(0)}: {opt mcmcsamplesize()}){p_end}
{synopt:{opt bridgeinterval(#)}}MCMC thinning within the bridges; default the final MCMLE interval divided by the number of bridges{p_end}
{synopt:{opt mcmcburnin(int)}}MCMC burn-in steps before the recorded draws of each MCMLE iteration (R's {cmd:MCMLE.burnin}); default 16 times {opt mcmcinterval()}, that is 16,384{p_end}
{synopt:{opt mcmcinterval(int)}}MCMC steps between recorded draws (R's {cmd:MCMLE.interval}); default 1,024. Faster but much less reliable settings are {cmd:mcmcburnin(3000) mcmcinterval(50)}{p_end}
{synopt:{opt mcmcsamplesize(int)}}Number of recorded MCMC draws per MCMLE iteration. Default as in R ({cmd:MCMLE.samplesize}): the larger of 256 and 32 times the number of parameters, as the base size
of an adaptive sample that is extended until the effective sample size reaches {opt mcmleeffectivesize()} (the number of draws kept, {cmd:e(mcmc_samplesize)}, is then usually larger). With
{cmd:mcmleeffectivesize(0)} and for fits with {opt obsconstraints()} every iteration records exactly this many draws; default 3,000{p_end}
{synopt:{opt mcmleeff:ectivesize(#)}}Target effective sample size of the adaptive MCMLE sample (R's {cmd:MCMLE.effectiveSize}); default 64. The effective size is computed as in R, from the
multivariate
autoregressive spectral density of the estimating equations ({cmd:spectrum0.mvar()}), and the burn-in is checked with the multivariate Geweke test ({cmd:geweke.diag.mv()}). {cmd:0} switches the
adaptive sample off and uses fixed-size samples (R: {cmd:MCMLE.effectiveSize=NULL}), with the interval grown when the effective size stays low{p_end}
{synopt:{opt mcmleiterations(int)}}Maximum MCMLE outer iterations (R's {cmd:MCMLE.maxit}); default 60. When the limit is reached without convergence the fit is reported with a warning and
{cmd:e(converged)} = 0{p_end}
{synopt:{opt proposal(uniform|random|tnt)}}Metropolis-Hastings proposal weights (R's {cmd:MCMC.prop.weights}); default {it:tnt}, which on a one-mode network is R's default SPDyad proposal (tie/no-tie
steps mixed with steps on dyads that have a shared partner; {opt mcmcprop(sparse)} gives tie/no-tie steps alone, see {help nwergm_constraints}). All have a masked variant when {opt freedyads()} or
{opt blockdiag()} is given{p_end}
{synopt:{opt constraints(formula)}}Sample-space constraints written as in R's {cmd:constraints=} (edges, degrees, odegrees, idegrees, bd, blocks, blockdiag, fixedas, fixallbut, ...), several at once;
see {help nwergm_constraints}{p_end}
{synopt:{opt obsconstraints(formula)}}Observation-process constraints (R's {cmd:obs.constraints}); see {help nwergm_constraints}{p_end}
{synopt:{opt mcmcprop(hints)}}R's {cmd:MCMC.prop} hint formula; default {cmd:sparse + .triadic} (SPDyad), {cmd:sparse} for tie/no-tie steps alone, {cmd:triadic(triFocus=}{it:#}{cmd:)} for another
share of triadic steps; see {help nwergm_constraints}{p_end}
{synopt:{opt mcmcmaxedges(#)}}R's {cmd:MCMC.maxedges}: stop sampling when the network has more ties than this{p_end}
{synopt:{opth freedyads(netname)}}Restrict the dyad space to fit (see {bf:Remarks}): {bf:netname}'s own ties mark which dyads of the network being fit are free to vary during MCMC; every dyad NOT tied
in {bf:netname} is held fixed at its observed value for the rest of the fit (R ergm's own {cmd:fixallbut()} constraint). Compatible with both {opt proposal(uniform)} and {opt proposal(tnt)}, and
native (C)-accelerated when otherwise eligible. See {bf:Limitations} below{p_end}
{synopt:{opth blockdiag(varname)}}Restrict the dyad space to fit (see {bf:Remarks}): only dyads sharing the same value of {bf:varname} are free to vary during MCMC; every cross-value dyad is held
fixed at its observed value for the rest of the fit (R ergm's own {cmd:blockdiag()} constraint). Cannot be combined with {opt freedyads()}. Compatible with both {opt proposal(uniform)} and
{opt proposal(tnt)}, and native (C)-accelerated when otherwise eligible{p_end}
{synopt:{opt seed(int)}}Set the random-number seed before simulating. The same call with the same {opt seed()}, data and plugin gives identical coefficients in any session and whatever was loaded or
fitted before. A different operating system or plugin build, or different {opt mcmcinterval()}, {opt mcmcsamplesize()} or other controls, gives a different (statistically equivalent) Monte Carlo fit;
the stream of random numbers is not the one of R, so results match R only up to Monte Carlo error. Without {opt seed()} the current Stata seed is used. The seed is an integer from 0 to
2147483647{p_end}
{synopt:{opt verbose}}Show MPLE/MCMLE iteration detail{p_end}
{synopt:{opt spcache}}Enable the incremental shared-partner cache for {opt gwesp()}/{opt gwdsp()}/{opt gwnsp()}/{opt esp()}/{opt dsp()}/{opt triangle}/{opt ctriple} on an undirected network; OFF by
default because direct benchmarking found it a net LOSS below roughly average degree 30-40 (the common case) and a net win only above that - enable only for denser undirected networks; no effect on a
directed network or without any of those terms{p_end}
{synopt:{opt fixdensity}}Hold the total tie count fixed during MCMC (R ergm's own {cmd:constraints=~edges}), via a compound tie/non-tie swap proposal rather than the ordinary single-dyad toggle;
native (C)-accelerated when otherwise eligible. Requires {opt method(mcmle)} and at least one term besides {opt edges} (which is dropped, not estimated, under this constraint - see
{bf:Remarks}). Cannot currently be combined with {opt freedyads()}/{opt blockdiag()} - only one dyad-space constraint may be given at a time{p_end}
{synopt:{opt nonative}}Force the Mata backend even on an otherwise plugin-eligible model - for testing or direct comparison against the plugin (C) backend; very slow; not needed for ordinary use,
since {cmd:nwergm} already picks the native backend automatically whenever a model qualifies{p_end}
{synopt:{opt nomcmcsample}}Skip posting {bf:e(mcmcsample)} ({bf:method(mcmle)} only). Populating this matrix from Mata is the single slowest step for a fit with a large {opt mcmcsamplesize()} - a
genuine Stata matrix-engine cost at bulk-data scale (confirmed by direct timing: over 30 seconds at 100,000 rows), not something {help nwergm_estat:estat mcmcdiag}'s own consumption of it can be
blamed for or sped up (reading the already-posted matrix back is fast regardless of size - the cost is entirely in creating it in the first place). Specify {opt nomcmcsample} when fitting with an
unusually large {opt mcmcsamplesize()} and you do not need {cmd:estat mcmcdiag} or to inspect the raw sample directly - the coefficient table, standard errors, and every other stored result are
completely unaffected{p_end}
{synopt:{opt ci}}Show the confidence intervals in the coefficient table. By default the table shows the coefficient names in full, and the intervals are left out (as with {opt noci}) at a
{cmd:set linesize} below 100, where names of up to 32 characters do not fit next to them. With {opt ci} the intervals are shown and long names are cut (e.g. {cmd:nodematch_o~e}){p_end}
{synopt:{opt level(#)}}Confidence level of the intervals; giving it also shows them, as {opt ci}; default {cmd:level(95)} or as set by {cmd:set level}{p_end}
{synopt:{it:{help estimation_options##display_options:display_options}}}{opt noci}, {opt nopvalues}, {opt cformat(%fmt)}, {opt pformat(%fmt)}, {opt sformat(%fmt)} and the other display options of
Stata's estimation commands{p_end}

{p2colreset}{...}


{title:Dialog boxes}

{pstd}
{cmd:db nwergm} opens a dialog with tabs for the terms (basic, degree, triad, covariate, dyadic, two-mode, curved, operators),
the constraints, missing data and sample space, the estimation method, the MCMC and bridge-sampling settings and the output.
Every term and option of {cmd:nwergm} can be set there.
{cmd:db nwergm_simulate} opens the dialog of {cmd:nwergm simulate} (drawing networks from a model with given coefficients) and
{cmd:db nwergm_estat} the dialog of the postestimation commands {cmd:estat gof}, {cmd:estat mcmcdiag}, {cmd:estat ic} and
{cmd:nwergm simulate} from a fit. The dialogs are installed with the package and appear in the {cmd:Network Analysis} menu when the
menu is installed with {cmd:nwinstall}.


{title:Replaying results}

{pstd}
Typed without arguments (or with display options only: {opt ci}, {opt level(#)}, {opt nopvalues}, {opt cformat()}, ...), {cmd:nwergm} redisplays the results of the last {cmd:nwergm} fit;
{cmd:estimates replay} works as well. The postestimation commands ({cmd:estat gof}, {cmd:nwergm simulate} from a fit,
{cmd:predict}) use the model of the last fit, which {cmd:nwergm} keeps in memory; a refused {cmd:nwergm} call and
{cmd:nwergm simulate} from a given model leave it in place. After {cmd:estimates restore} of an earlier fit they stop
with an error (r(498)) and ask for a refit.

{pstd}
Coefficient names longer than 32 characters (the limit of Stata names), for example {cmd:nodecov_} plus a long
variable name, are cut to 32 characters; names that would then be equal get a numbered ending.


{title:Description}

{pstd}
{cmd:nwergm} fits an exponential-family random graph model (ERGM) to the network(s) in
{help netname} (default: the currently set network). The sampler, the change statistics of the
terms and the pseudolikelihood design matrix run in a compiled plugin that ships with the package;
the rest is written in Mata and Stata. No R or other external statistical software is called at any
point. {cmd:nwergm} was developed from Statnet's {cmd:ergm} R package (see
{browse "https://cran.r-project.org/package=ergm":statnet.org}): the term definitions, the
estimators and the defaults follow {cmd:ergm}, and the results were compared numerically with it; see
{help nwergm##provenance:Provenance} below.

{pstd}
{cmd:nwergm} implements a large part of Statnet's own {cmd:ergm}
term surface and estimation machinery: a term registry, Metropolis-Hastings simulation with a
genuine tie/no-tie proposal, maximum pseudolikelihood estimation, and Monte Carlo maximum
likelihood estimation, backed by an effect library covering the full node-covariate family,
dyadic covariates, the geometrically weighted family (including directed shared-partner support
and curved/free-decay estimation under both {opt method(mple)} and {opt method(mcmle)}), fixed
shared-partner counts, the complete degree-distribution family, and directed triad-closure terms
- see {help nwergm##limitations:Limitations} below for the complete current list, plus a
two-mode (bipartite) term family ({help nwergm_bipartite:two-mode terms}) and the sample-space
constraints of R's {cmd:constraints=} and {cmd:obs.constraints=} ({help nwergm_constraints:constraints}).
What still sets {cmd:nwergm} apart from full parity is scope: temporal networks and directed two-mode
networks are not supported, a valued network is fitted as a binary graph (see {help nwergm##limitations:Limitations}),
and 125 of the 139 terms of {cmd:ergm} 4.12.0 are implemented (the 13 terms for valued networks and the
operator {cmd:B} are not).

{pstd}
{opt method()} selects the estimation method. If every requested term is dyad-independent
(the node-covariate family - {opt edges}, {opt nodematch()}, {opt nodematchdiff()},
{opt nodecov()}, {opt nodeicov()}/{opt nodeocov()}, {opt absdist()}, {opt nodefactor()},
{opt nodeofactor()}/{opt nodeifactor()}, {opt nodemix()}, {opt sender}, {opt receiver} - plus
the dyadic-covariate terms {opt edgecov()}/{opt hamming()}) and no dyad-DEPENDENT term
({opt mutual}, any geometrically weighted term, any degree-distribution term, {opt triangle},
{opt ctriple}, {opt transitiveties}, {opt cyclicalties}, {opt esp()}, or {opt dsp()}) is
present, maximum pseudolikelihood {it:is} the maximum likelihood estimate - {cmd:nwergm}
detects this automatically and reports {opt method(mple)} results directly (labeled as such,
not as full ERGM MLE) without ever running MCMC. Otherwise the default is
{opt method(mcmle)}: pseudolikelihood is used only as the starting value for Monte Carlo maximum
likelihood. This applies equally to a curved (free-decay) term ({opt gwespfree()} and its five
counterparts) - the curved MPLE fit is the {opt method(mcmle)} starting point, and MCMLE then
refines it using R ergm's own steplength/convergence approach (Hummel, Hunter, and Handcock
2012).

{pstd}
A curved decay parameter can be weakly identified on a small or sparse network, in which case
the fit legitimately converges to a boundary solution - decay near 0 (near-complete collapse to
a single shared-partner-count effect) or, less often, a large decay (near-complete insensitivity
to shared-partner count beyond the first). This is a property of the statistical model, not a
bug: R's own {cmd:ergm} converges to the same kind of boundary solution on the same data, and can
fail to converge at all on a genuinely poorly-identified network (occasionally so does
{cmd:nwergm}, reported honestly as a non-converged fit rather than a plausible-looking wrong
number - see {bf:e(converged)} below). A large standard error on the decay coefficient is the
usual sign this has happened; consider a longer {opt mcmcburnin()}, a larger
{opt mcmcsamplesize()}, a different starting decay, or a fixed-decay ({opt gwesp()} etc.) or
non-curved model instead.

{pstd}
{opt offset()} fixes a named coefficient at a known value instead of estimating it - useful for
imposing a theoretically-motivated effect size, reproducing a published model exactly, or holding
a nuisance term constant. Internally: for {opt method(mple)}, the fixed term's own known
contribution is passed to the underlying logistic regression as a GLM offset (the standard
mechanism for a fixed-coefficient term in any exponential-family regression), and only the
remaining coefficients are estimated; for {opt method(mcmle)}, the Newton step is restricted to
the free coefficients only, while the fixed term's own contribution still fully participates in
MCMC sampling (fixing a coefficient does not remove its term from the model - the network is
still simulated as if that effect were really present at the given strength). Multiple
coefficients may be fixed in one model: {bf:offset(mutual 2 gwesp_weight 0.5)}.

{pstd}
With a curved (free-decay) term, {opt offset()} names the parameters of the coefficient table, as R's
{cmd:offset()} does for the term's parameters:

{phang2}{cmd:. nwwebuse lazega, nwclear}{p_end}
{phang2}{cmd:. nwergm lazega_fr, edges mutual gwespfree(0.5) offset(gwesp_weight 0.8 gwesp_decay 0.5)}{p_end}
{phang2}{cmd:. nwergm lazega_fr, edges mutual gwespfree(0.5) offset(gwesp_decay 0.5)}{p_end}
{phang2}{cmd:. nwergm lazega_fr, edges mutual gwespfree(0.5) offset(mutual 2 gwesp_decay 0.5)}{p_end}

{pstd}
The first fixes the whole term (R: {cmd:offset(gwesp(fixed=FALSE))} with {cmd:offset.coef=c(0.8, 0.5)}); the
second fixes the decay and estimates the weight (R: {cmd:offset(gwesp(fixed=FALSE), which=2)}), which gives
the same fit as {opt gwesp(0.5)}; the third fixes {opt mutual} and the decay. Fixing {cmd:gwesp_weight} alone estimates the decay (R:
{cmd:which=1}); such fits often fail to converge. The pseudolikelihood fit and the Monte Carlo steps work on the estimated parameters only;
the offsets keep their values throughout, and the degrees of freedom of the log-likelihood count the
estimated parameters only. A decay must be 0 or positive (as for {opt gwesp()}; error 198 otherwise).

{marker limitations}{...}


{marker native}{...}
{title:Performance: the native (C) MCMC backend}

{pstd}
The Metropolis-Hastings sampler, the change statistics of the terms, the observed statistics, the
pseudolikelihood design matrix and the Newton iterations of curved pseudolikelihood fits are written in C
and run in a Stata plugin that ships with the package; there is nothing to turn on and no option to set.
{bf:e(native)} records that the plugin ran. The estimating step of the Monte Carlo algorithm, the covariance,
the diagnostics and the output are written in Mata and Stata. The sampling and observation constraints
({opt freedyads()}, {opt blockdiag()}, {opt fixdensity}, {opt constraints()}, {opt obsconstraints()}),
{opt structural()} and the operators exist in the plugin only and stop with a message when it is missing.

{pstd}
A slower Mata implementation of the other terms also exists. It is used only when the plugin file
for the platform is missing, when the option {opt nonative} is given (for testing and comparison), or when a
model exceeds the capacity of the plugin. The two are statistically indistinguishable for {opt method(mcmle)}
(independent random-number streams, so not bit-identical sample paths, but the same target distribution) and give a bit-identical design matrix for
{opt method(mple)}.

{pstd}
{bf:Warning: the Mata fallback is very slow.} The Mata backend is meant for testing and comparison, not for
production use. It is typically about a hundred times slower, or more, than the compiled plugin (the Lazega model of the
manual takes 31 seconds against 0.6 seconds, a fit with {opt bgwdsp1()} had not finished after 29 minutes, and
a fit with {cmd:constraints(bd(maxout=30))} takes 165 seconds against 0.16 seconds). When a Monte Carlo fit
({opt method(mcmle)}), {cmd:estat gof} or {cmd:nwergm simulate} runs without the plugin, {cmd:nwergm} prints one
warning line before the computation starts, giving the reason: option {opt nonative}, the plugin file for the
platform not found (reinstall the package with {cmd:net install nwergm, replace}; the file
{cmd:ergm_mcmc_macos.plugin}, {cmd:ergm_mcmc_unix.plugin} or {cmd:ergm_mcmc_windows.plugin} must be on the
{cmd:adopath}), or a model outside the capacity of the plugin. No warning is printed when the plugin is used.

{pstd}
The native backend requires a compiled plugin for the current platform (macOS, Linux and Windows plugins
are built by the package's continuous-integration workflow and ship with the package). Given
a compiled plugin, every term and every constraint mechanism {cmd:nwergm} implements is
native-eligible - the one-mode term library ({opt edges}, {opt mutual}, every node-covariate term,
the full degree-distribution family, and the entire shared-partner family under every
{opt type()}); the dyadic-covariate terms {opt edgecov()}/{opt hamming()}; the two-mode
(bipartite) term library ({opt bcov1()}/{opt bcov2()}/{opt bfactor1()}/{opt bfactor2()}/
{opt bdegree1()}/{opt bdegree2()}/{opt bstar1()}/{opt bstar2()}/{opt bnodematch1()}/
{opt bnodematch2()}/{opt bgwdegree1()}/{opt bgwdegree2()}); every curved (free-decay) term's own
raw statistic ({opt gwespfree()}/{opt gwdegreefree()}/{opt gwdspfree()}/{opt gwnspfree()}/
{opt gwodegreefree()}/{opt gwidegreefree()}); and {opt offset()}/{opt freedyads()}/
{opt blockdiag()}/{opt fixdensity}, none of which change a model's own native eligibility (a
masked or fixed-density model runs native exactly when an ordinary model with the same terms
would - see {bf:Remarks} above for {opt fixdensity}'s own compound tie/non-tie swap proposal,
which the native backend implements too). A model still falls back to the Mata sampler as a
whole when it exceeds the native backend's own fixed capacity limits on term/attribute/covariate
count - the WHOLE model, never "some terms in C, some in Mata", since every term's own change
statistic must be evaluated on every proposal, and there is no way to cross the Mata/C boundary
selectively without doing so on every single MCMC step (which would defeat the entire purpose).

{pstd}
For a curved term ({opt gwespfree()}/{opt gwdegreefree()}/{opt gwdspfree()}/
{opt gwodegreefree()}/{opt gwidegreefree()}) under {opt method(mple)}, the native backend
additionally fits the Newton-Raphson optimization itself in C (not just the design-matrix
build), when eligible - still exposed only via {bf:e(native)}, since a curved fit and its own
design-matrix build always share the same native-or-Mata routing. On a genuine boundary solution
(the estimated decay collapsing toward 0, a real, if uncommon, outcome discussed under
{opt method()} above), the native fit uses the same generalized-inverse handling of a singular
final Fisher information matrix that Mata's own {cmd:invsym()}-based fit uses, rather than
falling back to Mata. Under {opt method(mcmle)}, a curved term's MCMC sampling is
native-accelerated the same way any other {opt method(mcmle)} fit's is; the outer estimating
step itself (translating each simulated sample into the next coefficient update) always runs in
Mata, curved or not.

{pstd}
Speed relative to R's {cmd:ergm} depends on the model. With the default settings on both sides,
{cmd:nwergm} was 2.8 to 10.2 times faster than {cmd:ergm} 4.12.0 on the eight benchmark models of the
manual (networks of 30 to 1,000 nodes, median of seven fits); this does not say that every model is
faster. The cost of a Monte Carlo fit grows with the size of the network, the terms and the number of
iterations. Check the timing of your own model before relying on it; the website {browse "https://nwcommands.org/nwergm/":nwcommands.org/nwergm} describes the
comparison with R.


{marker pernode}{...}
{title:Models with one coefficient per node}

{pstd}
{opt sender} and {opt receiver}, and factor terms on an attribute with many levels, give one coefficient per
node or level, so a model can have hundreds or thousands of coefficients. A dyad-independent model of this
kind ({cmd:edges sender receiver}, possibly with node and dyadic covariates) is fitted by the pseudolikelihood,
which then equals the likelihood; {cmd:nwergm} uses a sparse design for it, and a directed network of 1,000
nodes (2,000 coefficients) takes a few seconds.

{pstd}
A dyad-dependent model with such terms (for example {cmd:edges mutual sender receiver}) needs
{opt method(mcmle)}. As in R's {cmd:ergm}, every iteration draws a sample whose size grows with the number of
coefficients (32 draws per coefficient), and the work of an iteration grows with the square of that number.
Such fits are practical up to a few hundred nodes: {cmd:edges mutual sender receiver} on a directed network
of 100 nodes (200 coefficients) converged after 15 iterations in about 20 minutes. For larger networks,
replace the per-node terms with node covariates or degree terms ({opt gwodegree()}, {opt gwidegree()}), or
use {opt method(mple)}; for a dyad-dependent model the pseudolikelihood estimate is only an approximation, and
its standard errors are too small.


{title:Postestimation}

{pstd}
{help nwergm_estat:estat mcmcdiag} reports basic diagnostics for the final MCMC simulation
(mean/SD/autocorrelation/effective sample size per statistic, plus the overall acceptance rate)
after {opt method(mcmle)}. Not available after a pure MPLE fit, which involves no MCMC
simulation.

{pstd}
{help nwergm_estat:estat gof} compares networks simulated from the fitted model with the network
{cmd:nwergm} was fitted on, as R's {cmd:gof()} (degree distributions, shared partners, geodesic
distances, triad census and the model statistics) - available after either estimation method.
See {help nwergm_estat} for full details.

{pstd}
{cmd:estat ic}, {cmd:lrtest} and {cmd:predict} (conditional tie probabilities, as {cmd:predict.ergm} in R) are described in {help nwergm_fit}, which
also explains how missing dyads and missing covariate values are handled.


{title:Simulation}

{p 8 17 2}
{cmdab: nwergm} {cmd:simulate}
{it:nodes}
{cmd:,}
{opt edges} [{opt mutual}]
[{it:{help nwergm##simulate_terms:term options}}]
[{opt type(OTP|ITP|OSP|ISP|RTP)}]
{opt theta(numlist)}
[{opt directed}
{opt bipartite(#)}
{opt structural(termlist)}
{opt nsim(int)}
{opt mcmcburnin(int)}
{opt mcmcinterval(int)}
{opt proposal(uniform|tnt)}
{opt mcmcprop(hints)}
{opt basis(netname)}
{opt constraints(formula)}
{opt seed(int)}
{opt generate(string)}
{opt name(string)}
{opt replace}
{opt output(network|stats)}
{opt spcache}
{opt nonative}]

{pstd}
{cmd:nwergm simulate} draws one or more networks from a fully-specified ERGM (fixed
coefficients, not estimated) via the same native Metropolis-Hastings sampler {cmd:nwergm}
itself uses for estimation - matching {cmd:simulate.ergm} of the
{browse "https://cran.r-project.org/package=ergm":ergm} package. {it:nodes} is the number of nodes to simulate on (no
existing network is required or read). {opt bipartite(#)} simulates an undirected two-mode network whose first {it:#} nodes
form mode 1 (needed for the two-mode terms). {opt basis()} starts the chain from an existing network with {it:nodes} nodes
(the draws get its node names), and {opt constraints()} restricts the sample space as in {help nwergm_constraints}; both need
the native plugin and cannot be combined with {opt bipartite()}.

{marker simulate_terms}{...}
{pstd}
{cmd:nwergm simulate} supports the term options of the {cmd:nwergm} {bf:Syntax} section above with fixed decay, the
two-mode terms of {help nwergm_bipartite:nwergm (two-mode)} without the curved ones, and {opt structural()}. The
covariate terms of {help nwergm_covterms} ({opt absdiffcat()}, {opt diff()}, {opt smalldiff()}, {opt sociality()},
{opt attrcov()}, {opt dyadcov()}, {opt mm()}, the {opt *covrange()} and {opt *factordistinct()} terms), the curved
(free-decay) terms, {opt operators()}, {opt offset()}, {opt freedyads()}, {opt blockdiag()} and {opt fixdensity} are
not available here; draw from a fitted model with them by {cmd:nwergm simulate} without {it:nodes} (see {help nwergm_estimation}).
Each family sources its data the same way it does during estimation:

{p2colset 9 32 34 2}{...}
{p2col:{it:no external data}}{opt mutual}, {opt concurrent}, {opt triangle}, {opt ctriple},
{opt transitiveties}, {opt cyclicalties}, {opt degree(numlist)}, {opt odegree(numlist)},
{opt idegree(numlist)}, {opt kstar(numlist)}, {opt ostar(numlist)}, {opt istar(numlist)},
{opt degrange(numlist)}/{opt degrangeto(numlist)} (and the {opt o}-/{opt i}- directed
analogues), {opt esp(numlist)}, {opt dsp(numlist)}, and the full geometrically weighted family
({opt gwesp}/{opt gwdsp}/{opt gwnsp}/{opt gwdegree}/{opt gwodegree}/{opt gwidegree}, all
{it:real}, decay value only){p_end}
{p2col:{it:node covariate}}{opt nodematch(varname)}, {opt nodematchdiff(varname)},
{opt nodecov(varname)}, {opt nodeicov(varname)}, {opt nodeocov(varname)}, {opt absdist(varname)},
{opt nodefactor(varname)}, {opt nodeofactor(varname)}, {opt nodeifactor(varname)},
{opt nodemix(varname)}, {opt sender}, {opt receiver} - read via {cmd:st_data()} from
{it:the currently active Stata dataset}, exactly as estimation reads them from whatever dataset
is loaded alongside the network being fit. The active dataset must already have {it:nodes}
observations with the named variable populated before calling {cmd:simulate} (e.g.
{cmd:set obs 20} + {cmd:gen mygroup = ...}); {opt sender}/{opt receiver} need no real
covariate at all, since their own "attribute" is just each node's own index.{p_end}
{p2col:{it:dyadic covariate}}{opt edgecov(netnames)}, {opt hamming(netnames)} (several networks in one option) - read from
{it:netname}, an already-{help nwset:set}/loaded reference network of the same size as
{it:nodes}, exactly as estimation reads a dyadic covariate from a second network object.{p_end}

{pstd}
{opt type()} selects which of the five directed shared-partner definitions (default {bf:OTP}) any
{opt gwesp}/{opt gwdsp}/{opt gwnsp}/{opt esp()}/{opt dsp()} term simulates under, with {opt directed}
- exactly the same option, with the same meaning, as {cmd:nwergm}'s own estimation path; see that
command's own {bf:Remarks} section for the five definitions.

{pstd}
{opt theta()} supplies one coefficient per model statistic, in the fixed order in which {cmd:nwergm} builds
the model, not in the order in which the options are typed (Stata's option parsing does not keep that order).
Broadly: {opt edges}, {opt mutual}, the node-attribute terms ({opt nodematch()}, {opt nodecov()},
{opt nodefactor()} ...), the degree and triad terms ({opt degree()}, {opt odegree()}, {opt idegree()},
{opt concurrent}, {opt triangle}, {opt ctriple}), {opt nodeofactor()}/{opt nodeifactor()}, the star terms
({opt kstar()}, {opt ostar()}, {opt istar()}), the ranges and shared-partner counts ({opt degrange()},
{opt esp()}, {opt dsp()}), {opt transitiveties}/{opt cyclicalties}, the terms of {opt structural()} (on a
directed network {opt triangle} is one of them), {opt sender}/{opt receiver}, the dyadic covariates
({opt edgecov()}, {opt hamming()}) and last the geometrically weighted terms. A term with several
statistics (e.g. {opt nodefactor()} with several non-base levels, or {opt degree(2 3 4)}) takes that many
consecutive values, in the order of its levels or values. When {opt theta()} has the wrong number of values,
{cmd:nwergm simulate} stops with a message that lists the statistics in the expected order; typing the
command with {cmd:theta(0)} is the quickest way to see that order.

{pstd}
{bf:The data in memory.} When the draws are on the nodes of the data in memory, the data is kept: all variables, in
their row order. That is the case when the data has {it:nodes} observations and either holds no network (node attributes
made with {cmd:set obs} and {cmd:generate}), or {opt basis()} names a network whose nodes are the rows, or the networks in
memory are on these rows; without {opt basis()} the draws then get the node names of the rows ({cmd:_nwnode}), since node
{it:i} of a draw is row {it:i}, whose attributes the node-attribute terms read. Simulating on another number of nodes replaces
the data with the node data of the draws (the node names and {cmd:_nwinclude}); the covariates read for the terms are
not carried over. {cmd:nwergm simulate} from a fitted model (without {it:nodes}) keeps the data, except with
{cmd:output(edgelist)}, which replaces it by the list of ties.

{pstd}
{opt nsim(int)} (default 1) draws that many independent networks (a fresh burn-in for each,
matching {cmd:nwergm}'s own control conventions rather than continuing one long chain), named
{opt generate()}{cmd:_1}, {opt generate()}{cmd:_2}, ... when {opt nsim()}{cmd: > 1} (default stub
{cmd:ergmsim}), or plain {opt generate()} (default {cmd:ergmsim}) when {opt nsim(1)}. {opt name()} is the same option as
{opt generate()}. When a network that you name in this way exists, the command stops before it simulates anything:
add {opt replace}, or choose another name. The draws under the default names ({cmd:ergmsim}; {cmd:sim} from a fit) are
overwritten by the next run without {opt replace}.

{pstd}
{opt output(stats)} (R: {cmd:output = "stats"}; default {opt output(network)}) stores only the statistics of the draws and creates no networks:
{opt generate()} then names a new frame with one row per draw and one variable per model term (a frame that you name and that exists is only
overwritten with {opt replace}; the data in memory stay as they are). A frame has no limit on the number of draws, where a Stata matrix stops at 800 rows in Stata/BE. This is the
fast way to simulate many draws, for example {cmd:nwergm simulate 30, edges mutual theta(-3 1) directed nsim(1000) mcmcburnin(0) mcmcinterval(1) output(stats) generate(draws)},
then {cmd:frame draws: summarize}: without {opt output(stats)} every draw is stored as a network, and storing each one costs more as more networks are
in memory.

{pstd}
As in R's {cmd:simulate()}, {opt mcmcinterval()} defaults to 1,024 and {opt mcmcburnin()} to 16 times
the interval (16,384). {cmd:mcmcburnin(3000) mcmcinterval(50)} is faster but much less
reliable.

{pstd}
The draws are made by the native plugin whenever it supports the model (the Mata sampler otherwise, with the same results in
distribution). {opt nonative} forces the Mata sampler, for testing and comparison; it is much slower. Networks drawn with a given
{opt seed()} differ between the two samplers.


{title:Network types}

{pstd}
{bf:Directed:} supported; most terms have directed and undirected forms (see the term list). {bf:Valued:} binary model only: a valued network is fitted as its 0/1 graph
(a tie where the value is not zero), as R's ergm without {cmd:response=}, with a note that the tie values are ignored. {bf:Two-mode:} undirected only, with the terms of
{help nwergm_bipartite:nwergm (two-mode)} (here: {opt edges} and the {opt bcov}, {opt bfactor}, {opt bdegree}, {opt bstar}, {opt bnodematch} and {opt bgwdegree}
options for modes 1 and 2); see {help nwergm##limitations:Limitations}. {bf:Signed:} not supported. See {help nwnetworktypes}.{p_end}


{title:Limitations}

{pstd}
{cmd:nwergm} estimates {bf:binary, static} ERGMs only:

{p2colset 9 13 15 2}{...}
{p2col: o}Two-mode (bipartite) networks are supported with the terms listed in
{help nwergm_bipartite:nwergm (two-mode)} (the mode-specific terms of R, whose option names carry the mode
digit at the end, such as {opt bdegree1()} for {cmd:b1degree()}, and the undirected one-mode terms that R
accepts on a two-mode network). The reported coefficient names keep R's spelling. Directed two-mode
networks are rejected with an explicit error, as are the terms R does not allow on a two-mode network
({opt mutual}, {opt gwdegree()} and others) - never silently projected to one mode.{p_end}
{p2col: o}Temporal networks (snapshot/interval/event metadata) are rejected with an explicit
error - never silently collapsed to a single static slice.{p_end}
{p2col: o}A valued/weighted network is fitted as the binary graph in which a tie is present when its value
is not zero, as {cmd:ergm} does without {cmd:response=}; {cmd:nwergm} prints one note that the tie values
are ignored (no note when every tie value is 1). Valued ERGMs, which model the values as the outcome
(Krivitsky 2012), are a materially different framework and are not implemented.{p_end}
{p2col: o}{opt freedyads()} and {opt blockdiag()} restrict which dyads the MCMC proposal may ever
toggle - every other dyad is held fixed at its observed value for the rest of the fit (matching
R ergm's own {cmd:constraints=~fixallbut()} and {cmd:constraints=~blockdiag()} respectively).
Degree and egocentric constraints (and the other terms of R's {cmd:constraints=}) are available
through {opt constraints()}, see {help nwergm_constraints}. Both
{opt proposal(uniform)} and {opt proposal(tnt)} have a masked variant (masked
TNT restricts every population count - total dyads, current tie count, the "pick a random
existing tie" draw - to the free-dyad subspace only; a fully-free mask is statistically identical
to the ordinary unmasked proposal, confirmed by certification), so a constrained fit gets the
same TNT mixing advantage an unconstrained fit does, and MCMC sampling for a constrained model is
native (C)-accelerated when otherwise eligible (much faster than the Mata sampler) - only {opt method(mple)}/curved fits keep using their own Mata-only free-dyad path
regardless. Verified to reproduce R ergm's own {cmd:fixallbut()} MPLE fit exactly (a fixed dyad's
own likelihood contribution is a theta-independent constant, so it drops entirely out of the
pseudolikelihood - confirmed directly: logit of the FREE-dyads-only density, not the full
network's own density). Only one of
{opt freedyads()}/{opt blockdiag()} may be given at a time.{p_end}
{p2col: o}{opt fixdensity} is a third, mutually exclusive dyad-space constraint: rather than
restricting WHICH dyads may vary (as {opt freedyads()}/{opt blockdiag()} do), it holds the total
tie COUNT itself invariant via a compound tie/non-tie swap proposal (R ergm's own
{cmd:constraints=~edges}), so cannot currently be combined with either. Requires
{opt method(mcmle)} (a fixed-density fit is never a plain MPLE, since MPLE never runs MCMC at all)
and at least one term besides {opt edges}; {opt edges} itself is simply never registered as an
estimated term under this constraint, rather than fit and reported as a theta-independent
constant the way R ergm itself displays it.{p_end}
{p2colreset}{...}

{pstd}
The effect library (see the {cmd:Syntax} block above for the complete option list) covers, in
addition to
{opt edges}/{opt mutual}: the node-covariate family ({opt nodematch()}, {opt nodematchdiff()},
{opt nodecov()}, {opt nodeicov()}/{opt nodeocov()}, {opt absdist()}, {opt nodefactor()},
{opt nodeofactor()}/{opt nodeifactor()}, {opt nodemix()}, {opt sender}, {opt receiver}); dyadic
covariates ({opt edgecov()}, {opt hamming()}); the geometrically weighted family
({opt gwesp()}/{opt gwdsp()}/{opt gwnsp()}/{opt gwdegree()}/{opt gwodegree()}/{opt gwidegree()})
with FIXED decay, plus a curved/free-decay counterpart for each of these five
terms ({opt gwespfree()}/{opt gwdegreefree()}/{opt gwdspfree()}/{opt gwnspfree()}/{opt gwodegreefree()}/
{opt gwidegreefree()}, both {opt method(mple)} and {opt method(mcmle)} supported); fixed shared-partner
counts ({opt esp()}/{opt dsp()}); the degree-distribution family ({opt degree()}/{opt odegree()}/
{opt idegree()}/{opt concurrent}/{opt kstar()}/{opt ostar()}/{opt istar()}/{opt degrange()}/
{opt odegrange()}/{opt idegrange()}); directed triad-closure terms ({opt triangle}/
{opt ctriple}/{opt transitiveties}/{opt cyclicalties}); and, for two-mode (bipartite) networks
only, the mode-restricted covariate family ({opt bcov1()}/{opt bcov2()}/{opt bfactor1()}/
{opt bfactor2()} - R ergm's own {cmd:b1cov()}/{cmd:b2cov()}/{cmd:b1factor()}/{cmd:b2factor()}
terms) and the mode-restricted degree/star family ({opt bdegree1()}/{opt bdegree2()}/
{opt bstar1()}/{opt bstar2()} - R's own {cmd:b1degree()}/{cmd:b2degree()}/{cmd:b1star()}/
{cmd:b2star()} terms) and the mode-restricted homophily/geometrically-weighted-degree family
({opt bnodematch1()}/{opt bnodematch2()}/{opt bgwdegree1()}/{opt bgwdegree2()} - R's own
{cmd:b1nodematch()}/{cmd:b2nodematch()}/{cmd:gwb1degree()}/{cmd:gwb2degree()} terms).
{opt gwesp()}/{opt gwdsp()}/{opt gwnsp()}/
{opt esp()}/{opt dsp()} also support directed networks via any of FIVE directed shared-partner
definitions, selected with {opt type()} (default {bf:OTP}, R ergm's own default) and applied
uniformly to every one of these five terms present in the same model:

{p2colset 9 22 24 2}
{p2col:{bf:OTP}}outgoing two-path, i->k->j (the default){p_end}
{p2col:{bf:ITP}}incoming two-path, i<-k<-j{p_end}
{p2col:{bf:OSP}}outgoing shared partner, i->k<-j (i and j share an out-neighbor k){p_end}
{p2col:{bf:ISP}}incoming shared partner, i<-k->j (i and j share an in-neighbor k){p_end}
{p2col:{bf:RTP}}reciprocated two-path, i<->k<->j (k is a shared partner only through a mutual tie on each leg){p_end}
{p2colreset}

{pstd}
All five directed shared-partner definitions R ergm itself offers are implemented. Two-mode/
bipartite networks are supported with their own term family (see {help nwergm_bipartite:nwergm (two-mode)}); {cmd:balance}/signed-network terms are blocked (signed networks are not a
supported data type at all). {opt freedyads()}, {opt blockdiag()}, and {opt fixdensity} cover the
dyad-space and tie-count constraints; the degree, degree-distribution, bounded-degree, egocentric
and the other constraints of R are given with {opt constraints()} (see {help nwergm_constraints}), and
fixed coefficients with {opt offset()} (see the {cmd:Syntax} block above). Basic MCMC diagnostics ({help nwergm_estat:estat mcmcdiag})
and basic goodness of fit ({help nwergm_estat:estat gof}) are both available; see
{help nwergm_estat}.


{title:Examples}

	{cmd:. nwwebuse florentine, nwclear}
	{cmd:. nwergm flomarriage, edges}
	{cmd:. nwergm flomarriage, edges nodecov(wealth)}
	{cmd:. nwergm flomarriage, edges gwesp(.5)}


{title:Stored results}

{synoptset 30 tabbed}{...}
{p2col 5 30 34 2: Scalars}{p_end}
{synopt:{bf:e(N)}}number of informative dyads (observed, not missing, not constrained){p_end}
{synopt:{bf:e(nmissing)}}number of missing dyads{p_end}
{synopt:{bf:e(ll)}, {bf:e(ll_0)}}log-likelihood and null-model log-likelihood; see {help nwergm_fit}{p_end}
{synopt:{bf:e(df_m)}, {bf:e(rank)}, {bf:e(df_resid)}}see {help nwergm_fit}{p_end}
{synopt:{bf:e(aic)}, {bf:e(bic)}, {bf:e(deviance)}, {bf:e(deviance_0)}, {bf:e(ll_se)}}see {help nwergm_fit}{p_end}
{synopt:{bf:e(nodes)}}number of nodes{p_end}
{synopt:{bf:e(trifocus)}}share of triadic steps of the SPDyad proposal (missing when it is not used){p_end}
{synopt:{bf:e(ties)}}number of observed ties{p_end}
{synopt:{bf:e(curved)}}1 if the model has a curved (free-decay) term, 0 otherwise{p_end}
{synopt:{bf:e(converged)}}after {opt method(mcmle)}: 1 if MCMLE's own convergence test was satisfied; after {opt method(mcmle)}: also 0 when the maximum likelihood estimate does not exist (see
{cmd:e(mle_exists)}); after {opt method(mple)}: 0 when the pseudolikelihood estimate does not exist (see
{opt mplecheck()} in {help nwergm_estimation}; not with {cmd:mpletype(penalized)}), otherwise 1{p_end}
{synopt:{bf:e(mple_exists)}}posted unless {cmd:mplecheck(off)}: 0 when the existence check found that the maximum pseudolikelihood estimate does not exist (the ties are separated by a statistic: the
{cmd:The MPLE does not exist!}
warning), otherwise 1; after {opt method(mcmle)} this describes the starting value only{p_end}
{synopt:{bf:e(mle_exists)}}after {opt method(mcmle)}: 0 when an observed statistic lies at the boundary of the final simulated statistics (no draw below it, or none above it; R: "at their
smallest/greatest attainable values", coefficient -Inf/+Inf, for example {opt triangle} on a network without triangles), otherwise 1; not checked for curved terms, missing dyads or constraints{p_end}
{synopt:{bf:e(mcmle_iterations)}}number of MCMLE outer iterations run (method(mcmle) only){p_end}
{synopt:{bf:e(mcmc_acceptrate)}}Metropolis-Hastings acceptance rate, final simulation (method(mcmle) only){p_end}
{synopt:{bf:e(mcmc_burnin)}}MCMC burn-in steps used (method(mcmle) only){p_end}
{synopt:{bf:e(mcmc_interval)}}MCMC thinning interval requested (method(mcmle) only){p_end}
{synopt:{bf:e(mcmc_interval_final)}}MCMC thinning interval actually used for the last iteration - may
exceed e(mcmc_interval) if the adaptive-interval mechanism grew it
to reach an adequate effective sample size (method(mcmle) only){p_end}
{synopt:{bf:e(mcmc_samplesize)}}MCMC recorded-draw count used (method(mcmle) only){p_end}
{synopt:{bf:e(native)}}1 if the native (C) backend was used for this run (the MCMC sampler
for method(mcmle); the MPLE design-matrix build for method(mple)),
0 if the Mata implementation ran instead - purely informational,
see {help nwergm##native:Performance} below{p_end}
{synopt:{bf:e(spcache)}}1 if the shared-partner cache of {opt spcache} was used (method(mcmle) only){p_end}

{p2col 5 30 34 2: Macros}{p_end}
{synopt:{bf:e(cmd)}}{bf:nwergm}{p_end}
{synopt:{bf:e(title)}}title of estimation{p_end}
{synopt:{bf:e(depvar)}}name of the estimated network{p_end}
{synopt:{bf:e(version)}}release of {cmd:nwergm} that produced the results{p_end}
{synopt:{bf:e(method)}}{bf:mple} or {bf:mcmle} (also for contrastive divergence and stochastic approximation){p_end}
{synopt:{bf:e(estimate)}}{bf:MLE}, {bf:CD} or {bf:SA} (method(mcmle) only){p_end}
{synopt:{bf:e(constraints)}, {bf:e(obsconstraints)}}the {opt constraints()} and {opt obsconstraints()} given (method(mcmle) only){p_end}
{synopt:{bf:e(ll_method)}}how {bf:e(ll)} was obtained: {bf:exact}, {bf:pseudolikelihood} or {bf:bridge sampling}{p_end}
{synopt:{bf:e(predict)}}{bf:nwergm_p} (program used by {cmd:predict}){p_end}
{synopt:{bf:e(directed)}}{bf:true}/{bf:false}{p_end}
{synopt:{bf:e(proposal)}}Metropolis-Hastings proposal weights ({bf:tnt} or {bf:uniform}), also used by {cmd:nwergm simulate} and {cmd:estat gof}{p_end}
{synopt:{bf:e(estat_cmd)}}{bf:nwergm_estat} (postestimation dispatch){p_end}

{p2col 5 30 34 2: Matrices}{p_end}
{synopt:{bf:e(b)}}coefficient vector{p_end}
{synopt:{bf:e(V)}}variance-covariance matrix{p_end}
{synopt:{bf:e(mcmcsample)}}final simulation's sufficient-statistic draws, samplesize x nparam (method(mcmle) only, not with {opt nomcmcsample}){p_end}
{synopt:{bf:e(obs_stats)}}observed values of the model statistics (method(mple) only){p_end}


{marker provenance}{...}
{title:References}

{pstd}
Hunter, D.R., Handcock, M.S., Butts, C.T., Goodreau, S.M., Morris, M. (2008). ergm: A Package to
Fit, Simulate and Diagnose Exponential-Family Models for Networks. {it:Journal of Statistical Software}, 24(3), 1-29.

{pstd}
Hunter, D.R., Handcock, M.S. (2006). Inference in curved exponential family models for networks.
{it:Journal of Computational and Graphical Statistics}, 15(3), 565-583. (MPLE)

{pstd}
Hunter, D.R. (2007). Curved exponential family models for social networks. {it:Social Networks},
29(2), 216-230. (GWESP/GWDEGREE)

{pstd}
Morris, M., Handcock, M.S., Hunter, D.R. (2008). Specification of Exponential-Family Random
Graph Models: Terms and Computational Aspects. {it:Journal of Statistical Software}, 24(4),
1-24. (TNT proposal)

{pstd}
Wang, J., Atchade, Y.F. (2014). Approximate Bayesian computation for exponential random graph models for large
social networks. {it:Communications in Statistics - Simulation and Computation}, 43(2), 359-377. (triad-focused
proposal, adapted in R's SPDyad)

{pstd}
Hummel, R.M., Hunter, D.R., Handcock, M.S. (2012). Improving Simulation-Based Algorithms for
Fitting ERGMs. {it:Journal of Computational and Graphical Statistics}, 21(4), 920-939. (MCMLE
step length)

{pstd}
Geyer, C.J., Thompson, E.A. (1992). Constrained Monte Carlo Maximum Likelihood for Dependent
Data. {it:Journal of the Royal Statistical Society, Series B}, 54(3), 657-683. (MCMLE)

{pstd}
{cmd:nwergm} was developed from {cmd:ergm} and is distributed under the same licence, the GNU General Public
License, version 3. It is not affiliated with or endorsed by the Statnet project.


{marker plugin}{...}
{title:Compiled plugin and Mata library}

{pstd}
{cmd:net install} installs the compiled plugins (macOS, Linux and Windows) and the compiled Mata library of {cmd:nwergm}.

{pstd}
{bf:Plugin.} If the plugin of your platform is missing, older than the {cmd:.ado} files or does not work on your computer, compile it there with
{cmd:nwinstall, buildplugin(nwergm)}. It fetches the C source, compiles it with the C compiler of your computer (macOS, Linux and Windows) and installs the
plugin. Restart Stata afterwards. {help nwinstall##buildplugin:nwinstall} says which compiler is needed. The C source also comes with
{cmd:net get nwergm, from(https://raw.githubusercontent.com/thomas-u-grund/nwergm/main)}, which copies it into the current directory, and is in the folder
{cmd:native/} of the repository at {browse "https://github.com/thomas-u-grund/nwergm"}.

{pstd}
{bf:Mata library.} If the Mata library of {cmd:nwergm} (lnwergm.mlib) does not load in your Stata, for example with r(3499) because a newer Stata built it,
build it with your own Stata: {cmd:nwinstall, buildmata(nwergm)}. Restart Stata afterwards. The library is compiled against the core library, so if the core
library does not load either, use {cmd:nwinstall, buildmata(all)}. The build clears the data and the Mata objects in memory. See {help nwinstall##buildmata:nwinstall}.


{marker manual}{...}
{title:Manual}

{pstd}
A user manual (PDF in the {cmd:manual} folder of the package source) is archived at Zenodo, {browse "https://doi.org/10.5281/zenodo.23661331":doi:10.5281/zenodo.23661331}, all versions. Please cite it
by that address and report the package version printed by {cmd:nwergm version}.
{p_end}


{marker version}{...}
{marker provenance}{...}
{title:Version}

{p 8 17 2}
{cmd:nwergm version}
{p_end}

{pstd}
{cmd:nwergm version} displays the installed release of {cmd:nwergm}, the version of the {cmd:nwcommands} core, the license and the version of the R package that the results were compared with, and the
native plugin in use. It stores the release in {cmd:r(version)} and {cmd:r(date)}, the core version in {cmd:r(core)}, the license in {cmd:r(license)},
the plugin in {cmd:r(plugin)} and the reference R package in {cmd:r(reference)}. After estimation, the release that produced
the results is in {cmd:e(version)}; quote it when reporting an analysis. {cmd:nwversion} lists the core and all installed model packages.
{p_end}


{title:Author}

{pstd}
Thomas U. Grund, RWTH Aachen University{break}
{browse "https://github.com/thomas-u-grund/nwergm"}


{* try-it-first: begin}{...}
{title:Try it first}

{pstd}
A short exercise in the browser introduces the idea before the command
(about five minutes, no Stata needed). The last step of the exercise runs the same network in Stata:{p_end}
{p 8 10 2}{browse "https://nwcommands.org/play/ergm-ties/":What makes a tie likely?}:
Four pairs are not friends yet. Which tie is most likely to appear next?
Then read {browse "https://nwcommands.org/nwergm/tutorial-1-first-ergm/":nwergm Tutorial 1: A first ERGM}.{p_end}

{* try-it-first: end}{...}

{title:Also see}

	{help nwqap}, {help nwrandom}, {help nwcug}, {help nwintro##limits:feasible network sizes}

{pstd}
For a yes/no outcome on the actors of one network (smoking, adoption, taking a side) rather than for the ties, the separate package {cmd:nwalaam} fits autologistic actor attribute models (ALAAM); see
{help nwalaam}.
{p_end}

{hline}
{pstd}{it:nwergm version 1.18.3, 8 December 2026}{p_end}{* nwversion}
