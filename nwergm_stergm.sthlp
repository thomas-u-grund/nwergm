{smcl}
{* *! version 1.19.0  08dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm temporal" "help nwergm_temporal"}{...}
{vieweralsosee "nwergm estimation" "help nwergm_estimation"}{...}


{title:Title}

{p2colset 9 29 30 2}{...}
{p2col :nwergm stergm {hline 2}}Separable temporal ERGM (formation and persistence models) for a sequence of networks, conditional maximum likelihood{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 17 2}
{cmd:nwergm stergm} {it:net1 net2 ... netT}{cmd:,} [{opt form(terms)}] [{opt persist(terms)}] [{opt diss(terms)}] [{opt cross(terms)}] [{opt change(terms)}] [{it:options}]

{synoptset 24 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt form(terms)}}terms of the formation model{p_end}
{synopt:{opt pers:ist(terms)}}terms of the persistence model{p_end}
{synopt:{opt diss(terms)}}terms of the persistence model with the signs of their coefficients reversed (dissolution){p_end}
{synopt:{opt cross(terms)}}terms evaluated on the network at {it:t} (R: {cmd:Cross()}); estimated jointly with all other terms{p_end}
{synopt:{opt change(terms)}}terms evaluated on the network of the dyads that differ between {it:t}-1 and {it:t} (R: {cmd:Change()}); estimated jointly{p_end}
{synopt:{opt level(#)}}confidence level; default 95{p_end}
{synopt:{opt seed(#)}}random-number seed of the Monte Carlo fit{p_end}
{synopt:{opt nolog}}suppress the progress lines{p_end}
{synopt:{it:fit options}}{opt method()}, {opt mcmcsamplesize()}, {opt mcmcinterval()}, {opt mcmcburnin()}, {opt mcmleiterations()} and the other options of the fit of {help nwergm}{p_end}
{synoptline}
{p 4 6 2}
At least one of {opt form()}, {opt persist()}, {opt diss()}, {opt cross()} and {opt change()} is required. {it:terms} are the terms of {help nwergm}, for example
{cmd:form(edges mutual nodematch(group) gwesp(0.5))}. {cmd:edges} is not added by the command: write it in the term lists.


{pstd}The lists {opt form()}, {opt persist()}, {opt diss()}, {opt cross()} and {opt change()} take the terms as options of {cmd:nwergm} or inside {cmd:structural()}, as
in {helpb nwergm_structural}; in {opt cross()} and {opt change()} a structural term such as {cmd:twopath} may be written as a word.{p_end}

{title:Description}

{pstd}
{cmd:nwergm stergm} fits the separable temporal ERGM (STERGM) of Krivitsky and Handcock (2014) to a series of networks of the same nodes by conditional
maximum likelihood, as {cmd:tergm()} of the R package {it:tergm} does with {cmd:estimate = "CMLE"}. Each pair of consecutive networks is a transition. The
network at {it:t}-1 is given, and the model describes the network at {it:t} through two ERGMs:

{p2colset 9 22 23 2}{...}
{p2col:formation}an ERGM for the formation network, the union of the networks at {it:t}-1 and {it:t}. Only dyads without a tie at {it:t}-1 can change.
Written {cmd:Form()} in R.{p_end}
{p2col:persistence}an ERGM for the persistence network, the intersection of the two networks. Only dyads with a tie at {it:t}-1 can change. A positive
coefficient means that ties persist more often. Written {cmd:Persist()} in R.{p_end}
{p2colreset}{...}

{pstd}
The terms of {opt diss()} are evaluated like those of {opt persist()}; only the signs of their coefficients are reversed, so that a positive coefficient means
more dissolution ({cmd:Diss()} in R). The two models have no common parameters, so they are fitted one after the other and the results are put together:
the coefficient vector has the equations {cmd:Form}, {cmd:Persist} and {cmd:Diss}, and the covariance matrix has one block for each model. The likelihood
is the product over all transitions, so the transitions are pooled and the coefficients are the same in every transition.

{pstd}
A model without dyad-dependent terms (edges, nodal and dyadic covariates, degrees of freedom of the dyads) is fitted by logistic regression of the dyads that
can change, which is the exact conditional maximum likelihood estimate; the coefficients and standard errors equal those of {cmd:tergm()} to the printed digits.
A model with dyad-dependent terms ({cmd:mutual}, {cmd:triangle}, {cmd:gwesp()}, {cmd:structural()} terms, and so on) is fitted by Monte Carlo maximum
likelihood in which the dyads that cannot change are held fixed; the coefficients and standard errors then equal those of R to the Monte Carlo error. Choose
{opt method(mple)} for the pseudolikelihood of such a model.

{pstd}
{opt cross()} and {opt change()} add terms that couple formation and persistence: {opt cross()} terms are statistics of the network at {it:t} itself (the
cross-section, {cmd:Cross()} in R), {opt change()} terms are statistics of the network that has a tie where the networks at {it:t}-1 and {it:t} differ ({cmd:Change()}
in R). Their statistics depend on the formation and the persistence dyads together, so with {opt cross()} or {opt change()} all coefficients, those of
{opt form()}, {opt persist()} and {opt diss()} too, are estimated in one model for the network at {it:t} given the network at {it:t}-1, in which every dyad can change; the
covariance matrix is then not block diagonal. Write the terms so that the model is identified: {cmd:cross(edges)} next to {cmd:form(edges)} and
{cmd:persist(edges)}, for example, repeats the information of the two: the coefficient of a model without dyad-dependent terms is reported as omitted (R: {cmd:NA}), and a Monte Carlo fit prints a
note, as R warns of the linear dependence. The same holds for {cmd:change(edges)} next to {cmd:form(edges)} and {cmd:persist(edges)}, and for the other terms that add up over the ties
({cmd:nodecov()}, {cmd:nodematch()}, {cmd:edgecov()}, ...). The equations of the coefficient vector are {cmd:Form}, {cmd:Persist},
{cmd:Diss}, {cmd:Cross} and {cmd:Change}. A model whose terms are dyad-independent is fitted by logistic regression (the exact conditional maximum likelihood, equal to
{cmd:tergm()} to the printed digits, including the log-likelihood in {cmd:e(ll)}); a model with dyad-dependent terms ({cmd:cross(triangle)}, {cmd:change(mutual)}, ...) by Monte
Carlo maximum likelihood over the networks at {it:t}. Dyadic covariates ({cmd:edgecov()}, {cmd:dyadcov()}, {cmd:hamming()}) may be used in all term lists, also those of {opt cross()} (the covariate
applies to the network at {it:t}) and {opt change()}
(it applies to the network of the changed dyads), with {cmd:@} for the position of the network as in the other lists. Terms that are written in the {opt structural()} option of {help nwergm}
({cmd:twopath}, {cmd:transitive}, {cmd:cycle()}, ...) go into the term lists as {cmd:structural(}{it:terms}{cmd:)}, for example {cmd:cross(structural(twopath))}; the option {opt structural()} itself
is not allowed.

{pstd}
The networks must have the same nodes in the same order, the same direction, no missing dyads, and be one-mode. Nodal covariates are variables of the data in
memory (one row per node). A network that serves as a dyadic covariate is named in {opt edgecov()} inside the term lists; a {cmd:@} in its name stands
for the position of the network at {it:t} in the list, so that {cmd:edgecov(trade@)} uses {cmd:trade2} for the transition from the first to the second network. A name without
{cmd:@} is the same covariate in every transition. After the fit, {cmd:nwergm} without arguments shows the results again; {cmd:estat} and {cmd:predict} are not
available.


{title:Stored results}

{pstd}
{cmd:nwergm stergm} stores in {cmd:e()}:

{synoptset 22 tabbed}{...}
{p2col 5 22 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of dyads that can change in both models{p_end}
{synopt:{cmd:e(N_form)}, {cmd:e(N_persist)}}number of dyads of the formation and the persistence model{p_end}
{synopt:{cmd:e(T)}}number of transitions{p_end}
{synopt:{cmd:e(level)}}confidence level{p_end}
{synopt:{cmd:e(nodes)}}number of nodes{p_end}
{synopt:{cmd:e(converged)}}1 if all fits converged{p_end}
{synopt:{cmd:e(ll)}}sum of the log-likelihoods of the two models, when both are available{p_end}
{p2col 5 22 26 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:nwergm}{p_end}
{synopt:{cmd:e(estimate)}}{cmd:Stergm}{p_end}
{synopt:{cmd:e(method)}}{cmd:mple} if both models were fitted by logistic regression or pseudolikelihood, else {cmd:mcmle}{p_end}
{synopt:{cmd:e(method_form)}, {cmd:e(method_persist)}}method of each model{p_end}
{synopt:{cmd:e(depvar)}}the networks{p_end}
{p2col 5 22 26 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficients{p_end}
{synopt:{cmd:e(V)}}covariance matrix (block diagonal){p_end}
{p2colreset}{...}


{title:Examples}

{pstd}Five random networks of 30 actors (in a real study: the observed networks of one group at five points in time) and a person variable{p_end}
{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. forvalues t = 1/5 {c -(}}{p_end}
{phang2}{cmd:.     nwrandom 30, prob(.10) name(y`t')}{p_end}
{phang2}{cmd:. {c )-}}{p_end}
{phang2}{cmd:. generate group = ceil(_n / 10)}{p_end}

{pstd}Formation and dissolution, edges only{p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges) diss(edges) nolog}{p_end}

{pstd}Homophily in formation and persistence, a covariate in formation{p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges nodematch(group)) persist(edges nodematch(group)) nolog}{p_end}

{pstd}A statistic of the network at {it:t}: homophily acting in formation and persistence alike (R: {cmd:Cross(~nodematch("group"))}){p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges) persist(edges) cross(nodematch(group)) nolog}{p_end}

{pstd}A statistic of the change network (R: {cmd:Change(~nodematch("group"))}){p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges) persist(edges) change(nodematch(group)) nolog}{p_end}

{pstd}A dyadic covariate network {cmd:dist} acting on the network at {it:t} (R: {cmd:Cross(~edgecov(dist))}) and the Hamming distance to the first network in the change network{p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges) persist(edges) cross(edgecov(dist)) change(hamming(y1)) nolog}{p_end}

{pstd}A dyad-dependent term of the network at {it:t} (Monte Carlo fit){p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges) persist(edges) cross(triangle) seed(1) nolog}{p_end}

{pstd}A dyad-dependent term in the formation model (Monte Carlo fit){p_end}
{phang2}{cmd:. nwergm stergm y1 y2 y3 y4 y5, form(edges triangle) persist(edges) seed(1) nolog}{p_end}


{title:References}

{phang}
Krivitsky, P. N. and M. S. Handcock. 2014. A separable model for dynamic networks. {it:Journal of the Royal Statistical Society, Series B} 76(1): 29-46.{p_end}
{phang}
Krivitsky, P. N. and M. S. Handcock. 2023. tergm: Fit, simulate and diagnose models for network evolution based on exponential-family random graph models. R package.{p_end}


{title:Also see}

{psee}{help nwergm}, {help nwergm_temporal}, {help nwergm_estimation}{p_end}

{hline}
{pstd}{it:nwergm version 1.19.0, 8 December 2026}{p_end}{* nwversion}
