{smcl}
{* *! version 1.22.3  20dec2026 nwergm_fit.sthlp}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{viewerjumpto "Missing" "nwergm_fit##missing"}{...}
{viewerjumpto "Fit" "nwergm_fit##fit"}{...}
{viewerjumpto "predict" "nwergm_fit##predict"}{...}


{title:Title}

{pstd}
{bf:nwergm} - missing data, fit statistics and prediction


{marker missing}{...}
{title:Missing data}

{pstd}
{bf:Missing dyads.} A tie that is missing (a missing value in the network's edge matrix; off the diagonal) is not
treated as a non-tie. As in R's {cmd:ergm}, {cmd:nwergm} detects missing dyads automatically and
{p_end}
{phang2}- drops them from the (pseudo)likelihood: the number of informative dyads {cmd:e(N)} excludes them, and for a dyad-independent
model the pseudolikelihood estimate is the maximum likelihood estimate;{p_end}
{phang2}- for a dyad-dependent model fitted by MCMLE, draws a second, constrained sample in which only the missing dyads are free
and every observed dyad is held fixed (Handcock and Gile 2010); the estimating equations compare the two samples and the
information matrix is the difference of their covariances. The missing dyads of the starting network are imputed at random with the
observed density, as R does;{p_end}
{phang2}- reports the number of missing dyads in {cmd:e(nmissing)}. Statistics of the observed network ({cmd:e(ties)}) count observed ties only.{p_end}

{pstd}
A missing dyad that a constraint on dyads holds fixed ({opt blockdiag()}, {opt freedyads()}, {opt constraints(fixedas())} and the like) is left out. Missing dyads cannot be
combined with a constraint that fixes the number of ties or the degrees ({opt fixdensity}, {opt constraints(edges)}, {opt constraints(degrees)} and the like).

{pstd}
{bf:Missing covariates.} As in R, a nodal attribute with a missing value in a term ({opt nodecov()}, {opt nodematch()}, {opt nodefactor()} ...)
and a dyadic covariate ({opt edgecov()}, {opt hamming()}) with missing dyads are refused with an error (rc 416): R's {cmd:ergm} does not support
them. Drop or impute the missing values first. For two-mode terms only the attribute of the term's own mode is checked.


{marker fit}{...}
{title:Fit statistics}

{pstd}
After every fit {cmd:nwergm} stores the log-likelihood as R's {cmd:logLik()}: exact for a dyad-independent model (the
pseudolikelihood is the likelihood), the pseudolikelihood after {opt method(mple)} of a dyad-dependent model, and for an MCMLE fit the
likelihood of a model with dyad-dependent terms is evaluated by bridge sampling from the dyad-independent submodel (R: {cmd:ergm.bridge.dindstart.llk}); {cmd:e(ll_se)} is the
Monte Carlo standard error (it allows for the autocorrelation of the draws, also of a slowly mixing chain). A model without dyad-dependent terms, and a directed model whose only dyad-dependent
term is {opt mutual} (the two arcs of a pair have four joint states and pairs are independent), also gets the exact value after {opt method(mcmle)}; the option {opt mcll} asks for the bridge-sampling
value instead. The null model is the model with all coefficients zero ({it:N} x ln(1/2)).

{p2colset 5 24 26 2}{...}
{p2col:{cmd:e(ll)}, {cmd:e(ll_0)}}log-likelihood and null log-likelihood{p_end}
{p2col:{cmd:e(df_m)}, {cmd:e(rank)}}number of estimated coefficients (offsets excluded){p_end}
{p2col:{cmd:e(df_resid)}}{it:N} - df_m{p_end}
{p2col:{cmd:e(deviance)}, {cmd:e(deviance_0)}}residual and null deviance, -2 ll{p_end}
{p2col:{cmd:e(aic)}, {cmd:e(bic)}}AIC and BIC, BIC with {it:N} = number of informative dyads{p_end}
{p2col:{cmd:e(ll_se)}}Monte Carlo standard error of {cmd:e(ll)} (0 when exact){p_end}
{p2col:{cmd:e(ll_method)}}{cmd:exact}, {cmd:pseudolikelihood} or {cmd:bridge sampling}{p_end}
{p2col:{cmd:e(exactll)}}1 when the log-likelihood of an MCMLE fit, or of an {opt exactll} fit, was evaluated exactly{p_end}
{p2col:{cmd:e(mple_exists)}}posted unless {cmd:mplecheck(off)}: 0 when the maximum pseudolikelihood estimate does not exist (separation), otherwise 1; see {help nwergm_estimation}{p_end}
{p2col:{cmd:e(mle_exists)}}0 when the maximum likelihood estimate of an MCMLE fit does not exist (an observed statistic at the boundary of the simulated statistics), otherwise 1; {cmd:e(converged)} is
then 0{p_end}
{p2colreset}{...}

{pstd}
{cmd:estat ic} displays them (and returns them in the matrix {cmd:r(S)}) and {cmd:lrtest} works between nested fits (same network and the same {it:N}). For a model fitted by MCMLE the log-likelihood
is
evaluated by bridge sampling, also when the model has a curved (free-decay) term; {cmd:e(ll_se)} is its Monte Carlo standard error. The option {opt nologlik}
skips the bridge sampling, and the results above are then not stored.


{marker predict}{...}
{title:predict}

{pstd}
{cmd:predict,} {opt mat:rix(name)} [{opt pr}|{opt xb}] and {cmd:predict,} {opt fr:ame(name)} [{opt pr}|{opt xb}] give the conditional
probability ({opt pr}, the default) or the conditional log-odds ({opt xb}) of each informative dyad given the rest of the observed
network (R: {cmd:predict.ergm}). The frame holds one row per dyad ({it:tail}, {it:head}, {it:p}); the matrix is {it:n} x {it:n} with missing dyads
set to missing. The prediction is available for the most recent {cmd:nwergm} fit only, and not for a model with a curved (free-decay) term.


{title:References}

{phang}Handcock, M. S. and Gile, K. J. 2010. Modeling social networks from sampled data. {it:Annals of Applied Statistics} 4: 5-25.{p_end}


{title:Compiled plugin, manual and version}

{pstd}
See {help nwergm##plugin:compiled plugin and Mata library}, {help nwergm##manual:manual} and {help nwergm##version:version} in {help nwergm}.


{title:Also see}

{pstd}
{help nwergm}

{hline}
{pstd}{it:nwergm version 1.22.3, 20 December 2026}{p_end}{* nwversion}
