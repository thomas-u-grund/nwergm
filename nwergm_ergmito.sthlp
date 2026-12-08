{smcl}
{* *! version 1.19.0  08dec2026 author: Thomas Grund}{...}
{vieweralsosee "nwergm" "help nwergm"}{...}
{vieweralsosee "nwergm temporal" "help nwergm_temporal"}{...}

{title:Title}

{p2colset 9 27 28 2}{...}
{p2col :nwergm ergmito {hline 2}}Exact ERGM likelihood for a sample of small networks (R: ergmito){p_end}
{p2colreset}{...}

{title:Syntax}

{p 8 16 2}
{cmd:nwergm ergmito} {it:netlist} {cmd:,} {it:terms} [{opt level(#)} {opt maxit(#)} {opt nolog}]

{pstd}{it:netlist} is two or more networks (or one) with the same direction and, unless {cmd:@} is used in the options, the same number of nodes.
{it:terms} are the model terms and options of {helpb nwergm}, for example {cmd:edges mutual}. The options {cmd:method()}, {cmd:mcmcburnin()}, {cmd:mcmcinterval()}, {cmd:mcmcsamplesize()},
{cmd:offset()}, {cmd:init()} and {cmd:constraints()} are not allowed.
A {cmd:@} in a covariate option stands for the position of the network in the list.

{pstd}The terms may be written as options or inside {opt structural()} (one syntax, see {helpb nwergm_structural}); a term is given once.{p_end}

{title:Description}

{pstd}
The likelihood of a sample of small networks is evaluated exactly: the statistics of all graphs of the same size are enumerated (at most 22 dyads, for example 7 undirected or 4 directed nodes), and
the log-likelihood is
{it:sum_i theta*s(y_i) - log sum_y exp(theta*s(y))}, maximised by Newton's method. Standard errors come from the inverse of the exact information matrix. Any term of {cmd:nwergm} that does not need
the sampler can be used, including dyad-dependent terms; no MCMC is involved.

{title:Stored results}

{pstd}{cmd:e(b)}, {cmd:e(V)}, {cmd:e(ll)} (log-likelihood), {cmd:e(T)} (networks), {cmd:e(converged)}, {cmd:e(iterations)}.

{title:Example}

{phang2}{cmd:. nwergm ergmito net1 net2 net3 net4, edges mutual}{p_end}

{hline}
{pstd}{it:nwergm version 1.19.0, 8 December 2026}{p_end}{* nwversion}
