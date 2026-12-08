{smcl}
{* *! version 1.19.0  08dec2026 author: Thomas Grund}{...}


{title:Title}

{p2colset 9 33 34 2}{...}
{p2col :nwergm structural() {hline 2}}Structural terms of R's ergm package in {helpb nwergm}{p_end}
{p2colreset}{...}


{title:Which syntax do I use?}

{pstd}
Every term can be written in two places: inside {cmd:structural(}{it:termlist}{cmd:)}, in R's style, or as an option of {cmd:nwergm} with the same name. The two forms give the same fit
(coefficients, names and output); use one {cmd:structural()} termlist for the whole model, or the options, or both mixed. A term is given once, in one place: giving it twice, or in both places,
stops with return code 198. The coefficients keep the order in which {cmd:nwergm} builds the model, not the order of the termlist.

{p2colset 5 36 38 2}{...}
{p2col:{it:term}  ({it:network})}{cmd:structural()} form {hline 1} option form{p_end}
{p2line}
{p2col:{cmd:edges}, {cmd:sender}, {cmd:receiver}  (both)}{cmd:edges} {hline 1} {cmd:edges}{p_end}
{p2col:covariate terms  (both)}{cmd:nodematch(a, diff)} {hline 1} {cmd:nodematch(a, diff)}{p_end}
{p2col:{cmd:esp}, {cmd:dsp}  (both)}{cmd:esp(d=1 2)} {hline 1} {cmd:esp(1 2)}{p_end}
{p2col:{cmd:gwesp}, {cmd:gwdsp}, {cmd:gwnsp}  (both)}{cmd:gwesp(decay=.5 fixed)} {hline 1} {cmd:gwesp(.5)}{p_end}
{p2col:}{cmd:gwesp(decay=.5)}, estimated decay {hline 1} {cmd:gwespfree(.5)}{p_end}
{p2col:{cmd:density}, {cmd:meandeg}, {cmd:twopath}  (both)}{cmd:twopath} {hline 1} {cmd:twopath}{p_end}
{p2col:{cmd:isolates}, {cmd:balance}  (both)}{cmd:isolates} {hline 1} {cmd:isolates}{p_end}
{p2col:{cmd:cycle}  (both)}{cmd:cycle(k=3 4 semi)} {hline 1} {cmd:cycle(3 4, semi)}{p_end}
{p2col:{cmd:triangle}  (both)}{cmd:triangle(attr=a diff)} {hline 1} {cmd:triangle}, {cmd:triangle(attr=a diff)}{p_end}
{p2col:{cmd:threetrail}, {cmd:threepath}, {cmd:triadcensus}, {cmd:localtriangle}, {cmd:nsp}  (both)}{cmd:nsp(d=1 2)} {hline 1} {cmd:nsp(d=1 2)}{p_end}
{p2col:{cmd:isolatededges}, {cmd:degree1.5}, {cmd:degcrossprod}, {cmd:degcor}, {cmd:opentriad}  (undirected)}{cmd:opentriad} {hline 1} {cmd:opentriad}{p_end}
{p2col:{cmd:concurrent}, {cmd:concurrentties}  (undirected)}{cmd:concurrent(by=a)} {hline 1} {cmd:concurrent}, {cmd:concurrent(by=a)}{p_end}
{p2col:{cmd:altkstar}, {cmd:tripercent}  (undirected)}{cmd:altkstar(lambda=2 fixed)} {hline 1} same text{p_end}
{p2col:{cmd:degree}, {cmd:degrange}, {cmd:kstar}  (undirected)}{cmd:degree(d=1 2 by=a)} {hline 1} {cmd:degree(1 2)}, {cmd:degree(d=1 2 by=a)}{p_end}
{p2col:{cmd:gwdegree}  (undirected)}{cmd:gwdegree(decay=.5 fixed)} {hline 1} {cmd:gwdegree(.5)}, {cmd:gwdegree(decay=.5 fixed attr=a)}{p_end}
{p2col:{cmd:m2star}, {cmd:odegree1.5}, {cmd:idegree1.5}, {cmd:transitive}, {cmd:intransitive}  (directed)}{cmd:transitive} {hline 1} {cmd:transitive}{p_end}
{p2col:{cmd:nearsimmelian}, {cmd:simmelian}, {cmd:simmelianties}  (directed)}{cmd:simmelian} {hline 1} {cmd:simmelian}{p_end}
{p2col:{cmd:asymmetric}, {cmd:ttriple}, {cmd:ctriple}  (directed)}{cmd:ttriple(attr=a diff)} {hline 1} {cmd:ttriple(attr=a diff)}, {cmd:ctriple}{p_end}
{p2col:{cmd:mutual}  (directed)}{cmd:mutual} {hline 1} {cmd:mutual}{p_end}
{p2col:}{cmd:mutual(same=a diff)}, {cmd:mutual(by=a)} {hline 1} same text{p_end}
{p2col:{cmd:odegree}, {cmd:idegree}, {cmd:odegrange}, {cmd:idegrange}, {cmd:ostar}, {cmd:istar}  (directed)}{cmd:odegree(d=1 2 by=a)} {hline 1} {cmd:odegree(1 2)}, {cmd:odegree(d=1 2 by=a)}{p_end}
{p2col:{cmd:transitiveties}, {cmd:cyclicalties}  (directed)}{cmd:transitiveties(attr=a)} {hline 1} {cmd:transitiveties}, {cmd:transitiveties(attr=a)}{p_end}
{p2col:{cmd:gwodegree}, {cmd:gwidegree}  (directed)}{cmd:gwodegree(decay=.5 fixed)} {hline 1} {cmd:gwodegree(.5)}, {cmd:gwodegree(decay=.5 fixed attr=a)}{p_end}
{p2line}
{p2colreset}{...}

{pstd}
Where the table shows the same text for both forms, the term is written in R's style in both places. The older options {opt degree()}, {opt odegree()}, {opt idegree()}, {opt kstar()},
{opt ostar()}, {opt istar()}, {opt degrange()}, {opt odegrange()}, {opt idegrange()}, {opt gwdegree()}, {opt gwodegree()}, {opt gwidegree()}, {opt mutual}, {opt triangle}, {opt ctriple},
{opt concurrent}, {opt transitiveties} and {opt cyclicalties} keep their meaning; they are read as the term of {cmd:structural()} when their arguments are written with {it:name}{cmd:=}{it:value},
as in
{cmd:degree(d=1 2 by=sex)}. The option {cmd:degree(1 2)} names its coefficients {cmd:degree_1}, {cmd:degree_2}; the term {cmd:structural(degree(d=1 2))} names them {cmd:degree1}, {cmd:degree2}.
Inside {cmd:structural()} a geometrically weighted term follows R: without {cmd:fixed} the decay is estimated, so {cmd:gwesp(decay=.5)} is the option {opt gwespfree(.5)}; {cmd:type=} and {cmd:cutoff=}
set {opt type()} and {opt gwcutoff()}, which hold for the whole model. The covariate terms take the arguments of their option; R's quotes, a leading {cmd:attr=} and {cmd:diff=TRUE} are understood.
{cmd:nwergm simulate} reads both forms in the same way, for the terms that it has.

{pstd}
The bare term {cmd:mutual} is the option {opt mutual} in both places: {cmd:structural(mutual)} and {cmd:mutual} give the same fit, with the same
coefficient order, names and, for a directed model whose
only dyad-dependent term is {cmd:mutual}, the exact log-likelihood. {cmd:mutual(same=a)} and {cmd:mutual(by=a)} are other statistics and stay structural terms.

{pstd}
{bf:The subcommands.} The same rule holds for {cmd:nwergm temporal}, {cmd:nwergm ergmito} and {cmd:nwergm multi} (terms written as options or inside {cmd:structural()}), for the term lists
{opt nterms()} and {opt lterms()} of {cmd:nwergm multi} (inside {cmd:L()}) and for {opt cross()} and {opt change()} of {cmd:nwergm stergm}, where
{cmd:structural()} holds the option terms and a structural term
written as a word goes into {cmd:structural()} (each option term is a word of its own in these lists); {opt form()}, {opt persist()} and {opt diss()} of {cmd:nwergm stergm} read both forms. In
{cmd:nwergm ego}, {cmd:structural()} takes {cmd:edges}, {cmd:concurrent}, {cmd:nodefactor()}, {cmd:nodematch()}, {cmd:nodematchdiff()},
{cmd:nodecov()} and {cmd:absdist()}; the ego fit has no other terms.
{cmd:nwergm valued} has its own terms in {opt terms()} and no {cmd:structural()}. A term inside a list of words is given once per list; a term given twice stops with return code 198.

{title:Syntax}

{p 8 17 2}
{cmd:nwergm} [{it:{help netname}}]{cmd:,} {opt edges} {cmd:structural(}{it:termlist}{cmd:)} [{it:other options}]

{p 8 17 2}
{cmd:nwergm simulate} {it:#nodes}{cmd:,} {opt edges} {cmd:structural(}{it:termlist}{cmd:)} {opt theta()} [{it:other options}]

{pstd}
{it:termlist} is a list of terms written like R's ergm terms, separated by blanks: {it:term} or {it:term}{cmd:(}{it:arguments}{cmd:)}.
Arguments have R's names and defaults ({it:name}{cmd:=}{it:value}); values are numbers, variable names, network names, or lists of numbers separated by blanks
(R's {cmd:c(1,2,3)} is written {cmd:d=1 2 3}), and R's logical arguments are written as bare words ({cmd:diff}, {cmd:fixed}, {cmd:semi}, {cmd:homophily}) or {it:name}{cmd:=TRUE}.
The first argument may be given without its name, as in R. Example:

{phang2}{cmd:. nwclear}{p_end}
{phang2}{cmd:. clear}{p_end}
{phang2}{cmd:. set seed 1}{p_end}
{phang2}{cmd:. nwrandom 40, prob(0.15) name(mynet) undirected}{p_end}
{phang2}{cmd:. set obs 40}{p_end}
{phang2}{cmd:. generate sex = 1 + mod(_n, 2)}{p_end}
{phang2}{cmd:. nwergm mynet, edges structural(twopath triangle(attr=sex diff) cycle(k=3 4) altkstar(lambda=0.8 fixed)) seed(1)}{p_end}

{pstd}
A node attribute is a numeric variable in the current data set (one row per node, in the node order of the network). The coefficients are named after R's coefficient names with
{cmd:_} instead of {cmd:.}, e.g. {cmd:triangle_sex_1}, {cmd:cycle3}, {cmd:odeg1_sex_2}, {cmd:threetrail_RRR}.
Terms that depend on more than a dyad's own covariates make the model dyad-dependent, so {cmd:method(mcmle)} is the default for them; all of these terms use the native plugin.
{cmd:density} and {cmd:meandeg} are collinear with {opt edges}; {opt edges} may be left out when one of them is used instead.


{title:Terms}

{pstd}
Undirected networks only: {cmd:isolatededges}, {cmd:degree1.5}, {cmd:degcrossprod}, {cmd:degcor}, {cmd:concurrentties}[{cmd:(by=}{it:attr}{cmd:)}], {cmd:concurrent}[{cmd:(by=}{it:attr}{cmd:)}],
{cmd:altkstar(lambda=}{it:#}{cmd: fixed)} (without {cmd:fixed}: the curved term, see Remarks), {cmd:tripercent}[{cmd:(attr=}{it:attr}[{cmd: diff}]{cmd:)}], {cmd:opentriad},
{cmd:degree(d=}{it:numlist}[{cmd: by=}{it:attr}][{cmd: homophily}]{cmd:)},
{cmd:degrange(from=}{it:numlist}[{cmd: to=}{it:numlist}][{cmd: by=}{it:attr}][{cmd: homophily}]{cmd:)}, {cmd:kstar(k=}{it:numlist}[{cmd: attr=}{it:attr}]{cmd:)}.

{pstd}
Directed networks only: {cmd:m2star}, {cmd:odegree1.5}, {cmd:idegree1.5}, {cmd:asymmetric}[{cmd:(attr=}{it:attr}[{cmd: diff}]{cmd:)}], {cmd:mutual}[{cmd:(same=}{it:attr}[{cmd: diff}]{cmd:)}],
{cmd:mutual(by=}{it:attr}{cmd:)},
{cmd:transitive}, {cmd:intransitive}, {cmd:ttriple}[{cmd:(attr=}{it:attr}[{cmd: diff}]{cmd:)}], {cmd:ctriple}[{cmd:(attr=}{it:attr}[{cmd: diff}]{cmd:)}], {cmd:nearsimmelian}, {cmd:simmelian},
{cmd:simmelianties},
{cmd:odegree(d=}{it:numlist}[{cmd: by=}{it:attr}][{cmd: homophily}]{cmd:)}, {cmd:idegree(...)}, {cmd:odegrange(...)}, {cmd:idegrange(...)}, {cmd:ostar(k=}{it:numlist}[{cmd: attr=}{it:attr}]{cmd:)},
{cmd:istar(...)}.

{pstd}
Both kinds of network: {cmd:density}, {cmd:meandeg}, {cmd:twopath}, {cmd:isolates}, {cmd:cycle(k=}{it:numlist}[{cmd: semi}]{cmd:)} (semicycles for directed networks),
{cmd:triangle}[{cmd:(attr=}{it:attr}[{cmd: diff}]{cmd:)}],
{cmd:threetrail}[{cmd:(keep=}{it:numlist}{cmd:)}] (four types RRR RRL LRR LRL for directed networks; {cmd:threepath} is a synonym, as in R), {cmd:balance} (balanced triads: of type 102 or 300 in a
directed network, with an odd number of
ties in an undirected one), {cmd:triadcensus}[{cmd:(levels=}{it:numlist or labels}{cmd:)}],
{cmd:localtriangle(x=}{it:netname}{cmd:)} (a binary network with the same nodes), {cmd:nsp(d=}{it:numlist}[{cmd: type=}{it:OTP|ITP|OSP|ISP|RTP}]{cmd:)}.


{pstd}
Terms by attribute class. {cmd:transitiveties(attr=}{it:attr}{cmd:)} and {cmd:cyclicalties(attr=}{it:attr}{cmd:)} (directed networks) count the ties with a transitive
(cyclical) two-path of which all three nodes have the same value of {it:attr} (with {cmd:levels=}{it:values}, the nodes whose value is not listed form one class); without {cmd:attr=} they are the
options
{opt transitiveties} and {opt cyclicalties}, which may also be written inside {cmd:structural()}.
{cmd:gwdegree(decay=}{it:#}{cmd: fixed attr=}{it:attr}{cmd:)} (undirected networks), {cmd:gwodegree(...)} and {cmd:gwidegree(...)} (directed networks) give one
geometrically weighted degree statistic for each class of {it:attr}, summed over the nodes of the class; the coefficients are named {cmd:gwdeg}{it:decay}{cmd:_}{it:attr}{cmd:_}{it:level}
(the {cmd:gwodeg} and {cmd:gwideg} prefixes for out- and in-degrees). Without {cmd:attr=} they are the options {opt gwdegree()}, {opt gwodegree()} and {opt gwidegree()} of {help nwergm}, which
may also be written inside {cmd:structural()}.
Terms that give one statistic for each class of an attribute ({cmd:mutual(by=)}, {cmd:mutual(same= diff)}, {cmd:triangle(attr= diff)}, {cmd:ttriple(attr= diff)}, {cmd:ctriple(attr= diff)},
{cmd:asymmetric(attr= diff)}, {cmd:gwdegree(attr=)}) take {cmd:levels=}{it:values} to keep the classes with these values, or {cmd:keep=}{it:positions} to keep classes by their position in the sorted
values.

{title:Remarks}

{pstd}
Statistics, maximum pseudolikelihood estimates and maximum likelihood estimates are checked against R's ergm 4.12.0
(for {cmd:opentriad}, against the development version 4.13.0-8255 of 10 November 2026).
Two points where the result is not simply R's: (1) {cmd:degcor} and {cmd:degcrossprod} are scaled by quantities of the observed network, as in R,
and are therefore not available in {cmd:nwergm simulate}. (2) {cmd:altkstar} without {cmd:fixed} is R's default, the curved form with an estimated {cmd:lambda}: it is estimated by {cmd:method(mple)}
with starting values given by {cmd:init(}{it:edges weight lambda}{cmd:)}, as R needs them
to fit this term, and has the coefficients {cmd:altkstar} and {cmd:altkstar_lambda}; {cmd:altkstar(lambda=}{it:#} {cmd:fixed)} is the fixed form.

{pstd}
The terms that are options of {cmd:nwergm} itself ({opt gwesp()}, {opt gwdsp()}, {opt esp()}, {opt nodematch()}, {opt nodecov()}, {opt edgecov()} and the other options listed in {helpb nwergm})
can be given inside
{cmd:structural()} as well (see the table at the top): {cmd:nwergm mynet, structural(edges gwesp(decay=.5 fixed) twopath)} is {cmd:nwergm mynet, edges gwesp(.5) twopath}.

{pstd}
{cmd:structural()} needs the native plugin that ships with the package; there is no slower fallback. The {cmd:levels=} argument of the attribute terms is not available (all levels of the attribute are
used).


{title:Compiled plugin, manual and version}

{pstd}
See {help nwergm##plugin:compiled plugin and Mata library}, {help nwergm##manual:manual} and {help nwergm##version:version} in {help nwergm}.


{title:Also see}

{psee}
{helpb nwergm}, {helpb nwergm_estat}

{hline}
{pstd}{it:nwergm version 1.19.0, 8 December 2026}{p_end}{* nwversion}
