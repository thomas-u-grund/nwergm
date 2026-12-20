# Changelog

All notable changes to nwergm are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the
project uses [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [1.22.3] - 2026-12-20

### Changed
- Rebuilt for nwcommands 3.60.0 (the core Mata library changed); requires core 3.60.0 or later. No change of results or syntax.

## [1.22.2] - 2026-12-14

**Summary.** Missing dyads together with sample-space constraints (two crashes fixed), faster fits with degree bounds, known issues in the manual rewritten. No change to the plugin or the Mata library.

### Results that change
- With degree bounds (`constraints(bd())`), `method(mcmle)` without `init()` now starts from a contrastive-divergence fit instead of zeros. Estimates of such fits differ within their Monte Carlo error from those of 1.22.1.

### Changed
- Fits with degree bounds are about two to three times faster.
- Missing dyads can be combined with `blockdiag()` and `freedyads()`. A missing dyad that a constraint on dyads holds fixed is left out of the missing-data sampling.

### Fixed
- Missing dyads with `constraints(bd())` stopped with a Mata conformability error.
- Missing dyads with a constraint that fixes the number of ties or the degrees stopped with a Mata error; they now stop with a message.

## [1.22.1] - 2026-12-13

**Summary.** Help files only; no change to the commands, the plugin or the Mata library.

### Changed
- `help nwergm` and `help nwergm structural` show every term as a plain option (`nwergm mynet, edges gwesp(.5)`). The `structural()` term list is a legacy form that is still accepted for old do-files.

## [1.22.0] - 2026-12-12

**Summary.** A term can be given more than once, each time with its own variables and suboptions, as in R's ergm (`nodematch(gender, diff) nodematch(office)`, `gwesp(.3 .8)`). No change to the plugin or the Mata library. The manual describes version 1.22.

### Added
- **A term can be given more than once, each time with its own variables and suboptions, as in R's ergm.** `nodematch(gender, diff) nodematch(office)`, `nodefactor(office, levels(1)) nodefactor(practice, levels(2))`,
  `nodecov(age) nodecov(seniority)`, `gwesp(.3) gwesp(.8)` (the geometrically weighted terms with a fixed decay now also take several decays in one option, `gwesp(.3 .8)`) and the other covariate, list and
  decay terms work as options and inside `structural()`; the coefficient names are those of the single call, in the order given, and the estimates equal R's (ergm 4.12.0). The same term, variable and suboptions twice, or a repeat that
  would give a coefficient name twice, stops with a message. The curved terms, flags, `hamweight()`, `type()`, `gwcutoff()`, the two-mode terms with sub-arguments and `sociality()`/`attrcov()` stay once-only. Calls that give each term once are unchanged
  (coefficients, covariance matrix and log-likelihood are bit-identical). Test `test_nwergm_repeat`; no change to the plugin or the Mata library.

### Changed
- An option given twice that cannot be repeated still stops with the message that says to give it once; `nodecov(a) nodecov(b)`, `edgecov(a) edgecov(b)` and `nodefactor(x, levels(1)) nodefactor(y)` are now valid.

## [1.21.1] - 2026-12-10

**Summary.** Patch release: a clearer message when the compiled plugin is missing or cannot be loaded. No change to estimates, syntax or the manual.

### Changed
- **The messages about an unusable plugin say why and how to fix it.** When the plugin file of the platform is missing, or exists but cannot be loaded (for example built against a newer C library than the computer has), the warning before a run on the slower Mata sampler, and the errors for models that need the plugin (constraints, `estimate(bayes)`, operator terms), now quote the system's own load error and say to compile the plugin on this computer with `nwinstall, buildplugin(nwergm)` (needs a C compiler: gcc and make on Linux), with a pointer to https://nwcommands.org/nwergm/install/. Before, an unloadable file was reported as "the model is outside the capacity of the plugin". New helper file `_nwergm_pluginhint.ado`.
- **The Linux plugin loads on Ubuntu 22.04.** It is now built on Ubuntu 22.04 and runs on systems with glibc 2.14 or newer. Before, the file could be built against a newer glibc and fail to load on Ubuntu 22.04 and similar systems.

## [1.21.0] - 2026-12-09

**Summary.** `nwergm multi` takes two-mode layers (the four bipartite layer terms of ergm.multi), which completes the 15 terms of ergm.multi; two structural terms for two-mode networks with two kinds of affiliations; typed-swap constraints for two-mode networks. The manual describes version 1.21.

### Added
- **`nwergm multi ..., layers`: two-mode layers (R ergm.multi `b1dspL`, `b2dspL`, `gwb1dspL`, `gwb2dspL`).** The layers of a multilayer network may be two-mode networks with the same two modes;
  `lterms(L(edges, ls(lc)) b1dspL(0 1 2, ls(la ; lb)) gwb2dspL(0.5, ls(la ; lb)))` counts the pairs of nodes of the first (second) mode by their shared partners in the other mode, on the logical layers
  of the two ties. `L()` and `CMBL()` take the terms of an ordinary network on two-mode layers. Statistics, pseudolikelihood fits and a Monte Carlo fit equal ergm.multi 0.3.0; the change statistics run in the native sampler.
  The one-mode layer terms (`dspL`, `espL`, `nspL`, `twostarL`) stop with an error on two-mode layers, and the two-mode terms on one-mode layers. The decay of the gw forms is fixed.
- **Two-mode networks with two kinds of affiliations (not in R).** Two structural terms for an undirected two-mode network: `structural(tpstarcov(x=net attr=var))`, the sum over the actors of the covariate-network values of
  the pairs of their partners, and `structural(tpcoloc(attr=var))`, the pairs of actors that share an affiliation (`var` = -1) and have partners with the same key (`var` > 0; with the club as key, the pairs that share an agency
  and a club). They run in the native plugin; the statistics equal brute-force counts and, for a covariate between agencies and clubs, R's `b1twostar` (ergm 4.12.0). `constraints(degrees + bd(...))` and
  `constraints(b1degrees + b2degrees + bd(...))` on a two-mode network draw with a typed swap (two actors exchange one affiliation of the same `bd` group; every node keeps its degree, the bounds hold); on a toy space that
  was enumerated, the chain and the Monte Carlo fit agree with the exact distribution and the exact maximum likelihood estimate. `estimate(cd)` runs in the plugin for models with these terms.

### Changed
- `constraints(degrees + bd(...))` on a one-mode network keeps the bounds of `bd` as a rejection check of the tetrad proposal (before, `degrees` implied `bd` and `bd` was dropped); a network that satisfies the bounds gives the same sample space.
- Under a dyad-dependent constraint `method(mcmle)` and `method(cd)` no longer compute the discarded pseudolikelihood fit (faster on large networks); the values that `init()` or `offset()` fix are kept.
- Coverage: all 15 terms of ergm.multi are implemented (4 added), 161 of the 171 documented terms of ergm 4.12.0 and the packages built on it (all 139 ergm terms, two in part; 15 of 15 ergm.multi, 2 of 2 ergm.count, 5 of 15 tergm). The manual is rebuilt for the series 1.21.

## [1.20.0] - 2026-12-08

**Summary.** Plain options are the way to write a model: every term works as an option in `nwergm` and in its subcommands, and the dialogs take any term. Bare `structural(mutual)` now equals the option `mutual`.

### Results that change (read before you re-run old analyses)
- `structural(mutual)` is now the option `mutual` (the bare term only): same coefficient order, names and, for a directed model whose only dyad-dependent term is `mutual`, the exact log-likelihood.
  Before, it was the structural term: the `mutual` coefficient came after the option terms, the log-likelihood was a bridge-sampling estimate, and Monte Carlo numbers differed slightly. With
  `method(mple)` only the order of the coefficients can differ. `mutual(same=)` and `mutual(by=)` are other statistics and are unchanged.

### Added
- Every term is an option in the subcommands too, as in `nwergm`: `nwergm temporal`, `ergmito` and `multi` take `twopath`, `cycle(3 4)`, `gwesp(.5)` ... as options; the words of `nterms()` and `lterms()` (inside `L()`)
  of `multi` and of `form()`, `persist()`, `diss()`, `cross()`, `change()` of `stergm` take them as words (`cross(twopath)`). `structural(termlist)` is accepted in all of them as the older equivalent form; a term given twice stops
  with r(198). `nwergm ergmito` evaluates only the terms its exact enumeration supports; `nwergm ego` has its own terms (`edges`, `concurrent`, `nodefactor()`, `nodematch()`, `nodematchdiff()`, `nodecov()`, `absdist()`),
  also accepted inside `structural()`; `nwergm valued` has its own `terms()`.
- Help `nwergm_structural` shows one table of terms and their option form; the subcommand help files and the manual say that the terms are options.
- Dialogs: the field "Further terms (R ergm syntax)" (Operators tab of the nwergm dialog, Simulate tab of the nwergm simulate dialog) adds any term typed in R's syntax as plain options; the tick boxes for structural terms (twopath, cycle, kstar, degree with by=, ...) are removed, those terms are typed in this field.

## [1.19.0] - 2026-12-08

**Summary.** One syntax for the whole model: `structural()` takes the terms that were options, and every structural term is also an option. Existing calls give the same results.

### Added
- One syntax for the whole model. Every term can be written in either of two places and gives the same fit (same coefficients, coefficient names and output):
  - `structural(termlist)` also takes the terms that were options only: `edges`, `sender`, `receiver`, `transitiveties`, `cyclicalties`, the covariate terms (`nodematch()`, `nodematchdiff()`,
    `nodecov()`, `nodeicov()`, `nodeocov()`, `nodefactor()`, `nodeifactor()`, `nodeofactor()`, `nodemix()`, `mm()`, `absdist()` (R's `absdiff`), `absdiffcat()`, `diff()`, `smalldiff()`,
    `sociality()`, `attrcov()`, `edgecov()`, `dyadcov()`, `hamming()`, `hamweight()`, `nodecovrange()`, `nodefactordistinct()` and their relatives), `esp()`, `dsp()`, and the geometrically weighted terms
    `gwesp()`, `gwdsp()`, `gwnsp()`, `gwdegree()`, `gwodegree()`, `gwidegree()`. As in R, such a term without `fixed` has an estimated decay: `structural(gwesp(decay=.5 fixed))` is `gwesp(.5)`,
    `structural(gwesp(decay=.5))` is `gwespfree(.5)`; `type=` and `cutoff=` set `type()` and `gwcutoff()`. A whole model can be written as one termlist, `structural(edges nodematch(sex) gwesp(decay=.5 fixed) twopath)`.
  - Every structural term can be given as an option of the same name, with the same arguments: `twopath`, `isolates`, `density`, `meandeg`, `balance`, `cycle(3 4, semi)`, `opentriad`, `isolatededges`,
    `degcrossprod`, `degcor`, `degree1.5`, `odegree1.5`, `idegree1.5`, `concurrentties`, `altkstar(lambda=2 fixed)`, `tripercent`, `m2star`, `transitive`, `intransitive`, `nearsimmelian`, `simmelian`,
    `simmelianties`, `asymmetric`, `ttriple`, `threetrail`, `threepath`, `triadcensus`, `localtriangle(x=)`, `nsp(d=)`. The options that exist already with another argument style (`degree()`,
    `odegree()`, `idegree()`, `kstar()`, `ostar()`, `istar()`, `degrange()`, `odegrange()`, `idegrange()`, `gwdegree()`, `gwodegree()`, `gwidegree()`, `mutual`, `triangle`, `ctriple`, `concurrent`,
    `transitiveties`, `cyclicalties`) keep their meaning and are read as the structural term when their arguments are written in R's style with `name=value`, for example `degree(d=1 2 by=sex)`,
    `triangle(attr=sex diff)`, `mutual(same=sex)`.
  - Both forms can be mixed in one call. A term given twice, or in both places, stops with r(198). `nwergm simulate` reads both forms for the terms it has.
  - Help `nwergm_structural` starts with a table "Which syntax do I use?" that shows every term in both forms; the manual and the website have the same table.
- Before, a term of the options inside `structural()` stopped with a message saying it is an option (`structural(gwesp(.5))`, `structural(twopath nodematch(office))`, `structural(transitiveties)`,
  `structural(gwdegree(.5))`); these calls now run. No call that worked before changes its result.

## [1.18.3] - 2026-12-08

### Fixed
- Help files: source lines longer than 200 characters are broken (the help Viewer cuts text from about column 245, so options tables and paragraphs ran together); the text is unchanged. No change to the code.

## [1.18.2] - 2026-12-08

### Changed

- Rebuilt for nwcommands 3.52.0; requires core 3.52.0 or later.

### Fixed

- Simulating from given coefficients (`coef()`) stopped with r(509) when the calling do-file had set `version 15` or older. It now runs under any version.

## [1.18.1] - 2026-12-07

### Fixed
- The package file lists all source files of the plugin. Before, `net install` did not deliver `ergm_layersp.h` and `ergm_valued.h`, so building the plugin on your own computer from the installed files failed. No results change.

## [1.18.0] - 2026-12-06

This release adds model families and options of the R packages around ergm: valued (count) ERGMs with a fast native sampler, separable temporal ERGMs (STERGM), samples of networks and multilayer networks (ergm.multi), exact-likelihood ERGMs for small networks (ergmito), a pooled temporal ERGM (btergm), egocentric simulation at another population size, `san()`, `godfather()`, `targetstats()`, `hamweight()`, R's `MCMLE.metric`, parallel MCMC chains and dialogs for all new commands.

### Results that change

None. For a given seed every fit that ran under 1.17.1 gives the same estimates, standard errors and log-likelihood as before (checked on 14 fits of binary models before and after; the serial valued-ERGM fits of the new `nwergm valued` command are identical to the first version of the command for fixed seeds). The new log-likelihood after MCMLE with a curved term is output that was missing before, not a changed number.


### Added
- **`nwergm valued`: the remaining valued terms of ergm 4.12.0, more operators and the Bernoulli reference.** New terms `nodemain`, `match`, `nodeifactor`, `nodeofactor`, `absdiffcat`, `attrcov(var matname)`, `mm`, `nodemix` (one-mode networks, with `levels()`), `sociality(nodes())`, `nodesqrtcovar`, `nodeisqrtcovar`, `nodeosqrtcovar` and `transitiveties(t)` (directed; native change statistic in `native/ergm_valued.h`), and the operators `S()`, `Symmetrize()`, `Label()`, `I()`, `Passthrough()`, `For()` and `Curve()`/`Parametrize()`; `reference(bernoulli)`. S() and Symmetrize() take the terms that are sums over the dyads (native: weight matrices and a symmetrization rule in the plugin; the Linux and Windows plugins have to be rebuilt from `native/`). 166 statistics, names included, equal R's `summary()`; fits agree with R ergm 4.12.0 and ergm.count within Monte Carlo error. Not available because R does not support them for valued networks: `cyclicalties` (R stops with an error) and `transitiveties` for undirected networks (R's value depends on the order of the nodes). See `help nwergm_valued`.
- **`nwergm valued`: missing ties, offsets, two-mode networks and undirected `transitiveweights` / `cyclicalweights`.** Missing ties are not observed: the fit uses the observed-data constraint of R's `ergm` (a second sample in which only the missing dyads vary replaces the statistics of the data, and the information matrix is the difference of the two covariance matrices); `e(nmissing)` holds their number. `offset(name value ...)` holds coefficients fixed (R `offset()` with `offset.coef=`). Two-mode networks are modelled on the dyads between the modes (native: the leaf terms count only those dyads, the sampler draws only those dyads) with the terms `b1cov`, `b2cov`, `b1factor`, `b2factor`, `nodemix`, `sociality`, `b1sociality`, `b2sociality` and `B(b1degree b2degree b1star b2star)`; `simulate() saving()` creates two-mode networks. The two weights terms accept undirected networks (sum over the pairs of nodes, as in R; native change statistic in `native/ergm_valued.h`; the Linux and Windows plugins have to be rebuilt from `native/`). 100 statistics (undirected weights terms, two-mode terms, names included) equal R's `summary()`; six fits (missing ties directed and undirected, an offset, two-mode with and without missing ties and an offset, undirected `transitiveweights`) agree with R ergm 4.12.0 and ergm.count within Monte Carlo error. `gof` and `simulate()` work in each case. See `help nwergm_valued`.
- **`nwergm stergm`: `edgecov()`, `dyadcov()`, `hamming()` and `structural()` terms in `cross()` and `change()`; collinear term sets.** The dyadic covariates of the term lists are stacked into one covariate network and read by the logical layers of the joint model (the plugin reads dense covariates of a derived network with the stride of the full network); `cross(edgecov(m))` applies the covariate to the network at t, `change(edgecov(m))` to the change network, as in R tergm. `structural(twopath)` and the like go into the term lists. A term that adds up over the ties (`edges`, `nodecov()`, `edgecov()`, ...) in `cross()` or `change()` together with `form()` and `persist()` is a linear combination of them: a dyad-independent model reports the coefficient as omitted (R: `NA`), a Monte Carlo fit prints a note (R warns). Coefficients, standard errors and log-likelihoods equal tergm 4.2.2 to five digits for the dyad-independent models and agree within Monte Carlo error for the others.
- **`nwergm valued`: faster fits and `parallel(#)`.** The covariance terms (`nodecovar`, `nodeicovar`, `nodeocovar`) now change their statistic in constant time per proposal instead of time proportional to the number of nodes; `transitiveweights` and `cyclicalweights` read the network by rows only (a transposed copy), resolve the choice of `twopath`, `combine` and `affect` at compile time, skip the two-paths whose value does not change and, with `combine(max)`, count the two-paths that attain the maximum, so that the maximum is recomputed only when its last holder falls; log-factorials of the tie values come from a table and the registers are not recomputed when the model has no operator terms. For a fixed seed the estimates and standard errors of a serial fit are exactly those of the earlier version. `parallel(#)` runs the sampling of a fit, `simulate()` and `gof` in # forked processes (macOS and Linux) as for the binary models.
- **Dialogs** for `nwergm temporal`, `ergmito`, `stergm`, `multi` and `valued`, and fields for `mcmlemetric()`, `mcmledampening`, `parallel()`, `targetstats()`, `san()`, `godfather()` and `hamweight()` in the main dialog; the simulate dialogs also have `name()`, `output()` and `replace`.
- **`nwergm stergm ..., cross(terms) change(terms)`: R tergm's `Cross()` and `Change()` terms.** `cross()` terms are statistics of the network at t, `change()` terms statistics of the network of the dyads that differ between t-1 and t. They couple formation and persistence, so all coefficients (`form()`, `persist()`, `diss()`, `cross()`, `change()`) are estimated together in the conditional model of the network at t given the network at t-1 (every dyad can change). The two layers (network at t, network at t-1; the latter fixed) are held as a two-layer network, and each term list is evaluated on a logical layer (union, intersection, current, exclusive or) through the existing operator contexts of the plugin, with `freedyads()` restricting the sampler to the current layer; the pseudolikelihood design of operator models with `freedyads()` is now built by the plugin and the fixed dyads dropped. Dyad-independent models equal `tergm()`'s coefficients, standard errors and log-likelihood to the printed digits; models with `mutual` and `triangle` agree within Monte Carlo error. See `help nwergm_stergm`.
- **`nwergm valued`: native evaluator and sampler, operator terms, continuous references, constraints, simulation and goodness of fit.** The statistics and the Metropolis sampler of valued fits now run in the native plugin (new plugin modes 40 and 41, header `native/ergm_valued.h`; the Linux and Windows plugins have to be rebuilt from `native/` before a release), so that networks of 36 nodes fit in seconds and networks of 100 nodes and more are possible; the statistics and the estimates equal the Mata version's. New terms: `B(terms, nonzero|sum)` (binary terms on the network of non-zero ties: `edges`, `mutual`, `triangle`, `ttriple`, `ctriple`, `twopath`, `istar`, `ostar`, `kstar`, `degree`, `idegree`, `odegree`, `isolates`, `concurrent`, and the dyad-independent covariate terms), the operators `Sum(terms, label, w)`, `Exp()`, `Log()`, `Prod()` (also nested) and `cdf`. New reference measures `stdnormal` and `unif # #` for real-valued ties. Constraints `fixallbut(net)`, `fixed(net)` and `blockdiag(var)`. `simulate(#) saving(name)` and `coef()` simulate from a fitted or given model, `gof gofsims(#)` compares the observed network with simulated networks for the model statistics and the cdf. The statistics of 85 operator-term variants (names included) equal R's `summary()`; six fits (a 36-node network, binary terms of the nonzero network, an operator term, StdNormal, Unif(0,3) and blockdiag) agree with R ergm 4.12.0 and ergm.count 4.1.3 within Monte Carlo error; `gof` matches R's observed values and simulated means. See `help nwergm_valued`.
- **`nwergm multi ..., layers`: shared partners and two-stars across layers (R ergm.multi `twostarL`, `espL`, `dspL`, `nspL`, `gwespL`, `gwdspL`, `gwnspL`).** `lterms(espL(0 1 2, lbase(lc) ls(la ; lb) type(OTP)) twostarL(ls(la ; lb) type(out)))` counts the dyads of a base layer by the number of two-paths made of a tie of one path layer and a tie of another (types OTP, ITP, OSP, ISP, undirected; `inorder`; logical layers anywhere; the d-variants `despL` etc. as aliases). The change statistics are native (a term family that reads three derived layer networks and keeps them in step with every toggle); the numbers of shared partners are recomputed for the affected dyads only. Statistics (46 calls, directed and undirected), pseudolikelihood fits (coefficients, standard errors, log-likelihood) and Monte Carlo fits equal R ergm.multi 0.3.0. Not available: bipartite layers (`b1dspL`, `b2dspL`, `gwb1dspL`, `gwb2dspL`), free decay (`fixed=FALSE`), type RTP, `inorder` with OSP/ISP (R returns invalid counts there).
- **`parallel(#)`: MCMC chains in parallel processes (R `parallel=`).** The native sampler forks # children (macOS, Linux), each with its own burn-in and random-number stream and a share of the draws; the draws come back through shared memory. Estimates agree with the single-chain fit within Monte Carlo error. Ignored on Windows.
- **`mcmlemetric()`, `mcmledampening`, `mcmledampminess()`, `mcmledamplevel()`: R's `MCMLE.metric` (logtaylor, Median.Likelihood, EF.Likelihood, naive) and `MCMLE.dampening`.** The step of each MCMLE iteration maximises the chosen approximate log-likelihood with a port of R's trust-region optimiser; on a common sample the steps equal R's to 1e-4, and fits on the Florentine marriage network agree with R's (Median.Likelihood: -1.6232 / 0.2459 in both). Not available with curved terms.
- **`nwergm stergm`: separable temporal ERGM (STERGM) by conditional maximum likelihood (R `tergm()` with `estimate="CMLE"`).** `nwergm stergm y1 y2 ... yT, form(edges mutual gwesp(0.5)) persist(edges) diss(edges)` fits the formation model (the union of the networks at t-1 and t, only dyads without a tie at t-1 vary) and the persistence model (the intersection, only dyads with a tie at t-1 vary) pooled over all transitions; `diss()` is `persist()` with reversed signs. Dyad-independent models are exact logistic regressions and equal `tergm()`'s coefficients and standard errors to the printed digits; dyad-dependent terms are fitted by Monte Carlo maximum likelihood with the unchanged dyads held fixed and agree with R within Monte Carlo error. See `help nwergm_stergm`.
- **`nwergm valued`: ERGMs for networks with valued (count) ties (R ergm with `response=` and ergm.count).** `nwergm valued net, terms(sum nonzero mutual) reference(poisson)` with the reference measures Poisson, geometric, `binomial #` and `discunif # #`; terms `sum`, `nonzero`, `atleast`, `atmost`, `greaterthan`, `smallerthan`, `equalto`, `ininterval`, `cmp`, `cmb`, `nodecov`, `nodeicov`, `nodeocov`, `absdiff`, `diff`, `nodematch`, `nodefactor`, `edgecov`, `sender`, `receiver`, `mutual(form)`, `nodecovar`, `nodeicovar`, `nodeocovar` (`center`, `sqrt`), `transitiveweights` and `cyclicalweights`. A Metropolis sampler on the tie values and Monte Carlo maximum likelihood in Mata; `summary` gives the observed statistics. The statistics of 64 term variants equal R's `summary()` exactly; the coefficients and standard errors of six test fits (12 nodes, all four reference measures) agree with R ergm 4.12.0 within Monte Carlo error. See `help nwergm_valued`.
- **`nwergm multi ..., layers lterms()`: multilayer networks (R ergm.multi `Layer()`, `L()`, `mutualL()`, `CMBL()`).** The layers are stacked, and a logical layer (`la & !lb`, `la | lb`, ...) is a derived network that follows the layers through every toggle (new native operator context, plugin code 5; the Linux and Windows plugins have to be rebuilt from `native/` before a release). `L(terms, ls(...))` evaluates any term of nwergm on a logical layer, `mutualL(ls(a ; b))` counts cross-layer reciprocity and `CMBL()` models the dependence among layers. Pseudolikelihood coefficients, standard errors and log-likelihoods equal R's to five digits (directed and undirected); MCMLE fits are within Monte Carlo error. The cross-layer shared-partner and two-star terms (`twostarL`, `espL`, `dspL`, `nspL` and variants, bipartite `b1dspL` ...) are not available. See `help nwergm_multi`.
- **`nwergm multi`: ERGM for a sample of networks (R ergm.multi `Networks()` and `N()`).** `nwergm multi g1 g2 g3, edges nodematch(x)` fits one model to several networks (different sizes allowed) with the statistics summed over the networks; `nterms(...) lm(varlist) subset(cond)` is R's `N(formula, lm=, subset=)` with network-level covariates (coefficients `N(1)~edges`, `N(z)~edges`, ...). `edgecov(c@)` takes one dyadic covariate network per position. Pseudolikelihood coefficients, standard errors and log-likelihoods equal R's to five digits (undirected and directed samples); MCMLE fits are within Monte Carlo error. `bynet` gives one set of coefficients per network (R `ByNetDStats()`). See `help nwergm_multi`. Operators now accept the `blockdiag` mask for this command internally; no existing call changes.
- **`nwergm ergmito`: exact likelihood of a sample of small networks (R ergmito).** All graphs of the size are enumerated (up to 22 dyads); the maximum likelihood estimate and the exact standard errors equal a direct R computation (20 directed 4-node networks, edges + mutual).
- **`nwergm ego ..., simpopsize() simname() simnsim()`: simulation at another population size (R `simulate()` of an ergm.ego fit with `popsize=`).** The network of the new size is built from the egos, annealed to the scaled statistics, and simulated with the network size adjustment. Mesa example: 420 mean ties over 5 networks of 410 nodes (R: 424.8, scaled target 406).
- **`godfather()`: statistics after a list of tie changes (R `ergm.godfather()`).** `nwergm y, edges triangle godfather(ch)` with a matrix of time, tail, head gives the statistics after each time in `e(godfather)`.
- **`san()`: simulated annealing to target statistics (R `san()`).** `nwergm y, edges mutual nodematch(g) san(ynew) targetstats(150 14 40)` creates the network `ynew` whose statistics are close to the targets (151 14 40 in the test). Runs in the native plugin (new annealing branch of the burn-in loop).
- **Terms by attribute class in `structural()`** (R ergm): `transitiveties(attr=)` and `cyclicalties(attr=)`; `gwdegree(decay= fixed attr=)`, `gwodegree(...)` and `gwidegree(...)`; `levels=` and `keep=` for the terms that give one statistic per class (`mutual(by=)`, `mutual(same= diff)`, `triangle`, `ttriple`, `ctriple`, `asymmetric` with `attr= diff`, and the new gwdegree terms). Observed statistics equal R's exactly and the native change statistics equal the differences of the statistic on every dyad. The native plugin has two new term families (codes 1041 to 1045); the Linux and Windows plugins have to be rebuilt from `native/` before a release.
- **`hamweight()`: weighted Hamming distance (R `hamming(x, cov=, attrname=)`).** `nwergm y, edges hamming(x) hamweight(w)`. Coefficients and standard errors equal R's (MPLE, test network).
- **`targetstats()`: fit to given statistics (R `ergm(..., target.stats=)`).** `nwergm y, edges gwesp(0.5) targetstats(148.72 208.789)` finds the coefficients for which the expected statistics equal the targets. The coefficients equal R's to the Monte Carlo error (-4.171 and 1.453 against -4.173 and 1.451 for the test network).
- **`nwergm temporal`: temporal ERGM for a sequence of networks (R `btergm`).** `nwergm temporal y1 y2 ... yT, edges mutual ... memory(stability) delrecip bootstrap(500)` fits one model to all time steps by pooled pseudolikelihood, with lagged networks as dyadic covariates (`memory()`: autoregression, stability, innovation, loss; `memlag()`; `delrecip`) and a bootstrap over the time steps for standard errors and percentile intervals. A `@` in a variable or network name stands for the number of the time step. Coefficients equal `btergm()`'s to six digits. See `help nwergm_temporal`.
- **Log-likelihood after MCMLE with a curved (free-decay) term.** `e(ll)`, `e(aic)`, `e(bic)`, `estat ic` and `lrtest` now work for fits with `gwespfree()` and the other curved terms; the likelihood is evaluated by bridge sampling like for other MCMLE fits (equal to R's `logLik()` within Monte Carlo error). `nologlik` still skips it.

### Fixed

- Fits with `freedyads()` or `blockdiag()` no longer try the automatic exact log-likelihood (it ignored the dyad restriction and stopped with an error for a model with `mutual`); the log-likelihood is evaluated by bridge sampling.

## [1.17.1] - 2026-12-01

A bug fix and the help files. No result of a model that ran before changes.

### Fixed

- Constraints that fix dyads (`blockdiag`, `fixallbut`, and others, also in `obsconstraints()`) work with the
  `structural()` terms and with `triangle` on a directed network. These fits stopped with r(198) and a message that the
  plugin was missing. The pseudolikelihood estimates agree with R's `ergm` 4.12.0 on the test networks, and the Monte
  Carlo estimates are close to R's. Test `cscripts/test_nwergm_constrterms.do`.
- The examples in the help files run on their own: each help file's examples work from top to bottom in a new session,
  loading or creating the data they use.
- `nwergm_bayes`: a free decay is written `gwespfree(#)`; `gwesp(#, free)`, as the help showed it, is not accepted.
- The help files end with the same sections in the same order: stored results, references, how to compile the plugin and
  rebuild the Mata library, manual, version, author and see also. Shorter help files point to the main one.

## [1.17.0] - 2026-11-30

### Nothing that you name is overwritten without replace (some do-files stop)

- `nwergm simulate` (from a model and from a fit) with `generate()` stops with r(483) when one of the networks exists,
  before it simulates anything, and with r(110) when the frame of `output(stats)` exists. Add `replace` to overwrite, as
  a loop or a do-file that runs twice with the same names now has to. The draws under the default names are
  overwritten as before.
- New options `name()` (the same as `generate()`) and `replace`.

### Fixed

- `nwergm simulate` from a fit could delete another network: with only `sim_1` in memory, a single draw `sim` deleted
  `sim_1`, because the name of the draw was taken for an abbreviation.

## [1.16.1] - 2026-11-24

### Results that change (read before you re-run old analyses)

- `nwergm simulate ..., generate(NAME)` called again with a name whose networks already exist (a do-file run twice, a loop, a repeated call in one session) gave wrong networks in versions 1.15.2 and 1.16.0: the first draw was right, and every later draw was simulated as a directed network, so that an undirected model gave about half as many edges and asymmetric matrices. Version 1.16.1 replaces the draws correctly. If you used a repeated `generate()` name with 1.15.2 or 1.16.0, run those simulations again. Model fits, `output(stats)` and a first call with new names were not affected.

### Fixed

- The look-up of an existing draw name that `nwergm simulate` makes before it replaces the draw changed the local macro `directed` of the command; it now runs in a program of its own (`_nwergm_simexists`) and leaves the command's settings alone.
- New test `cscripts/test_nwergm_simreplace.do`: repeated `generate()` names for undirected and directed models, one draw and several draws, fewer draws in the second call.

## [1.16.0] - 2026-11-23

- New option `output(stats)` for `nwergm simulate` from given coefficients (R: `output = "stats"`, as `nwergm simulate` after a fit already has): the statistics of the draws are stored in a new frame named by `generate()`, one row per draw and one variable per model term, and no networks are created. 1000 draws of a 30-node model take 1.7 s instead of 17 s, and the time per draw no longer depends on the number of draws. A frame has no size limit, where a Stata matrix stops at 800 rows in Stata/BE. Test `cscripts/test_nwergm_simstats.do`.

Tested on macOS with Stata 17 BE with nwcommands 3.36.0: the simulate tests (`test_nwergm_simulate`, `_simnames`, `_simrepro`, `_simkeep`, `_simnative`, `_simstats`) and `test_nwergm_helptext`. Ado-only release; no results change.

## [1.15.2] - 2026-11-23

- `nwergm simulate` with a large `nsim()` is about twice as fast at `nsim(1000)`: a draw that does not exist yet is no longer passed to `nwdrop`, which took longer than the draw itself once many networks were stored (30 nodes, `edges mutual`, burn-in 0: 30 ms to 17 ms per draw at `nsim(1000)`, 9 ms to 8 ms at `nsim(100)`). The remaining growth with `nsim()` is the cost of storing each new network.

Tested on macOS with Stata 17 BE with nwcommands 3.36.0: the simulate tests (`test_nwergm_simulate`, `_simnames`, `_simrepro`, `_simkeep`, `_simnative`). Ado-only release.

## [1.15.1] - 2026-11-22

### Changed
- Rebuilt for nwcommands 3.36.0; requires core 3.36.0 or later. No other change.

## [1.15.0] - 2026-11-22

### Fixed
- **Repeated fits in one Stata session no longer slow down on large networks.** The graph of the previous fit and its backup copy were both kept alive during the next fit and slowed down every Mata statement that touches a class object (about 0.5 to 1 s per fit at 1,000 nodes). A plain graph is now kept as its tie list during the next fit and dropped. Test `test_nwergm_fitrepeat`.

### Changed
- **MPLE fits are faster on large networks (the setup about 15% faster); estimates unchanged.** The design matrix of the pseudolikelihood (one row per dyad) is reduced to its distinct rows with their counts faster when all change statistics are small integers (edges, mutual, nodematch, triangles, shared-partner counts, integer covariates), and the log-likelihood, AIC and BIC are evaluated on the compressed rows. On a directed network of 1,000 actors (`edges mutual nodematch`) the fit takes about 0.9 s instead of 1.1 s. Coefficients and covariance matrix are bit-identical to 1.14.0 in a check of 34 models; the log-likelihood agrees to 1e-9.

Native code: unchanged. Mata library `lib/lnwergm.mlib`: rebuilt (new function `ergm_mple_compress_int()`); the core library it is compiled against (nwcommands 3.35.1) is unchanged.

Tested on macOS with Stata 17 BE with nwcommands 3.35.1: 83 test files (every cscript that mentions the pseudolikelihood, including `test_nwergm_fitrepeat`, `_mple`, `_mpleflag`, `_est`, `_ll`, `_exactll`, `_libcheck`, `_helptext`, `_ado`, `_simnative`, `_simulate`, `_gof`, `_estat`, `_mcmle`, `_diopts`, `_plots` and `xt_errors_state`; 0 errors), a 34-model comparison with 1.14.0 (coefficients and covariance matrices bit-identical, log-likelihood within 4e-9), and a fresh install. Windows (Stata 19 MP) and Linux (Ubuntu 22.04, StataNow 19.5 MP): the full suite of 97 files each, with no error and no failed assertion; eight repeated pseudolikelihood fits on a 1,000-node network stay flat, and coefficients and covariance matrices are identical to 1.14.0

## [1.14.0] - 2026-11-22

### Changed
- **`nwergm simulate` runs on the native plugin for every term set the plugin supports** (it ran on the Mata sampler, except for `structural()` terms), about 45 to 200 times faster (for example 20 networks of 100 nodes with `edges gwesp(.5)` and burn-in 200,000: minutes instead of a few seconds). The random stream differs, so networks simulated with a given `seed()` differ from those of earlier versions; the distribution is the same. Models the plugin does not support stay on the Mata sampler. New option `nonative` gives the Mata sampler (and, for a given seed, exactly the networks of earlier versions).

Native code and Mata library: unchanged (ado-only release; the plugin and `lib/lnwergm.mlib` are those of 1.13.0).

Tested on macOS with Stata 17 BE with nwcommands 3.35.0 (key tests, the exact-enumeration chi-square for the native and the Mata sampler, and a comparison with R ergm 4.12.0 at long burn-in: |z| <= 1.8 for all statistics); on Linux (Ubuntu 22.04, StataNow 19.5 MP): nine tests, a 30-node `gwesp` simulation 10.0 s -> 0.10 s; on Windows 11 with StataNow 19.5 MP: eleven test files, a 30-node `gwesp` simulation 13.1 s -> 1.7 s. Stata 18: not run.

## [1.13.0] - 2026-11-22

### Changed
- **A pseudolikelihood estimate that does not exist is no longer reported as a converged fit.** When the existence check of `mplecheck(on)` finds that the maximum pseudolikelihood estimate does not exist (the ties are separated by a statistic, for example a covariate that perfectly predicts the ties, or `triangle` on a network without triangles), a `method(mple)` fit now stores `e(converged)` = 0 and prints a warning that the estimates are not reliable (R's `ergm` shows `-Inf`/`Inf` coefficients; the huge finite values of the `glm()` iterate are unchanged). `mpletype(penalized)` and `mplecheck(off)` are not flagged (with `mplecheck(off)` the existence is unknown and `e(mple_exists)` is not posted). Fits whose pseudolikelihood exists, and MCMLE fits whose observed statistics are inside the simulated ones, print exactly what they printed before; they now also store `e(converged)` = 1 after `method(mple)` (it was missing).

### Added
- `e(mple_exists)`: 0 when the existence check found that the maximum pseudolikelihood estimate does not exist, otherwise 1; not posted with `mplecheck(off)`. After `method(mcmle)` it describes the starting value only.
- `e(mle_exists)` after `method(mcmle)`: 0 when an observed statistic lies at the boundary of the final simulated statistics (no draw below it, or none above it: R's "at their smallest/greatest attainable values", coefficient -Inf/+Inf, for example `triangle` on a network without triangles), otherwise 1. The fit then stores `e(converged)` = 0, prints a warning that the maximum likelihood estimate does not exist and does not print "MCMLE converged". The warning that the MCMLE convergence test failed is printed independently of it whenever the test failed. Not checked for curved terms, missing dyads, constraints and ego data.
- Test `cscripts/test_nwergm_mpleflag.do` (separated dyad-independent and dyad-dependent models, both methods, the sparse and the dense design, `mplecheck(off)`, `mpletype(penalized)`, ordinary fits).

### Help
- `nwergm.sthlp`, `nwergm_fit.sthlp` and `nwergm_estimation.sthlp` describe `e(converged)`, `e(mple_exists)` and `e(mle_exists)` and the warnings.

Native code and Mata library: unchanged (ado-only release; the plugin is the one of 1.10.0, `lib/lnwergm.mlib` and `unw_ergm.do` are those of 1.12.0). The manual is left at its version.

Tested on macOS with Stata 17 BE with nwcommands 3.34.0 (key files `test_nwergm_mpleflag`, `_mple`, `_mcmle`, `_exactll`, `_est`, `_ll`, plus `_estat`, `_libcheck`, `_helptext`, `_diopts`, `_ado`, `_plots`, `xt_errors_state` and a fresh install), and on Windows 11 with StataNow 19.5 MP and nwcommands 3.34.0: all 95 test files on the preceding head (0 errors), and on the final head the six key files `test_nwergm_mpleflag`, `_mple`, `_mcmle`, `_exactll`, `_est` and `_ll` plus hand checks. Linux and Stata 18 on the Mac: not run. Ado-only release.

## [1.12.0] - 2026-11-21

### Changed
- **The log-likelihood, AIC and BIC of an `method(mcmle)` fit of a model without dyad-dependent terms, and of a directed model whose only dyad-dependent term is `mutual`, are now exact** (R's `logLik()` of ergm is exact for a dyad-independent model). Until 1.11.1 they were Monte Carlo values (bridge sampling), which scatter from seed to seed. **The printed values change**: for the Lazega reciprocity model of the article (`edges mutual nodematch(officen practicen) nodeofactor(statusn) nodeifactor(statusn)`, seed 12345) the log-likelihood is -1970.51 (was -1971.79), AIC 3953.0 (was 3955.6), BIC 3992.1 (was 3994.7); `estimates stats` and `lrtest` follow (the likelihood-ratio test of that model against the model with `gwesp(.5)`: chi2 32.38, was 34.94). The output says that the value is exact, `e(ll_se)` is 0, `e(ll_method)` is `exact` and the new `e(exactll)` is 1. The value is evaluated at the estimate of the fit (for `mutual` from the four joint states of the two arcs of each pair; pairs are independent). Coefficients, standard errors and every other part of the output are unchanged. Fits with `method(mple)` of dyad-independent models were exact before and are unchanged.
- **`e(ll_se)`, the Monte Carlo standard error of a bridge-sampling log-likelihood, was too small** for chains with long memory (reciprocity models): the autoregressive spectral estimate (order at most 10 log10 n, as in R's `spectrum0.ar`) does not see slow drifts and returned about the variance of independent draws. The variance of each bridge is now the larger of that estimate and the batch-means estimate; for the Lazega reciprocity model with `gwesp(.5)` the standard error is .35 (was .11), in agreement with the spread of the log-likelihood over 30 seeds (.31 to .36). The log-likelihood itself is unchanged; other values change slightly (flomarriage `gwesp(.5)`: .0031 to .00315).

### Added
- Option `mcll` for `method(mcmle)`: evaluate the log-likelihood by bridge sampling also for a model that has an exact value (reproduces the values of earlier versions). Not with `method(mple)`, `exactll` or `nologlik` (r(198)).
- Option `exactll`: the exact log-likelihood also after `method(mple)` of a model with `mutual` (otherwise the pseudolikelihood); error r(198) for other dyad-dependent terms, for `mutual` with missing dyads or constraints, and together with `nologlik` or `mcll`.
- Test `cscripts/test_nwergm_exactll.do` (full enumeration of all graphs on 4 nodes, directed and undirected, pair-by-pair sum for the 71 lawyers of Lazega, errors, `mcll`). The dialogs have `mcll` and `exactll`.

Native code: unchanged (the plugin is the one of 1.10.0). The Mata library `lib/lnwergm.mlib` is rebuilt with Stata 17. The manual is left at its version.

## [1.11.1] - 2026-11-20

### Changed
- A curved fit with an estimated decay that stops with r(498) because a simulated network has a count above `gwcutoff()` now says what happened (the decay or weight moved to values at which the simulated networks degenerate; R stops in the same way for many seeds) and what to try. Fits that succeed are unchanged.
- The dialog test `dlg/cmd_assembly_test.py` also checks the command that the estat dialog builds for the plot options of `estat gof` (`plot`, `panels`), `estat mcmcdiag` and `estat posterior` (`plot()`, `name()`, `pars()`, `saving()` or `gsaving()`, `export()`).

Tested on macOS with Stata 17 BE, on Linux (Ubuntu 22.04) and on Windows 11 (both StataNow 19.5 MP) against nwcommands 3.30.0: `test_nwergm_cutoffhint`, `test_nwergm_plots` and the dialog assembly test, and the ado test. Stata 18 on the Mac: not run.

## [1.11.0] - 2026-11-20

### Added
- `estat gof, plot` draws one panel for every statistic of `gof()`, as `plot(gof())` of R's ergm does: model statistics, degree, in-degree and out-degree, the degrees of both modes of a two-mode network, edgewise and dyadwise shared partners, triad census and minimum geodesic distance. Two-mode networks (for which 1.10.0 drew nothing) always get these panels. On a one-mode network the picture of 1.10.0 (a degree panel and a geodesic-distance panel) is kept for the default call and for `gof()` made of `model`, `degree`, `idegree`, `odegree` and `distance`, so that existing scripts draw the same pictures; the per-statistic panels appear there for `gof()` terms that picture never showed (`espartners`, `dspartners`, `triadcensus` outside the default set) and with the new option `panels`. The panels are those named in `gof()`; the model-statistics panel only when `model` is named or `gof()` is not given. The default title is `Goodness of fit, N simulated draws` (fits a 3.6 inch wide graph). Empty categories at the end of a distribution are not drawn in the new panels; `maxdeg()` also caps the shared-partner axes.
- `saving()`, `export()` and graph options for `estat gof, plot` (also after `nwergm ego`, where graph options are not accepted) and for `estat mcmcdiag, plot` (also after a Bayesian fit); for `estat posterior, plot()` the options are `gsaving()` (because `saving()` is the file of the draws), `export()` and graph options. The graph options go to `graph combine`; the default titles are as before, `title()` replaces them and `title("")` removes them. Without `plot` they are an error (r(198)). `name()` accepts a trailing `, replace`. The dialogs of `estat` have the entries.
- Test `cscripts/test_nwergm_plots.do`, with `cscripts/nwergm_plots_defaults.do`: with the environment variable `NWERGM_PLOT_REF` (a directory made by that do-file with 1.10.0) it checks that the pictures of the default calls, including the call of the Stata Journal article, are byte-identical in the exported PNG files.

### Changed
- The plots use the shared graph helper of the core (`_nw_gfinish`); **this release needs nwcommands 3.29.0 or later** for plots. With an older core, `estat gof, plot`, `estat mcmcdiag, plot` and `estat posterior, plot()` stop with a message and r(199); everything else works with the older core.
- The error for options not allowed with `estat gof` after `nwergm ego` is printed correctly when the option contains a quotation mark (it ended in r(133) before).

### Fixed
- `estat gof, plot` after `nwergm ego` ended with r(3499); it draws the degree distribution of the egos against the simulated draws.

Tested on macOS with Stata 17 BE (the plot test and the ado test, against core 3.29.0); on Linux and on Windows with StataNow 19.5 MP (the plot tests and the package tests of this version). Stata 18 on the Mac was not run for this version. The package has no native change; the plugin is the one of 1.10.0.

## [1.10.0] - 2026-11-19

### Added
- **ERGM for egocentrically sampled data: `nwergm ego`**, following R's ergm.ego 1.1.4 (Krivitsky and Morris 2017). The data in memory are the egos (one row per ego); the alters are in a second frame (`alters()`, `egoid()`, `alteregoid()`), or only the number of alters is given (`egodegree()`). Terms: `edges`, `degree()`, `degrange()`/`degrangeto()`, `concurrent`, `nodefactor()`, `nodematch()`, `nodematchdiff()`, `nodecov()`, `absdist()`. The statistics of the network are estimated from the egos (survey weights with `weights()`), the model is fitted to them on a pseudopopulation of `ppopsize()` nodes with the native Monte Carlo sampler (R's target statistics MCMLE), `popsize()` gives the network size adjustment (an offset on the number of ties during the sampling, R's `netsize.adj`), and the standard errors are R's: the design-based covariance of the estimated statistics through the information of the model. No network has to be declared. `ppopsize(auto|samp|pop|#)`, `ppopmul()` and `ppopwt(round|sample)` as in `control.ergm.ego()`.
- `estat gof` after `nwergm ego` (R's `gof.ergm.ego`: the statistics of the model and the degree distribution against simulated networks, per node); `nwergm simulate` draws networks of the size of the pseudopopulation from the fit; `estat mcmcdiag` works; `estat ic` and `predict` say that they are not available.
- Dialog `nwergm_ego.dlg`, help file `nwergm_ego`, manual chapter, test `cscripts/test_nwergm_ego.do` with reference values of ergm.ego 1.1.4 (faux.mesa.high, and a planted ERGM on 1,000 nodes sampled with equal and with unequal weights; the data and the R scripts are in `cscripts/ego/`).

### Added
- Option `gwcutoff(#)` (default 30, integer 1 or more; R: the term argument `cutoff` / `gw.cutoff`) for the curved terms with an estimated decay (`gwespfree()`, `gwdspfree()`, `gwnspfree()`, `gwdegreefree()`, `gwodegreefree()`, `gwidegreefree()`, `bgwdegreefree1/2()`, `bgwdspfree1/2()`): the number of counts of the curved block in a fit that simulates networks. The pseudolikelihood ignores it.

### Fixed
- **Monte Carlo fits of models with an estimated decay (`gwespfree()`, `gwdspfree()`, `gwnspfree()`, undirected and directed, and the two-mode `bgwdspfree1()`, `bgwdspfree2()`) used too few shared-partner counts.** The curved term is a weighted sum of the counts of dyads with 1, 2, ..., k shared partners, and the number of counts k was set from the observed network (its largest count of shared partners plus one). The networks simulated during the fit can have dyads with more shared partners (up to the number of nodes minus 2, as in R); those dyads were dropped from the simulated statistic, so the model that was fitted was not the model that was asked for: the maximum likelihood fit (the default estimator) was biased towards weaker clustering. The block now has min(`gwcutoff()`, nodes minus 2) counts, with `gwcutoff()` 30 by default as R's `cutoff` (nodes minus 1 for the degree terms), for every estimator that simulates networks (maximum likelihood, Bayes, stochastic approximation, contrastive divergence). As R does, the fit stops with r(498) and a message when the observed or a simulated network has a count above the cutoff (a dyad with more shared partners, a node of higher degree), instead of dropping the count; raising `gwcutoff()` removes the error; the pseudolikelihood is unchanged (it only evaluates the observed network, where the further counts are zero). The decay-estimated degree terms (`gwdegreefree()`, `gwodegreefree()`, `gwidegreefree()`, the two-mode `bgwdegreefree1()`, `bgwdegreefree2()`) had nodes minus 1 counts and now follow the same cutoff rule. The error was in every release from 1.0.0 to 1.8.1; it also affected the Bayesian estimator of the unreleased 1.9.0. The size of the shift depends on how clustered the network is relative to its size: on a 7-node network with 21 possible ties (every graph enumerated, exact likelihood) the maximum likelihood estimates of edges and weight at a decay of 0.5 were -1.07 and 0.44 against the exact -0.98 and 0.38, and they are now -0.98 and 0.37; the Bayesian posterior means were -1.23 and 0.65 against the exact -1.09 and 0.54 and are now -1.07 to -1.12 and 0.52 to 0.56 (Monte Carlo error of a run 0.03). On the Florentine marriages (16 nodes) and on Faux Mesa High (205 nodes) the shift is below the Monte Carlo error of a fit (edges -5.584 against -5.588 on Mesa at a decay of 0.25). The cutoff keeps the block short (Faux Mesa High, 205 nodes: 1.3 seconds at the default cutoff of 30, 4.5 seconds with `gwcutoff(203)`, which uses every count). The native plugin is generation 7; with an older plugin, with `nonative` or on a model without the native sampler a cutoff below the number of nodes is refused (raise `gwcutoff()` to the number of nodes).

### Notes
- No change to the plugin or to the core; the Mata library has new functions and `ErgmMCMLE()` accepts target statistics (an external vector set only by `nwergm ego`).
- Not available (R has them): terms that need the ties among the alters (`esp`, `gwesp`, `triangle`, `transitiveties`), `degree1.5`, `nodemix`, `mm`, the bootstrap, jackknife and asymptotic covariance estimators, and the espartners statistic of `estat gof`. See `TODO.md`.

## [1.9.0] - 2026-11-19 (not released separately; included in 1.10.0)

### Added
- Bayesian ERGM: `nwergm ..., estimate(bayes)` (synonym `method(bayes)`), following R's Bergm 6.0.0 (`bergm()`): the exchange algorithm with adaptive direction sampling over a population of chains, adaptive move scale, delayed acceptance, normal priors (`priormean()`, `priorvar()`, `priorcov()`), a log-normal prior for a free decay (`priordecay()`), `chains()`, `burnin()`, `iterations()`, `thin()`, `auxiterations()`, `seed()`, `startvals()`, `level()`. The sampler is a new mode of the native plugin (the auxiliary network sampler of the ERGM fit is reused). Posterior mean in `e(b)`, covariance in `e(V)`, median, standard deviation, credible intervals, ESS, R-hat and acceptance rates in `e()`; the draws are kept in a frame.
- `estat posterior` (summaries, draws saved to a data set, trace and density plots); `estat mcmcdiag` after a Bayesian fit (ESS, Monte Carlo standard error, R-hat, Geweke, autocorrelation, acceptance by chain); `estat gof` after a Bayesian fit is a posterior predictive check.
- Dialogs: a Bayesian tab in `nwergm.dlg`, `estat posterior` and the `heidel` and `report` options of `estat mcmcdiag` in `nwergm_estat.dlg`.
- Help file `nwergm_bayes`, manual chapter on Bayesian estimation, test `cscripts/test_nwergm_bayes.do`.

### Notes
- The plugin has a new generation number; Windows and Linux plugins must be rebuilt by the build workflow before release. The chains run one after another in one process (the plugin keeps global state), so there is no multi-core speed-up. Not available with `estimate(bayes)`: operators, constraints, `fixdensity`, `logstat()`, `expstat()`, `init()`, `mainmethod()`, `nonative`, missing dyads.

## [1.8.1] - 2026-11-18

### Changed
- The help file points to the separate package `nwalaam` (autologistic actor attribute models, for a yes/no outcome on the actors of a network). No change to any command, term or result.

Tested on macOS with Stata 17 BE (the quick tests). Windows and Linux: not tested for this version; the package has no native or Mata change since 1.8.0.

## [1.8.0] - 2026-11-17

### Changed
- **The default table format changed.** Coefficient tables show the coefficient names in full by default: the confidence intervals are left out, as with `noci`, at a `linesize` below 100 (where names of up to 32 characters do not fit next to them); before, long names were cut (e.g. `nodematch_o~e`). The new option `ci`, or `level(#)` given explicitly, shows the intervals as before. The display options of Stata's estimation commands (`noci`, `nopvalues`, `cformat()`, `pformat()`, `sformat()` and the others of `ereturn display`) are accepted in fits and in the replay (`nwergm` alone, `estimates replay`). Tables whose names all fit, and all output outside the coefficient tables, are unchanged.
- `nwergm simulate` with a number of nodes keeps the data in memory (all variables, in their row order) when the draws are on its nodes: with `basis()` (the rows are the nodes of the basis network), without `basis()` when the networks in memory are on the same number of nodes (the draws then get the node names of the rows, as the node-attribute terms read row i for node i), and when no network is in memory and the data has one row per node (`set obs` and `generate`). It used to replace the data with the node data of the draws, so that, for example, `status` was gone after `nwergm simulate 71, ... basis(lazega_adv) constraints(degrees)`. The ties of the draws are unchanged. Simulating on another number of nodes replaces the data as before.

### Fixed
- **`nwergm simulate N, ...` after an earlier fit** stopped with r(198) "observation numbers out of range" when the data had fewer rows than the nodes of that fit (node attributes made with `set obs` and `generate`), and, with more rows, checked the attribute for missing values only in the first rows (the number of nodes of the earlier fit). The check now reads the number of nodes of the simulation. A message names the problem when the data have fewer rows than the nodes. The draws are unchanged.

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite). Windows and Linux: not tested for this version.

## [1.7.1] - 2026-11-13

### Changed
- Rebuilt for nwcommands 3.24.0; requires core 3.24.0 or later. No other change.

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite), on Windows 11 with StataNow 19.5 MP and on Linux (Ubuntu 22.04) with StataNow 19.5 MP.

## [1.7.0] - 2026-11-13

### Added
- `offset()` works in a model with a curved (free-decay) term, as R's `offset()` does: the weight and the decay of the curved term (`gwesp_weight`, `gwesp_decay`, ...) can be fixed together or one at a time (R: `offset(gwesp(fixed=FALSE))`, with `which=` for one of them), and other coefficients can be fixed while the curved term is estimated. Fixed parameters keep their values in the pseudolikelihood fit and the Monte Carlo steps, have a zero row and column in `e(V)` and are not counted in the degrees of freedom; a value in `init()` replaces the `offset()` value. A negative decay is refused (r(198)). The pseudolikelihood fits equal R's (ergm 4.12.0), including the direction of the first trust-region step when only two parameters are estimated.
- **Categorical terms take string node attributes.** `nodematch()`, `nodematchdiff()`, `nodefactor()`, `nodeofactor()`, `nodeifactor()`, the `*distinct()` variants, `nodemix()`, `mm()`, `bfactor1()`, `bfactor2()`, `bnodematch1()`, `bnodematch2()` and `blockdiag()` accept a string variable given by its full name, so `nwergm lazega_adv, edges nodematch(office)` works without `encode`. For the duration of the command the variable is replaced by the codes `encode` would give (strings in sorted order), so the estimates are identical to those with the encoded variable, and the coefficient names carry the variable's own name (`nodematch_office`, `nodeofactor_status_2`). Afterwards the data are exactly as before (same variables, order and values). Terms that use the values as numbers (`nodecov()`, `absdiff()` and the like) still refuse a string variable with return code 109. Calls with numeric attributes are unchanged. New test `test_nwergm_strattr`; `test_nwergm_ado` checks that `nodematch()` with a string equals the numeric fit and that `nodecov()` still refuses it.

### Fixed
- **An option given twice says how to give it once.** `nwergm lazega_adv, edges edgecov(lazega_fr) edgecov(lazega_cow)` stopped with Stata's "option edgecov() not allowed", which reads as if `edgecov()` did not exist. A repeated option now stops (r(198)) with "option edgecov() is given more than once. Give it once and list the networks in it: edgecov(lazega_fr lazega_cow)." The same holds for every term option (`nodecov(seniority) nodecov(age)` points to `nodecov(seniority age)`). Calls without repeated options are unchanged. The help files say that several networks go into one `edgecov()`, with an example. New test `test_nwergm_dupopt`.
- `structural()` given a term that is an option of nwergm itself (for example `structural(gwesp(.5))`) said "unknown or unsupported term"; it now says that the term is an option and shows how to give it (`nwergm net, edges gwesp(.5)`). Help nwergm_structural says so.
- A Monte Carlo fit with a curved term on a network where no tie has more than one shared partner stopped with a raw Mata error (r(3301)); it was not recognised as curved.

### Changed
- Rebuilt for nwcommands 3.23.0; requires core 3.23.0 or later.

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite), on Windows 11 with StataNow 19.5 MP and on Linux (Ubuntu 22.04) with StataNow 19.5 MP.

## [1.6.0] - 2026-11-13

### Results that change (read before you re-run old analyses)
- `estat gof` after `method(mple)`: the default interval is 1,024 (R's `gof.ergm`), not 1,024 x 1 / `nsim()`.
- Geometrically weighted statistics with a decay of about 30 or more (R's values now); for smaller decays the change is at the level of rounding (1e-15).
- `estat gof` and simulations after an earlier `estat gof` start from the fit's network (reproducible with `seed()`).
- `mpletype(penalized)` on an empty or complete network gives a result where it is finite.

### Fixed
- Geometrically weighted terms with a large decay (`gwesp()`, `gwdsp()`, `gwnsp()`, `gwdegree()` ... from a decay of about 30) are computed in the numerically stable form, as in R: the statistic lost digits from a decay of about 30 and was exactly 0 from about 37 (Mata and the plugin).
- A negative decay of a geometrically weighted term is refused (r(198)); R gives no number.
- `triangle` on a directed network is accepted, as in R (transitive plus cyclic triples, the statistic of `structural(triangle)`); it used to be refused.
- Covariate options read a varlist: ranges (`nodeocov(o1-o3)`) and wildcards (`nodeocov(o*)`) name several variables; `o1-o3` used to be taken as the expression o1 minus o3 (one column), and `o*` failed. Fewer data rows than nodes gives a clear message (r(198)).
- Coefficient names longer than 32 characters (for example `nodeocov_` plus a long variable name) are cut to 32 characters (numbered when two would be equal) instead of failing with r(198).
- `nodefactor()` (and the other factor terms) with a single-level attribute drops the term with a note, as in R, instead of a raw Mata error.
- `estat gof` puts the network of the fit back after its simulation: a second `estat gof` or `nwergm simulate` with the same `seed()` gives the same result.
- `nwergm simulate` from a given model and a refused `nwergm` call no longer replace the model of the last fit: `estat gof`, `nwergm simulate` and `predict` keep working on it (they used to stop with r(498) or a raw Mata error). After `estimates restore` of an earlier fit they stop with a clear message (r(498)) instead of using the later fit's model.
- A fit refused because the outcome does not vary (r(2000)) keeps the results of the previous fit in `e()`.
- `predict` works after a fit with `nologlik` (and after curved fits it gives the nwergm message): `e(predict)` was not set.
- `nwergm simulate, output(edgelist)` with only empty draws gives an empty data set instead of r(111).
- `mpletype(penalized)` on a network whose dyads are all untied (or all tied): the Firth-penalised estimate is computed when it is finite (for example `edges` alone), otherwise a clear message explains why there is none (r(2000)).
- Invalid `proposal()`, `type()` and `method()` give r(198) like the other option errors (was r(6556)).
- `seed()` accepts integers from 0 to 2147483647 only (in `nwergm`, `nwergm simulate` and `estat gof`); `seed(-1)` used to be ignored silently.
- `nwergm` without arguments (or with `level()` only) redisplays the last fit, and `estimates replay` works.
- Long Mata error messages are shown (they were lost with r(3300)).
- Help: `estat mcmcdiag` prints the full report only with `report`; the order of `theta()` in `nwergm simulate` is described as the code builds it; the default `gofinterval()` after MPLE is 1,024 as in R.

### Changed
- Rebuilt for nwcommands 3.22.0; requires core 3.22.0 or later.

Mata library `lnwergm.mlib` rebuilt with Stata 17; native plugin `ergm_mcmc` rebuilt for macOS, Linux and Windows (stable kernel of the geometrically weighted terms).

Tested on macOS with Stata 17 BE, Stata 18 BE and StataNow 19.5 MP (the full test suite) and on Windows 11 with StataNow 19.5 MP. Linux: plugins built by CI, not tested in Stata.

## [1.5.12] - 2026-11-12

### Fixed
- `nwergm ..., expstat()` with the suboption `log0()` stops with an error; `log0()` belongs to `logstat()` only (as in R, where `Exp()` has no `log0` argument). Before, `log0()` was silently ignored.
- `estat ic` without a stored log-likelihood names the real reason: a curved (estimated decay) term fitted by MCMLE, or the option `nologlik`. Before, it blamed `nologlik` in both cases.
- `estat gof, plot`: the note under the plot says that the red line with circles is the observed network (it said "dashed line").
- `estat mcmcdiag, pvalue()` with a value other than 0.10, 0.05, 0.025 or 0.01: the error message explains the choice without referring to a source file.
- The note after a curved MPLE fit points to the section on geometrically weighted terms without the outdated claim about a different optimiser than R.

## [1.5.11] - 2026-11-12

### Fixed
- **Help files checked against the code.** `edges` may be left out with `structural(density)` or `structural(meandeg)`; `gwdspfree()`/`gwnspfree()` work on directed networks; `offset()` is refused for every model with a curved term; `logstat()`/`expstat()` are documented; the syntax of `nwergm simulate` lists `bipartite()`, `structural()`, `basis()` and `constraints()`; `estat gof` is described as it runs (statistics, defaults, plot); abbreviations, defaults and stored results completed; `threepath` is documented as a synonym of `threetrail`. One "Network types" section and the common section order.
- **Help file layout.** From the option `mcmcmaxedges()` on, the help Viewer ran the option texts together and lost words (very long source lines); stored results and the syntax of `estat gof` wrap at the window width.
- **Messages printed by the Mata library wrap at word boundaries.** The wording is unchanged.
- Console Stata on macOS finds the macOS plugin.
- **Help files describe the current behaviour only**: references to earlier versions and internal files are removed. The paragraph on `init()` had a sentence on curved terms inside the one on `offset()` coefficients; the help file no longer says that `bgwdegree1()` has no curved counterpart (it is `bgwdegreefree1()`).

- `nwergm simulate` with a node count dropped `gwesp()`, `gwdsp()`, `gwnsp()`, `gwdegree()`, `gwodegree()` and `gwidegree()` when the decay was 0, so that `theta()` had one coefficient too many and was refused; a decay of 0 is now a term of the model, as in ergm.

Other results do not change. The Mata library is rebuilt (with Stata 17); the core requirement is unchanged.

## [1.5.10] - 2026-11-11

### Fixed
- **Long notes, warnings and messages wrap at word boundaries instead of being cut in the middle of a word.** Stata breaks a displayed line that is longer than the line size at exactly that column (for example "(plot saved as gof; box and whiskers summarize the simulated draws, the dashed l" / "> ine is the observed network)"); these messages are now SMCL paragraphs, which wrap between words. The wording is unchanged; tables are not affected. Messages printed by the Mata library (for example the MCMLE warning "statistic(s) at column(s) ... not varying this iteration") are not yet changed. Results do not change. Tested in `cscripts/test_nwergm_msgwrap.do` at line size 80.

## [1.5.9] - 2026-11-10

### Fixed
- **`estat gof` after a two-mode fit counts the degrees and shared partners of each mode correctly when the modes are interleaved.** The degree distributions of the two modes and the dyadwise shared partners took the first n1 nodes of the network as the first mode. When the nodes are stored in another order (as in the Davis data shipped with nwcommands, where women and events are sorted by name together), nodes of the wrong mode were counted: for Davis the degree sums of both modes were 72 instead of 89, with four women shown as isolates. The counts now follow the mode of each node. Model statistics, geodesic distances, estimates and one-mode networks were not affected. A test with the Davis data checks the counts.

## [1.5.8] - 2026-11-10

### Changed
- **`estat gof, plot` draws the observed distribution as a red line with circle markers**, as in nwsaom's goodness-of-fit plots, instead of a dashed black line with triangle markers. The simulated draws are shown as before (whisker, box and median). Results are unchanged.

## [1.5.7] - 2026-11-09

### Fixed
- **The notes printed after a fit stay within 80 columns.** The Monte Carlo standard error of the log-likelihood is on a line of its own below the log-likelihood, AIC and BIC, and is shown only when there is one; the same applies to the note under `estat ic`. The notes on pseudolikelihood estimates, on contrastive divergence, on curved terms, on statistics held constant by a constraint and on missing dyads are shorter and wrap at word boundaries instead of breaking mid-word. Estimates and stored results are unchanged.

## [1.5.6] - 2026-11-09

### Fixed
- **The header of `estat mcmcdiag` and of its Heidelberger-Welch table ends where the table ends**, instead of at a fixed column that lay beyond the right edge of narrower tables. `estat gof` gives the number of simulated networks in the title of each table.

## [1.5.5] - 2026-11-09

### Changed
- **`estat mcmcdiag` prints a shorter report in the layout of Stata's own tables.** The default output is a header with the sample size, burn-in, interval and acceptance rate, and one table with the mean, standard deviation, lag-1 autocorrelation, effective sample size and Geweke z of every statistic; the name column is as wide as the longest name (up to 28 characters) and the notes wrap at word boundaries. The new option `heidel` adds the Heidelberger-Welch table, and the new option `report` adds the report of R's `mcmc.diagnostics()`, which was printed every time before. The report is now printed with `matlist`, so wide tables are split into panels that fit the line size. All results in `r()` are the same, whichever options are given.
- **`estat gof` tables have a right-aligned label column, column titles and the number of simulations.** Counts print as integers and weighted statistics (such as `gwesp`) with two decimals. The results in `r()` are unchanged.

## [1.5.4] - 2026-11-09

### Fixed
- **`init()` is used as the starting point of Monte Carlo maximum likelihood under a dyad-dependent constraint.** With `constraints()` such as `degrees` or `bd()`, the pseudolikelihood is not a starting value, and the fit starts from zero, as in R. The values given in `init()` were set to zero along with it, so the fit ignored them. They are now kept, as R's `ergm()` does, and only the coefficients without a given value start at zero. The same applies to networks with missing dyads where the fit starts from zero. A new test checks the starting point with complete and partial `init()`.

## [1.5.3] - 2026-11-09

### Changed (speed)
- **The multivariate spectral density of MCMLE (R's `spectrum0.mvar()`) is computed with less work, with the same results.** It gives the effective sample size, the burn-in test and the covariance of the convergence test (since 1.5.1), and its cost grows with the cube of the number of statistics, so models with many coefficients and a dyad-dependent term (`sender`/`receiver` with `mutual` or `gwesp`, factors with many levels) spent most of their time in it. R's order search fits an autoregressive model again for every order it tries: once with the AIC choice, again with a lower maximum order while the prediction variance of the chosen order is not a valid covariance matrix, and again at the first local minimum of the AIC curve. The Whittle recursion up to an order does not depend on the maximum order, so one recursion now gives the results of all these fits, by the same operations in the same order. The autocovariances no longer form the matrix of pair counts when the series has no missing values (each count is then the number of rows minus the lag). On 200 statistics one call takes 8.0 s instead of 10.1 s on 6,400 draws, and 4.5 s instead of 45 s on the padded sample of the burn-in test. Three MCMLE iterations of `edges mutual sender receiver` (200 coefficients) on a random directed network of 100 nodes take 272 s instead of 672 s. Every result for a given `seed()` is the same as in 1.5.2 (checked byte for byte on fits of the Lazega, Faux Mesa High and Florentine networks, stochastic approximation, a per-node model, `estat gof` and `nwergm simulate`; a new test compares the routine with the direct algorithm on 280 series).
- **The statistics of a large network are computed once per model for the empty network.** From 500 nodes on, the statistics of a network come from the plugin, plus the statistics of the empty network for terms that are not zero there. These were computed in Mata at every call, and for the bipartite shared-partner terms (`bdsp1()`, `bdsp2()`, `bgwdsp1()`, `bgwdsp2()`) that means a pass over all pairs of nodes of one mode. They depend only on the model and the size and modes of the network, so they are now kept with the model after the first call. On a bipartite network of 1,000 and 2,000 nodes with `bdsp1(1 2)` the statistics take 0.009 s instead of 38 s. This applies to the observed statistics of the fit, to sampler calls that start without them, and to `estat gof` and `estat mcmcdiag`. The statistics are unchanged (a new test compares them with the Mata computation, also after the network has changed).

## [1.5.2] - 2026-11-08

### Changed (speed)
- **The SPDyad proposal (the default since 1.5.0) is faster, with the same draws.** SPDyad keeps a count of the shared partners of every dyad; this cache was a hash table, and the shared-partner terms counted the same partners again on every proposal. For networks of up to 2,048 nodes the cache is now two arrays, and `gwesp`, `gwdsp`, `esp` and `dsp` (undirected, or directed with the default type OTP, and ITP) read their counts from it, as R's `ergm` does. Every result for a given `seed()` is the same as in 1.5.1. Default fits (seed 1): the Lazega advice model 5.1 s to 2.0 s, Faux Mesa High 1.5 s to 0.9 s, a 500-node network with gwesp 0.58 s to 0.32 s.

## [1.5.1] - 2026-11-08

### Results that change (read before you re-run old analyses)
- **The convergence test and the adaptive sample size of MCMLE now use R's multivariate autocorrelation correction.** The effective sample size, the burn-in test and the covariance in the Hotelling-type convergence test (`MCMLE.termination = "confidence"`, the default) now come from the multivariate AR spectral density at zero, as R's `spectrum0.mvar()`, `geweke.diag.mv()` and `approx.hotelling.diff.test()` compute them. Up to 1.5.0 they used one scalar inflation for all directions, which understated the Monte Carlo variance along slowly mixing combinations of the statistics by a factor of about 3 on the benchmark models; the convergence test then passed earlier than in R, after fewer boosts of the sample size. Fits now simulate about as much as R's: proposals per fit (mean of three seeds) Lazega 9.9 million (R 9.1, 1.5.0 5.3), Faux Mesa High 8.1 million (R 7.8, 1.5.0 5.2), and the final samples have about R's size. Estimates are the same in distribution; every MCMC result for a given `seed()` changes, and fits take longer.

## [1.5.0] - 2026-11-08

### Results that change (read before you re-run old analyses)
- **The default Metropolis-Hastings proposal is now R's default, SPDyad** (`MCMC.prop = ~sparse + .triadic`): on a one-mode network a quarter of the steps toggle a dyad drawn from the dyads whose nodes share a partner, the rest are tie/no-tie steps. Up to 1.4.0 nwergm used tie/no-tie steps alone (R's `MCMC.prop = ~sparse`). Estimates are the same in distribution, but every MCMC result for a given `seed()` changes. `mcmcprop(sparse)` gives the tie/no-tie proposal of 1.4.0.
- **`nwergm simulate, output(stats)` after a fit draws its sequential chain in one pass of the sampler**, so the same `seed()` gives other (equally distributed) draws than in 1.4.0. `output(network)` and `output(edgelist)` give the same draws as 1.4.0 for the first simulation after a fit.

### Added
- **The SPDyad proposal** (native and Mata samplers), with `mcmcprop(triadic(triFocus=#))` for another share of triadic steps, `e(trifocus)`, and `mcmcprop()` for `nwergm simulate` with a number of nodes. It mixes much better on models with strong triadic effects: on the Faux Mesa High benchmark model the effective sample size per 1,000 draws is 74 (R's SPDyad: 76) against 17 with tie/no-tie steps. Test: `cscripts/test_nwergm_spdyad.do`.

### Fixed
- **Simulations after a pseudolikelihood fit with `proposal(uniform)` used the tie/no-tie proposal** on the native sampler (and the Mata sampler); they now use the fit's proposal.
- **`nwergm simulate` after a fit did not reproduce its seed.** The chain changed the network the fit leaves behind: without `basis()` the next simulation continued from where the previous one ended (R's `simulate(fit)` starts every time from the fit's network), and with `basis()` the order of the fit's ties changed, which steers the TNT proposal. So the same call with the same `seed()` gave other draws the second time in a session. The fit's network is now restored exactly after every simulation. Test: `cscripts/test_nwergm_simrepro.do`.

### Changed (speed)
- **`nwergm simulate, output(stats)` after a fit** called the native sampler once per draw, and each call set up the sampler anew (data frame, model, network), which cost far more than the draw. A sequential chain whose networks are not kept is now one call: 1,000 draws (interval 1,024) on a 500-node network 8.3 s to 0.16 s, on the Lazega advice model 4.7 s to 0.62 s.

## [1.4.0] - 2026-11-08

### Results that change (read before you re-run old analyses)
- **Monte Carlo fits of models with more than 64 statistics** (for example `sender`/`receiver` with a dyad-dependent term) now get a real Hummel step length instead of the step length 1 of every earlier version. The estimates converge to the same maximum, but the iterations, the run time and the Monte Carlo noise of such fits differ from 1.3.7. Models with 64 statistics or fewer give the same results as 1.3.7 with the same seed.
- **Observed statistics of networks with 500 or more nodes** are computed in the plugin. Sums over continuous covariates (`nodecov()`, `edgecov()` with non-integer values) can differ from 1.3.7 in the last digits; everything else is identical.
- `estat gof` and `nwergm simulate` after a curved fit run (they stopped with r(3200) before).

### Fixed
- **`estat gof` and `nwergm simulate` stopped with r(3200) after a curved fit** (`gwespfree()`, `gwdegreefree()` and the other terms with an estimated decay). They received the curved coefficients (weight, decay) where the sampler needs the natural parameters; these are now computed first.
- **The Hummel step length was not computed for large models.** With many statistics (for example `sender receiver` on 100 nodes, 200 coefficients) the simplex reached its pivot limit and returned "no shrinkage", so every MCMLE step had length 1. Models with more than 64 statistics now use a revised simplex that solves the same linear program (same optimum) in a fraction of the time; smaller models keep the original solver and give identical results.
- **Models with more than about 50 terms failed with r(1003)** ("too many options"): the term table of the plugin now travels in frame variables, and the plugin accepts up to 8,192 terms (generation 3). Models with more than 256 terms write their sample in one long variable.
- `e(b)` and `e(V)` wider than `c(max_matdim)` (800 in Stata/BE) are copied through Mata (`_nwergm_getb`), so postestimation works for models with one coefficient per node on networks of more than about 400 nodes.

### Changed (speed; same results unless stated)
- **Sparse pseudolikelihood** for dyad-independent models with many coefficients (`sender`, `receiver`, factor terms with many levels): directed network of 400 nodes (800 coefficients) 504 s to 1.2 s; 1,000 nodes (2,000 coefficients) about 9 s in Stata/BE. Agrees with the dense fit to 1e-11.
- **Factor terms in the sampler:** for a run of `nodefactor()`/`nodeofactor()`/`nodeifactor()` slots on one attribute only the slot of the node's level is updated. 200 slots: about 9.6 million proposals per second (was 0.38 million).
- **Burn-in detection and effective sample size** of the adaptive MCMLE sampler are computed for all statistics at once (identical values).
- **Observed statistics** of networks with 500 or more nodes are computed in the plugin (about 20 times faster). Integer-valued statistics are identical; sums over continuous covariates can differ in the last digits (summation order). The global `NWERGM_MATASTAT` (any value) switches back to Mata.
- `estat gof`, `nwergm simulate`, stochastic approximation and the MPLE covariance continue from the statistics of the previous draw instead of recomputing them (identical draws; carried sums of continuous statistics can differ around 1e-11). SA on a 1,000-node network 108 s to 50 s.
- **Triad census** of directed networks (`estat gof`, `triadcensus`) by the algorithm of Batagelj and Mrvar instead of a loop over all node triples: lazega `estat gof` with the triad census 10.6 s to 3.4 s (identical output); a directed network of 1,000 nodes takes 0.07 s.
- Geodesic distances for `estat gof` by breadth-first search over neighbour lists (identical counts, about 8 times faster; `estat gof` on 1,000 nodes 76 s to 12 s).
- **Dyadic covariates** (`edgecov()`, `hamming()`) are passed to the plugin as their nonzero entries (plugin generation 4): bit-identical chains, and no longer limited by the number of variables of Stata/BE (about 2,000 nodes). Older plugin binaries get the dense format.
- Under `constraints()`, a rejected proposal of a single new tie is no longer added and removed (identical chains).
- The existence check of the pseudolikelihood (a linear program) is skipped for models with more than 100 coefficients.

### Added
- Help file section "Models with one coefficient per node": what to expect from `method(mple)` and `method(mcmle)` with `sender`/`receiver` on larger networks.

## [1.3.7] - 2026-11-06

### Fixed
- **Simulated networks had the wrong node names.** `nwergm simulate` named its draws n1, n2, ... in the order in which the starting network stores its nodes. That order is not always n1, n2, ...: the lawyers' networks (`lazega`) store n1, n10, n11, ..., n19, n2, ... So in `nwergm simulate 71, ... basis(lazega_adv) constraints(degrees)` the degrees of 70 of the 71 lawyers were attached to another lawyer's name. The draws now carry the node names of the basis network (or, after a fit, of the fitted network). Statistics of whole networks (transitivity, reciprocity, `output(stats)`) were not affected.
- **`basis()` was ignored after a fit.** `nwergm simulate, basis(net)` (without a number of nodes) continued the chain from the fit's last network unless `nosequential` was given. It now starts at `basis()`, as R's `simulate(fit, basis = net)` does; the fit's own last network is kept for later simulations without `basis()`.

### Added
- Documentation of `nwinstall, buildmata(nwergm)` (nwcommands 3.14 and later): a Mata library that does not load in the user's Stata (built by a newer Stata, r(3499)) is rebuilt from the source in this repository with the Stata that runs. README and help file describe it. No change of the Mata library, the plugin or the estimators.

## [1.3.6] - 2026-10-31

Patch release. The build routine `nwinstall, buildplugin(nwergm)` needs nwcommands 3.13.0; the package itself works with the core it worked with before. The compiled plugin is unchanged.

### Added
- The C source of the native plugin (`native/*.c`, `native/*.h`, the `Makefile`, StataCorp's plugin interface files and a build note `ergm_native_readme.txt`) is listed in `nwergm.pkg` as ancillary files: `net get nwergm, from(...)` copies it; `net install` still installs the compiled plugins only.
- If the shipped plugin does not work on a computer, `nwinstall, buildplugin(nwergm)` (nwcommands 3.13.0 or later) fetches the source, compiles it there and installs the plugin (macOS and Linux).

## [1.3.5] - 2026-10-28

Patch release (dialogs only; includes the changes listed under 1.3.4, which was not released separately). The Mata libraries and the plugin are unchanged.

### Changed
- The simulate dialog starts with the choice "Use the model of the last nwergm fit". It is on when the last estimation was nwergm; the command is then `nwergm simulate, nsim() ...` and all model fields (nodes, terms, theta) are greyed out. Untick it to specify the model yourself.
- New drop-down "Type" (auto / undirected / directed / two-mode) in the nwergm dialog and "Network type" in the simulate dialog. It is set automatically when a network is chosen. Terms that do not apply to the type are greyed out (never hidden); "auto" switches everything on again.
- New helper `_nwergm_dlgprep.ado` fills the network list and the types when a dialog opens (works with core 3.12.1).

## [1.3.4] - 2026-10-28

Not released separately: these changes are part of 1.3.5. The Mata libraries and the plugin are unchanged.

### Changed

- Dialogs (nwergm and nwergm simulate): the geometrically weighted terms are easier to find. gwesp(), gwdsp(), gwnsp(), their decay-estimated versions gwespfree(), gwdspfree(), gwnspfree() and the type() box for directed shared partners moved from the Curved tab to the Triads tab. gwdegree(), gwodegree(), gwidegree() and their decay-estimated versions moved to the Degree tab. The Curved tab is gone because nothing was left on it. The commands the dialogs build are unchanged.
- Dialogs: the 'Simulate networks...' and 'Postestimation...' buttons gave the Stata message 'Wait until Stata has completed the current command...'. They now queue the db command instead of running it at once, so the related dialog opens.
- Dialogs: the command built by the dialogs no longer has a blank before a closing bracket (nodecov(wealth) instead of nodecov(wealth )), and the terms are always separated by one blank. With sub-options a blank can remain before the comma.

## [1.3.3] - 2026-10-28

Patch release. The Mata libraries and the plugin are unchanged.

### Changed
- **Dialog box.** The main dialog (`db nwergm`) has two buttons on its first tab, "Simulate networks..." and "Postestimation and goodness of fit...", that open the matching dialogs. The commands the dialogs build are unchanged.

## [1.3.2] - 2026-10-27

### Changed
- README: the manual is on Zenodo; the all-versions address is https://doi.org/10.5281/zenodo.23661331. Cite the manual by that address together with the package version printed by `nwergm version`.
- Development script `dev/ergm_benchmark_usair/01_prep_network.do` no longer reaches into the internal network registry of the core package (its name changes between core versions). It reads the network with `nwtomata`; the exported edge list is identical to the earlier one. No change to the package itself (same code and plugins as 1.3.1; core 3.6.0 or later).

## [1.3.1] - 2026-10-26

### Fixed
- `quietly estat mcmcdiag` printed the row of a statistic flagged by Geweke's test (and the FAILED row of the Heidelberger-Welch table and the warning about a fit that did not converge), because those lines were written in the error colour, which `quietly` does not silence. It now prints nothing.
- `estat mcmcdiag` printed the requested thinning interval (for example 1024) although the final sample was recorded at the interval the adaptive sampler arrived at, `e(mcmc_interval_final)` (for example 4096; 6400 with `mcmcinterval(50)`). The header now shows the interval of the final sample, as the report of R's `mcmc.diagnostics()` does, and a second line names the requested interval when the two differ. The autocorrelation lags of the report were already computed from the interval of the final sample.
- The closing note of `estat mcmcdiag` advised raising `mcmcsamplesize()`. It now advises raising `mcmleeffectivesize()` (the target effective sample size of the adaptive default) and, for fits with fixed-size samples (`mcmleeffectivesize(0)`), `mcmcsamplesize()` or `mcmcinterval()`.
- README: the section on the MCMC defaults describes the adaptive sample of 1.3 (base size max(256, 32 p), target effective sample size 64, interval halved from one iteration to the next; `mcmleeffectivesize(0)` is the algorithm of 1.2.3) and the install-by-tag example uses `v1.3.1`. The hint next to `mcmcsamplesize()` in the dialog no longer says "default 3000".

### Corrected
- The notes of 1.3.0 said "2.4 to 7.7 times faster than R; 1.2.3 slower on seven of the eight" benchmark models. Re-measured on an idle machine (median of seven interleaved fits): nwergm 1.3.0 is 2.9 to 9.4 times faster than R's `ergm` 4.12.0, and 1.2.3 is slower than R on six of the eight models, about equal on one and faster on one (details: the benchmark section of the manual). The 1.3.0 section below is left as it was published.

### Changed
### Changed
- Manual brought to the 1.3 series ("Manual for version 1.3", `manual/nwergm_manual.pdf`, 104 pages): it now describes the sampling of 1.3.0 (adaptive sample size, `mcmleeffectivesize()` and its interplay with `mcmcsamplesize()`, `mcmcburnin()` and `mcmcinterval()`, R's convergence test, covariance and bridge from the fit's own sample), the speed comparison with R (eight benchmark models), and the new correspondences in the translation table. Every listing, comparison table and run-time table was regenerated with nwergm 1.3.0 and nwcommands 3.10.0 (ergm 4.12.0 for the comparisons); `manual/ZENODO.md` carries the metadata of the Zenodo record for the series 1.3.
- Test `test_nwergm_estat` checks that `quietly estat mcmcdiag` prints nothing, that the printed interval equals `e(mcmc_interval_final)` and the end note.

## [1.3.0] - 2026-10-26

### Results that change (read before you re-run old analyses)
- **The MCMLE sample size is adaptive, as in R's `ergm`.** Each MCMLE iteration now draws a base sample of max(256, 32 times the number of parameters) and keeps sampling until the effective sample size of the estimating equations reaches 64 (`mcmleeffectivesize()`, R's `MCMLE.effectiveSize`), discarding a burn-in estimated from the sample itself and thinning the chain by two whenever the sample has doubled; the next iteration starts from half the interval that was needed (R: `MCMLE.effectiveSize.interval_drop`). Before, every iteration recorded exactly 3,000 draws at the full interval and the interval was enlarged when the effective size was below max(200, 64 p). The coefficients of a fit are therefore different draws from the same distribution: the mean of 20 fits agrees with the mean of 20 R fits within 0.04 standard errors on five models (Florentine, Lazega, Mesa, and two simulated networks), the reported standard errors agree within 3%, and the estimates scatter between seeds like R's (the effective sample size of the final sample is about 64 or more, not several hundred). `e(mcmc_samplesize)` is the number of draws actually kept. The old behaviour is `mcmleeffectivesize(0)` (fixed 3,000 draws, `mcmcsamplesize()` to change it); the sample size given in `mcmcsamplesize()` is the base size of the adaptive sample.
- **The default convergence test is R's.** With the adaptive sample the fit stops when, with 99% confidence, the estimating equations at the updated coefficients lie inside R's tolerance region (`MCMLE.MCMC.precision = 0.1`; `MCMLE.termination="confidence"`); a test that fails raises the target effective size and the base sample size by the factor R uses (at most 2, sample size with the square root of the factor). The earlier test (a Hotelling test that the mean estimating equation is zero) accepted small samples too easily: with an effective size of 64 it stopped after one iteration with coefficients that scattered 2 to 4 times more between seeds than R's. Fits with `mcmleeffectivesize(0)` keep the earlier test. The number of iterations is now like R's (Lazega advice 4 to 12, R 6 to 8).
- The covariance matrix of a converged fit is computed from the sample of the last MCMLE iteration, as in R, instead of from one further sample at the final point (a further sample is drawn only when the iterations ran out before convergence).
- The log-likelihood by bridge sampling uses, as in R, the sample size, the interval and the burn-in of the fit's own last iteration (16 bridges, about 300 draws each) instead of 3,000 draws per bridge; its Monte Carlo standard error `e(ll_se)` is somewhat larger.
- The starting values of large models (more than 20,000 dyads) differ in the ninth digit or later: the pseudolikelihood is maximized by the built-in iteration instead of falling back to Stata's `logit` (the likelihood-decrease check was an absolute 1e-9, which rounding errors exceed when the log-likelihood is in the tens of thousands).

### Changed
- Speed. On the eight benchmark models of the article (median of five fits, same networks and defaults, run at the same time as R) `nwergm` is now 2.4 to 7.7 times faster than R's `ergm` 4.12.0; 1.2.3 was slower than R on seven of the eight. The main reason was the sample size policy above; in addition the C kernels are faster per proposal than before (adjacency bit matrix instead of hash lookups, tabulated GW kernel, constant-time uniform dyad draw), the frame handed to the plugin is sized to the network (not to the number of dyads), consecutive native runs hand the network on as a tie list (Mata rebuilds its graph once per fit, not after every run), the full statistics are carried from run to run, and the MPLE and dyad-independent likelihoods of large models are computed on the distinct rows of the design matrix.
- New option `mcmleeffectivesize(#)` (default 64; `0` = fixed-size samples) is now documented and drives the adaptive sample.

### Fixed
- Nothing in the estimates changes when `mcmleeffectivesize(0)` is given with explicit sample sizes: the statistics, the estimates and the log-likelihood of such a fit are identical to 1.2.3 (up to the starting values of large models noted above).

### Added
- Manual brought to the 1.2 series ("Manual for version 1.2", `manual/nwergm_manual.pdf`, LaTeX source in `manual/`): the model and the estimators, the complete syntax, the reference of the terms (generated from the term inventory by `manual/build_terms.py`), diagnostics and goodness of fit, worked examples with real output, the validation against ergm 4.12.0, the limits, and a translation table from R's ergm. Every listing, comparison table and run-time table was regenerated with nwergm 1.2.3 and nwcommands 3.9.1 (ergm 4.12.0 for the comparisons). The do-files that produce every listing are in `manual/ex`; `manual/run_examples.sh` reruns them. The manual states the 1.2.x behaviour: the defaults of the Markov chain follow R's `control.ergm`, a valued network is fitted as the binary graph, `edgecov()` with a two-mode network, the installation with `nwinstall`.

## [1.2.4] - 2026-10-26

Patch release. Works with nwcommands 3.6.0 and later; no change of the Mata library.

### Changed
- Help text corrected: the description no longer says that the package is a fully native Stata/Mata implementation or that Mata is always the reference (the sampler, the change statistics and the pseudolikelihood design matrix run in the compiled plugin; the Mata implementation is a slow fallback for tests and comparison); valued networks are described as fitted to the binary graph with one note (not rejected); the speed ratios of an earlier benchmark are removed (speed relative to R depends on the model); Windows and Linux plugins are described as built by the continuous-integration workflow; the page range of Geyer and Thompson (1992) is 657-683; the provenance line says that the package was developed from ergm and is distributed under the GPL-3; the README install lines start with nwinstall. No change in code or results; the Mata library is unchanged.

## [1.2.3] - 2026-10-26

Patch release. Works with nwcommands 3.6.0 and later; no change of the Mata library.

### Results that change (read before you re-run old analyses)
- **A valued network is now fitted as the binary graph, with one note.** With nwcommands 3.6.0 a network made with a value variable is flagged valued (also when every value is 1), and `nwergm` refused every valued network. It now fits the graph in which a tie is present when its value is not zero, as R's ergm does without `response=`; one note says that the tie values are ignored (no note when every value is 1). Fits of networks that are not flagged valued are unchanged.

### Fixed
- `edgecov()` with a two-mode covariate network on a two-mode model stopped with "has missing dyads" (the node-by-node matrix of a two-mode network is missing between nodes of the same mode); only the cells between the modes are read.
- A network whose ties are all 1 is accepted (it was refused as valued).

## [1.2.2] - 2026-10-26

### Changed
- Rebuilt for nwcommands (core) 3.6.0: the Mata library is compiled against the core library of 3.6.0 (built with Stata 17) and the package needs nwcommands 3.6.0 or later. No change in results.
- Install lines and the README: `nwinstall, everything` installs the core and the four model packages in one step. Supported Stata versions: 17 or later, tested with Stata 17 and 18.

## [1.2.1] - 2026-10-25

### Fixed
- The Mata library was built with Stata 18 and could not be used in Stata 17; it is now built with Stata 17 (works in Stata 17 and 18). Needs nwcommands 3.5.1 or later.

### Changed
- Requirements stated plainly: Stata 17 or later; tested with Stata 17 and Stata 18.


## [1.2.0] - 2026-10-25

### Results that change (read before you re-run old fits)
- The default MCMC settings are those of R's `ergm`: `mcmcinterval()` 1024 (was 50) and `mcmcburnin()` 16384 (was 3000). A fit that used the defaults gives different numbers than in 1.1.x (same seed, different chain, better mixing); fits that gave both options explicitly are unchanged.

### Changed (results change!)
- The default MCMC settings are now those of R's `ergm` 4.12.0. `mcmcinterval()` defaults to 1024 (was 50; R: `MCMLE.interval`) and `mcmcburnin()` to 16 times the interval, 16384 (was 3000; R: `MCMLE.burnin = MCMLE.interval * 16`), at every MCMLE iteration. An `mcmcinterval()` given without `mcmcburnin()` now also sets the burn-in to 16 times its value, as in R; before, the burn-in stayed at 3000. The same new defaults apply to `nwergm simulate` (R: `control.simulate`: interval 1024, burn-in 16 times the interval). Explicit `mcmcburnin()` and `mcmcinterval()` are used as given.
- Why: with an interval of 50 the chain of a dyad-dependent fit was strongly autocorrelated. On the Lazega advice model with `mutual` the effective sample size of the final sample was 21 to 29 out of 3000 draws (R: 246 to 308); with the new defaults it is 340 to 410. On the Mesa model with `gwesp(.25)` it rose from 10 to 20 to 321 to 367 (R: 158 to 184). Coefficients now agree with R within Monte Carlo error; with the old defaults single fits were off by up to two thirds of a standard error (Mesa race match 0.21 against R 0.29, se 0.12). The price is run time: a fit takes about 2 to 30 times longer than before (Lazega with `gwesp(.5)` 6 s to 20 s, Mesa 0.4 s to 13 s; R: 17 s and 4 s). The old settings are reachable with `mcmcburnin(3000) mcmcinterval(50)`.
- Fits that used the defaults give different numbers than in 1.1.x (same seed, different chain). Fits that gave both options explicitly are unchanged. Results printed in the manual, the help examples and the book for default-setting fits must be regenerated.
- Help file, dialogs (the hints next to `mcmcburnin()` and `mcmcinterval()`) and README state the new defaults; the help of `estat gof` quotes the right values for fits by pseudolikelihood. Test `test_nwergm_rdefaults` checks that the documented defaults are what runs.
- Not changed, on purpose: `mcmcsamplesize()` stays 3000 recorded draws (R adapts the number of draws to an effective size of 64, with at least 256 draws), and the adaptive interval and sample growth keep their floor of max(200, 64 times the number of parameters) effective draws, which is stricter than R's 64.

## [1.1.4] - 2026-10-25

### Changed
- Rebuilt for nwcommands 3.4.0; requires core 3.4.0 or later.

### Fixed
- When the MCMLE sampler does not mix, `nwergm` now stops with the message "Unconstrained MCMC sampling did not mix at all" and r(498) only. Before, the message was followed by a Mata traceback (`ErgmMCMLE(): 498 Stata returned error`). The Mata library `lib/lnwergm.mlib` is rebuilt for this change.

## [1.1.3] - 2026-10-25

### Fixed
- Works right after a fresh install: the Mata library is indexed automatically. Before, the first call in a new Stata session could stop with r(3499) "... not found" (or, for nwergm, "class ErgmGraph undefined") until `mata mlib index` was run by hand.

## [1.1.2] - 2026-10-25

### Fixed
- `estat gof` after a two-mode fit showed the observed value 0 for the mode-specific terms (for example `nodemix()`, `bdegree1()`, `bgwdegree2()`) in the model-statistics block: the graph that holds the observed network was not marked two-mode. The same fix applies to the R-style sample diagnostics (`estat mcmcdiag`). Test `test_nwergm_gofmodelbip`.
- A fit with a shared-partner term on a network of 5000 nodes (12.5 million dyads) stopped with r(198) "observation number out of range": the number of rows of the pseudolikelihood data was passed to a Stata macro with `strofreal()`, which writes large numbers in scientific notation (`1.12e+07`). All counts and sizes passed to macros are now formatted as integers. Tested with 2,000 and 5,000 nodes (`test_nwergm_bigdyads`).
- `nwergm simulate` from a two-mode fit with `output(network)` created one-mode undirected networks; it now creates two-mode networks, as R's `simulate()` does. Test `test_nwergm_simbip`.
- Help files: removed the outdated statements that degree and egocentric constraints are not supported (they are available through `constraints()`), brought the description of the two-mode terms up to date, and corrected the affiliation of the author to RWTH Aachen University in all files. Test `test_nwergm_helptext`.

### Changed
- Rebuilt for nwcommands 3.3.0; nwergm now requires core 3.3.0 or later; a clear message if the core and nwergm libraries do not match: the Mata library of nwergm contains the core class definitions it was compiled against, so a core of a different build made Mata stop with r(3021) "class compiled at different times". nwergm now checks this at the start of `nwergm`, `nwergm simulate` and prints how to reinstall (test `test_nwergm_libcheck`).
- A run that uses the Mata fallback instead of the compiled plugin (plugin missing for the platform, option `nonative`, or a model outside the capacity of the plugin) now prints one warning line before a Monte Carlo fit, `estat gof` and `nwergm simulate` from a fit, saying that it is much slower and what to do; the help file explains this. No warning is printed when the plugin is used. Test `test_nwergm_slowwarn`.

## [1.1.1] - 2026-10-25

### Fixed
- `estat gof, gof(b1degree)` and `gof(b2degree)` after a two-mode fit treated the fit as one-mode and stopped with "needs a two-mode network" (the two-mode test counted the mode-2 nodes that equal 0, which is always none); the number of first-mode nodes is now read from the network. The observed distributions equal those of R's `gof(fit, GOF = ~ b1degree + b2degree)`. Test `test_nwergm_gofbip`.
- `obsconstraints(b1degrees)` and `obsconstraints(b2degrees)` on a two-mode network crashed Stata (exit 139): the graph that carries the observation constraints was not marked two-mode, so the plugin received a two-mode model without a mode table and read outside its arrays. Test `test_nwergm_obsbdeg` (checks the coefficients against R's `obs.constraints`).
- `obsconstraints(observed)` stopped with a conformability error (r(3200)) on a network with missing dyads (the missing-dyad filter of the pseudolikelihood start ran after the dyad mask had been reset). `constraints(observed)` gave "no observations"; as in R it frees only the missing dyads, which R cannot fit as a main constraint (it stops with an internal error), so nwergm now stops with a plain message and points to `obsconstraints(observed)`. On a network without missing dyads R drops the empty constraint and fits without it; nwergm does the same and prints a note. Test `test_nwergm_observed`.
- `mcmletermination(none)` failed with "subscript invalid" (r(3301)) for about one seed in six: the sample-size boost used `Fstat/Fcrit`, which is below 1 when the test would pass (without a convergence test this is reached), and cut the sample to one draw. The boost is never smaller than 1 now. Test `test_nwergm_termnone` (seeds 1 to 30).
### Changed
- Dialog boxes brought up to date: `db nwergm` now sets every term and option of `nwergm` (the dyadic, curved, two-mode, `structural()` and `operators()` terms, constraints and observation constraints, estimation methods, MCMC, stochastic-approximation and bridge-sampling settings, `offset()`, `coeflabel()`), and there are new dialogs `db nwergm_simulate` and `db nwergm_estat` (`estat gof`, `estat mcmcdiag`, `estat ic`, `nwergm simulate` from a fit). The dialogs are generated from one specification (`dlg/`).
- The version is shown at the bottom of each help file.

## [1.1.0] - 2026-10-24

### Added
- Option `operators()`: the operator terms of R's ergm. `Sum`, `Prod`, `S`, `F`, `NodematchFilter`, `Symmetrize`, `Project` (`Proj1`, `Proj2`), `I`, `For`, `Label`, `Log`, `Exp` and `Offset`, with the arguments of R
  (`label`, `filter`, `attrs`, `rule`, `mode`, `pos`, `log0`, `coef`, `which`); operators can be nested. Help: `help nwergm_operators`.
- The native plugin evaluates composite columns and the networks derived by the operators (filtered, symmetrized, induced subgraph, one-mode projection); the macOS binary is rebuilt, the Linux and Windows binaries have to be rebuilt before a release.
- Tests `test_nwergm_ops` (statistics, MPLE and MCMLE against R ergm 4.12.0 on random and real undirected, directed and two-mode networks) and `test_nwergm_ops_native` (plugin against brute-force differences), generator `dev/gen_test_ops.R`.
- Operator `Curve()` (and `Parametrise()`, `Parametrize()`) with linear maps, `map(rep)` and `map(matrix(name))`.
- Term `balance` (`structural(balance)`): balanced triads, undirected and directed.
- `altkstar` without `fixed` (R's default, estimated lambda) in `structural()`, for `method(mple)` with starting values from `init()`; `init()` for the other curved terms with `method(mple)`.
- Tests against R ergm 4.12.0: `test_nwergm_balance`, `test_nwergm_altkstar`, `test_nwergm_bipcurved` (curved two-mode terms `gwb1degree`, `gwb2degree`, `gwb1dsp`, `gwb2dsp`), `test_nwergm_curveddeg`; generators in `dev/`.

### Fixed
- Maximum likelihood with a curved degree term (`bgwdegreefree1/2()`, `gwdegreefree()`, `gwodegreefree()`, `gwidegreefree()`) counted the nodes only up to the maximum degree of the observed network plus one, so a sampled network with a larger degree changed the model and the fit could run away; the counts now run over all possible degrees for `method(mcmle)` (the pseudolikelihood keeps the shorter range).
- `seed()` did not reproduce a fit across sessions: the edge order of the starting network, which steers the MCMC, followed the order in which the core returns the neighbors of a node, and that differs once another network has been loaded (`edges` -3.375 in one script, -3.325 in another with the same data and seed). The neighbors are now read in sorted order, so the same call with the same `seed()` gives identical coefficients; the help of `seed()` states what is reproducible. Test `test_nwergm_seedrepro`.
- The help gave 20 as the default of `mcmleiterations()`; it is 60 as in R. Test `test_nwergm_maxit` checks that MCMLE stops at `mcmleiterations()` with a warning and `e(converged)` = 0. (A fit of a degenerate model can still take long: once the Monte Carlo sample does not mix, the thinning interval grows to 20000 and every iteration costs about a minute, so 60 iterations take about 20 minutes; lower `mcmleiterations()` for such a model.)
- The display names of the curved two-mode terms are `gwb1degree_weight`, `gwb1degree_decay` and so on (they were labelled as gwesp).

## [1.0.1] - 2026-10-24

### Changed
- The help file documents the `nwergm version` subcommand and the stored results `r(version)`, `r(date)`, `r(core)`, `r(license)` and `e(version)`.

## [1.0.0] - 2026-10-24

First release of nwergm as a package of its own.

### Added
- Exponential random graph models (ERGM) for networks declared with `nwset`, directed, undirected and bipartite.
- About 110 of the 139 ergm terms: structural, nodal and dyadic covariate, degree, triad and curved (geometrically weighted) terms, bipartite terms.
- Missing data (NA ties), fit statistics (log-likelihood, deviance, AIC, BIC) and `predict`.
- Sampling and observation constraints (`constraints()`, `obsconstraints()`) and MCMC proposal hints.
- Estimation methods: maximum pseudolikelihood (incl. variants) and Monte Carlo maximum likelihood with a native MCMC plugin (macOS, Linux, Windows).
- Simulation from a fit (`nwergm simulate`), goodness of fit (`estat gof`) and MCMC diagnostics.
- `nwergm version`: package, core and plugin versions; `e(version)` in the results.
- Compared with and validated against R ergm 4.12.0.
