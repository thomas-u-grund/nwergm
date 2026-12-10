# nwergm

<!--version-->**Version 1.21.1** (released 10 December 2026)<!--/version-->

Exponential-family random graph models (ERGM) for Stata, with a native MCMC plugin. Part of the [nwcommands](https://nwcommands.org) family of Stata packages for network analysis.

## What it does

`nwergm` fits exponential-family random graph models to a network declared with `nwset`. The model describes the probability of a whole network as a function of network statistics (edges, reciprocity, triangles, covariate effects, and many more), and estimates which of them make the observed network likely. `nwergm` follows the R package `ergm` (version 4.12.0), together with `ergm.multi` (0.3.0), `tergm` and `ergm.count`.

- Maximum pseudolikelihood and Monte Carlo maximum likelihood estimation; the MCMC runs in a native plugin, with the adaptive defaults of `ergm`.
- Dyad-independent and dyad-dependent terms: structural, nodal and dyadic covariate, curved and bipartite terms, and the operator terms (`Sum`, `S`, `F`, `Symmetrize`, `Project` and others).
- One-mode and two-mode networks, directed and undirected, valued networks (`ergm.count`), sampling constraints and missing data.
- Several networks (`ergm.multi`), temporal models (`tergm`), egocentrically sampled data (`nwergm ego`) and Bayesian ERGM (`estimate(bayes)`, following Bergm).
- Simulation from a fit (`nwergm simulate`), goodness of fit (`estat gof`) and MCMC diagnostics (`estat mcmcdiag`).

## Install

Install the core package first, then nwergm (Stata 17 or later; Stata/BE is enough):

```stata
. net install nwcommands, from(https://nwcommands.org/net/) replace
. net install nwergm, from(https://raw.githubusercontent.com/thomas-u-grund/nwergm/main/) replace
```

`nwergm` needs nwcommands (core) version 3.52.0 or later. `nwinstall, modelpkg(nwergm)` installs it from within the core, and `nwinstall, everything` installs the core and all model packages. For a given release, point `from()` at its tag, for example `from(https://raw.githubusercontent.com/thomas-u-grund/nwergm/vX.Y.Z/)` (the tags are listed under Releases). `nwergm version` shows the package, core and plugin versions. The package ships compiled plugins for macOS, Linux and Windows, with the C source in `native/`; if a plugin or the Mata library does not load in your Stata, `nwinstall, buildplugin(nwergm)` and `nwinstall, buildmata(nwergm)` rebuild them.

## Example

Marriage ties among 16 Florentine families in the Renaissance (Padgett and Ansell; shipped with the core, loaded with `nwwebuse`). The model has an edges term, a triangle term and an effect of the families' wealth.

```stata
. nwwebuse florentine, nwclear
. nwergm flomarriage, edges triangle nodecov(wealth) seed(1)
```

```
Exponential-family random graph model

Network:               =  flomarriage
Nodes:                 =  16
Ties:                  =  20
Directed:              =  No
Estimation:            =  MCMLE
MCMC sample size:      =  243

-------------------------------------------------------
   flomarriage | Coefficient  Std. err.      z    P>|z|
---------------+---------------------------------------
         edges |  -2.546391   .5550805    -4.59   0.000
nodecov_wealth |   .0106433   .0051588     2.06   0.039
      triangle |  -.0814356   .5740305    -0.14   0.887
-------------------------------------------------------

MCMLE converged after 1 iteration(s).
...
Log-likelihood:   -51.5461 (df = 3)   AIC:     109.1   BIC:     117.5
```

(Output shortened: the bridge-sampling message and the deviances are left out.) Wealthier families have more marriage ties; there is no sign of clustering into triangles beyond that. `estat gof` simulates networks from the fit and compares them with the observed network on the model statistics, the degree, edgewise shared partner and geodesic distance distributions, and `estat mcmcdiag` checks the chain.

## Compared with ergm

The manual documents 171 terms: 161 of them are implemented.

- `ergm`: all 139 terms. 137 are complete; two are partial (`Curve` goes beyond linear maps only in part, and `altkstar` with an estimated decay is available for MPLE only).
- `ergm.multi`: all 15 terms.
- `ergm.count`: both terms.
- `tergm`: 5 of 15 terms. The ten edge-age terms are the only ones not implemented.

Two terms exist in `nwergm` only and are not part of these counts: `tpstarcov` and `tpcoloc`. The Monte Carlo defaults follow `ergm`, and the estimates agree with `ergm` within Monte Carlo error; the manual has the comparison chapter and a translation table from `ergm` to `nwergm` commands. MCMLE is stochastic, so results agree to Monte Carlo error, not to the last digit. If you can use R, `ergm` remains the reference.

## Documentation

- Manual (PDF with the worked examples, 134 pages): `manual/nwergm_manual.pdf` in this repository, and archived at Zenodo, <https://doi.org/10.5281/zenodo.23661331> (all versions).
- Help in Stata: `help nwergm` once installed.
- Website: <https://nwcommands.org/nwergm/> (what it is, install, terms, tutorials, how to cite), [terms](https://nwcommands.org/nwergm/terms/), [speed](https://nwcommands.org/nwergm/speed/)
- Tutorials: <https://nwcommands.org/tutorials/nwergm/>
- The nwcommands family of packages: <https://nwcommands.org> and the core repository <https://github.com/thomas-u-grund/nwcommands>.

## How to cite

See `CITATION.cff` (GitHub shows a "Cite this repository" box). Cite the manual by its all-versions DOI, <https://doi.org/10.5281/zenodo.23661331>, together with the package version printed by `nwergm version`.

## Tests

The tests are Stata do-files in `cscripts/`. Point `NWCORE` at a checkout or installed copy of the core package (the directory with `unw_core.do`) and run from the root of this repository:

    NWCORE=/path/to/nwcommands cscripts/run_tests.sh

Each test runs in its own Stata process (`-e`); the runner prints the number of `PASS` lines and any Stata error per test. Comparisons with R `ergm` are in `dev/`.

## Contributing and issues

Bug reports, questions and suggestions are welcome as [GitHub issues](https://github.com/thomas-u-grund/nwergm/issues). Please include the output of `nwergm version` and a small example that reproduces the problem.

## License and author

GNU General Public License, version 3 (see `LICENSE`; `NOTICE.md` says what the package is derived from). Author: Thomas U. Grund, RWTH Aachen University, <https://www.grund.co.uk>.
