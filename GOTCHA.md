# Gotchas of nwergm

Known, already diagnosed pitfalls. Entries copied from the nwcommands notes at the time of the split; some mention the core package.

## Mata libraries must be built with the OLDEST supported Stata (Stata 17), never a newer one

The 2026-10-25 releases (core 3.5.0, nwsaom 1.0.7, nwergm 1.2.0, nwdynam 1.1.0, nwrem 1.0.5) shipped `.mlib` files built with Stata 18.
A Stata 17 user got `nwwebuse florentine` -> `<istmt>: 3499 nws_create() not found`, even from a clean install: Stata 17 lists the
library (`mata mlib query`, `mata describe using lnwcommands` work) but silently ignores its contents. The only trace is
`mata which nws_create()`: "(nws_create() in lnwcommands, compiled by Stata 18.0, is too new to be run by this version of Stata and so
was ignored)". The reverse is fine: Stata 18 reads libraries built by Stata 17. So build with the oldest supported Stata (currently 17).
`lib/build.do` of every package stops when `c(stata_version)` is higher than 17 (`NW_ALLOW_NEWER_STATA=1` overrides, for libraries that
are never released). The only reliable check of a release candidate is to run a
command in Stata 17 against the built library. The core has `_nwlibcheck.ado` (called by `unw_defs` and the commands that do not call it) which turns the
failure into a readable message with exit 3499. An OLD library in the user's PLUS folder (for example from a Sep 2026 install) shadows
the new one and gives r(3021) or other class errors; the message tells the user to `ado uninstall nwcommands` first.

## Attaching a covariate to an `eventtime()`-declared network needs `_nwnode`, not a fresh merge

After `nwset sender receiver, eventtime(t) name(netname)` declares an event network (found while
building the `socialevolution` example dataset, 2026-09-12), the dataset left in memory is **not**
the original sender/receiver/t rows anymore — it's one row per actor who appears in at least one
event, with columns `_nwnode` (the actor's own label) and `_nwinclude`. A `merge 1:1 label using
covariates.dta` fails outright (`variable label not found`) because there is no `label` variable to
merge on at that point; the actor identifier is `_nwnode`.

The fix is a rename-merge-rename:

```
rename _nwnode label
merge 1:1 label using covariates.dta, keep(master match) nogen
rename label _nwnode
```

This is unrelated to how covariates work on an already-`nwsave()`d panel dataset (`glasgow`, `s50`,
etc.), where attributes like `smoke1`/`alcohol1` are baked into the saved network file itself and
just show up as ordinary variables on load — no merge needed there at all. The rename-merge-rename
dance is specific to attaching a covariate *after the fact* onto a freshly `nwset`-declared event
network built from a plain, not-pre-declared dataset.

## `nwergm` MCMLE standard errors: the autocorrelation factor goes on the Monte Carlo error, not the information (fixed 2026-09-30)

`ErgmMCMLE()` (unw_ergm.do) estimates the Fisher information as `V = variance(samp)`, the covariance
of the statistics simulated at the final theta. It used to multiply `V`'s diagonal by the AR(p)
spectral inflation factors (`infl`) and then report `invsym(V)`. Inflating the *information*
shrinks every standard error by `sqrt(infl)`, and the worse the chain mixes, the larger `infl`
gets, so the SEs shrank most exactly where they should be widest. On the 5-node certification network
in `test_nwergm_mcmle.do` the chain mixes almost perfectly (`infl` about 1), so it passed and the
bug went unnoticed. On real models it was drastic. Checked against R `ergm` 4.12:

| model | nwergm before | nwergm after | R ergm |
|---|---|---|---|
| florentine `edges gwesp(.5) nodematch(seat)`, edges SE | .181 | .450 | .45-.48 |
| glasgow1 `edges mutual nodematch(smoke1)`, edges SE | .0067 | .199 | .206 |
| mesa `edges gwesp(.25) nodematch(grade race)`, edges SE | .0012 | .176 | .155 |

Now `vcov = Vinv + Vinv*(S/n)*Vinv` with `S = D*V*D`, `D = diag(sqrt(infl))`: the model variance plus
the MCMC error of the estimate, as R `ergm` reports by default. **Lesson:** a certification test on a
network where a correction factor is about 1 cannot detect that the factor is applied in the wrong
place. Validate variance code on at least one sticky, realistic chain.

## `nwergm` node-attribute terms silently mis-read string variables (fixed 2026-09-30)

Every node-attribute term reads its variable with Mata's `st_data()`, which returns missing values
for a string variable, with no error. For `nodematch()`, missing == missing for every pair, so the
term became an exact copy of `edges` (coefficient 0, a "rank k-1 of k" warning every iteration,
and a meaningless fit). All 32 attribute-read sites (estimation and `simulate`) now go through
`_nwergm_numvar`, which stops with r(109) and suggests `encode`. Proper string support (with
readable level names in `nodefactor`/`nodemix` coefficient names) would be a feature, not a fix.

## `lib/build.do` and `deploy_nw_build.do` hardcode the checkout path

Both `cd` into a fixed checkout of nwcommands by absolute path. Run from a git
worktree or any other copy, they silently rebuild the *main checkout's* mlib instead of the one
you are working on. From a worktree, build with a copy of `lib/build.do` whose paths point at the
worktree.

## `nwergm` estat mcmcdiag ESS was overstated; estat gof chains too short (changed 2026-10-01)

`estat mcmcdiag` computed ESS as n(1-rho1)/(1+rho1), which assumes geometric decay of the
autocorrelation. ERGM chains on sparse networks decay much more slowly (Faux Mesa High: lag-1 0.86,
lag-10 still 0.62), so ESS was overstated severalfold (472-539 reported, 262-318 true). It is now
coda's `effectiveSize()`, n*var(x)/spectrum0.ar(x) via `ergm_spec0_scalar()`, and is returned as
`r(ess)` (checked against coda in `cscripts/test_nwergm_ess.do`). `estat gof` used a fixed
3000/50 burn-in/interval and 50 draws regardless of the fit; on slowly mixing models its simulated
averages then drifted with the seed (mean degree 2.25-2.41 vs observed 1.98). Defaults now follow
R's `gof.ergm()`: 100 draws and the fit's `e(mcmc_burnin)`/`e(mcmc_interval_final)`. Even so, such
models vary from seed to seed in R too (same theta: mean degree 1.97-2.12 over 4 seeds).

## A stale installed plugin in PLUS shadows the repo's freshly built native plugin

`findfile()` finds `saom_sim_macos.plugin` (and the other native plugins) in the user's
`~/Library/Application Support/Stata/ado/plus/s/` ahead of `lib/plugins/<platform>/`. After
`make macos-saom_sim` a Stata test can keep running the OLD binary. Don't overwrite the user's
installed copy; copy the new plugin into a scratch dir and `adopath ++ <that dir>` at the top of the
test do-file. `lib/plugins/unix` and `lib/plugins/windows` are built by CI and are stale locally
until it runs.

## A Mata `external` declaration CREATES the external

`external real scalar x` at the top of a function creates `x` (missing) if it does not exist, so a following `findexternal("x") == NULL` test is never true. To test for an optional
external use `pointer(real scalar) scalar p; p = findexternal("x")` without a declaration. (2026-10-23: `SaomBatchSlotTag()` declared `__saom_bslot`, returned "." and every
batch setup sent `BATCHSETUP.|...`, which the plugin sent to its legacy parser: the whole co-evolution suite hung at 100% CPU.) A struct used in a function must be defined EARLIER in the file.

## Copying a rebuilt plugin over a loaded one kills Stata with no message (macOS)

Symptom: `cp new.plugin scratch/lib/plugins/macos/saom_sim_macos.plugin` over an existing copy, then the next
Stata run simply ends in the middle of a command - no error, no `end of do-file` in the log. The crash report
in `~/Library/Logs/DiagnosticReports/StataBE-*.ips` says `SIGKILL (Code Signature Invalid)`.
Cause: macOS caches the code signature of the file; overwriting it in place leaves a stale signature.
Fix: `rm` the old file first, then `cp` (or `cp` to a new name and `mv`). Applies to every scratch directory used for testing.
This is a deliberate
divergence, decided 2026-10-01: the RSiena default looks like a bug (introduced in 1.6.1, commit
1155e31, which moved only outPop/inAct to default 1 and left outPop.c, outPopSqrt, outPopMore,
outPopSqrtMore, outPopThreshold, inAct.c, inActSqrt at 0) and was reported as
https://github.com/stocnet/rsiena/issues/151. Do NOT "fix" nwsaom to match RSiena's default; when
validating against RSiena, set parameter = 1 for these effects. Revisit if the issue is resolved.

## Mata functions and programs defined inside an .ado file are private to that file

`mata: nwergm_estat_bridge_from_netobj(...)` called from a *different* .ado file fails with "not found" (3499): functions
(and `program`s) defined in an .ado are namespaced `file.name` and only callable from programs of the same file. Anything two
helper files need (observed-network bridge, summary functions) belongs in `unw_ergm.do` (the Mata library), as
`ergm_bridge_obs()`. Likewise `estat gof` plots call `_nwergm_gofplot`, a file of its own.

## Stata `syntax` flag options that start with "no" lose the prefix

`syntax [, NOMPLECHECK]` creates the local `mplecheck`, not `nomplecheck`; testing `"`nomplecheck'" == ""` is then always true.
Use a string option (`mplecheck(on|off)`) or a name that does not start with "no".

## R ergm 4.12.0 and the development 4.13 differ in `spectrum0.mvar()` (mcmc.diagnostics, Hotelling tests)

4.12.0 fits a multivariate Yule-Walker AR (`ar()`), 4.13 an OLS VAR (`fit_var_ols_multi`); the Hotelling omnibus p-values and the
joint Geweke p-value differ in the 2nd-3rd digit between the two. `unw_ergm.do` follows 4.12.0 (`ergm_spec0_mvar()`, checked to 1e-8
against 4.12.0 on a fixed sample in `cscripts/test_nwergm_est.do`). Also: in 4.12.0 `MPLE.type="penalized"` stops with "'length = 3' in
coercion to 'logical(1)'" (R >= 4.3); fixed in 4.13 (`anyNA(start)`), which `ergm_pen_glm()` reproduces.

## `nwergm ... , simulate` must be recognised before the comma

`nwergm simulate, nsim(5)` has `simulate,` as its first blank-delimited token; the dispatcher compares the first token parsed with
`parse(" ,")`. Testing `"`1'" == "simulate"` never matched when a comma follows directly.


## Operators: R ergm 4.12.0 builds the symmetrized network of `Symmetrize(rule="weak")` without the reciprocated pairs when it starts a fit (found 2026-11-01)

`summary(nw ~ Symmetrize(~triangle+kstar(2), rule="weak"))` is right, because R adds the arcs one by one through the update function. `ergm()` and
`ergmMPLE()` start from the observed network, and the auxiliary network is then filled with the initialisation macro `__undir_net_totoggle`, which for the rule
`weak` is "toggle unless the reverse arc exists": every reciprocated dyad is missing from the symmetrized network the MPLE change statistics are computed on
(108 of 182 change statistics differed from brute-force differences of `summary()` on a 14-node directed network; the rules strong, upper, lower agree exactly).
nwergm computes the exact change statistics, so its `rule(weak)` MPLE equals R's only on a network without reciprocated ties. `cscripts/test_nwergm_ops.do`
therefore compares `rule(weak)` on networks with reciprocated ties with a pseudolikelihood fitted to R's own `summary()` differences (generator `dev/gen_test_ops.R`, `brute = TRUE`),
and on a network without reciprocated ties with `ergm(estimate = "MPLE")` itself. Do not "fix" nwergm to reproduce R's initial network.

## R computes `Prod()` statistics as `Exp(Sum(Log))` with log(0) = -1/sqrt(eps); its own summary() is only exact to about 1e-8

Built up edge by edge from the empty network, the statistic passes through values of about 6.7e7 and loses 8 digits (mesa: 522.48718785 in R, exactly 522.48719458 = (3491*659*62)^(1/3)
in nwergm). The Prod rows of `test_nwergm_ops.do` use the tolerance 1e-6 for the statistics for this reason; the MPLE coefficients agree to 1e-5.

## An ado-file's other programs are private to that file

`_nwergm_numvar` is defined at the end of `nwergm.ado` and cannot be called from `_nwergm_ops.ado` ("command _nwergm_numvar is unrecognized"), although it works inside `nwergm`.
A helper that several files need has to be a file of its own, or be repeated (the operators check numeric attributes with their own few lines).

## Mata at the command line cannot copy class instances

`mata: B = A` for a class instance A fails with "transmorphic = class not allowed", and `class T scalar x` is not accepted as a declaration there. Inside a function `b = a`
copies the instance (value semantics, the pointers inside are shared), and an argument written `*p` is passed by reference. `unw_ergm.do` therefore has `ergm_ops_copyM/copyG`
(typed arguments) for the places where `_nwergm_ops.ado` has to save and restore `__nwergm_last_M` and `__nwergm_last_G` around a model-building call of `nwergm`.
Also: `template` is a reserved word in Mata, and `mata:` blocks cannot be nested in a `forvalues` loop of a do-file (the batch run stops with --Break--): repeat the statements.

## The operators run in the native plugin only; a changed plugin has to be rebuilt for every platform

`native/ergm_mcmc.c` now evaluates composite columns and derived networks (`TERMCODE_COMP`, contexts 1-4). The macOS plugin in `lib/plugins/macos` was rebuilt here;
`lib/plugins/unix` and `lib/plugins/windows` have to be rebuilt on a Linux and a Windows host (`make -C native unix`; Windows: see native/Makefile) before a release.

## `seed()` did not reproduce a fit across sessions: the neighbor order of the core is not stable (fixed 2026-10-24)

`nwergm ..., seed(1)` draws the plugin's RNG seed from Mata's `runiform()` right after `set seed`, so the
stream was always deterministic. The fit still differed between do-files (`edges` -3.375 vs -3.325 on Lazega
with the same data and seed) because the starting network is built with `G.toggle()` in the order of
`netobj->neighbors(i)`, and the core returns the neighbors of a node in a different order once another
network has been loaded in the session. The MCMC proposal picks "the k-th edge" of that edge list, so the
chain changed. The bridge functions (`ergm_bridge_from_netobj`, the copy in `nwergm_estat.ado`,
`ergm_bridge_obs`, `ergm_netobj_to_graph`) now sort the neighbors. Found by printing the plugin argument
string (identical seed and theta) and a checksum of the edge list (different). **Lesson:** when a seeded
stochastic fit differs, compare the inputs of the sampler (edge order), not only the seed. Test:
`test_nwergm_seedrepro`.

## `mata mlib index` does not persist: a library installed by net install can be missing from a session's Mata library list

Stata builds its list of Mata libraries (.mlib) once, early in a session; `mata mlib index` rebuilds it for the running session only
and nothing is saved. A library that `net install` put into PLUS/l/ can be absent from the list (`mata mlib query` shows `lnwcommands`
but not `lnwergm`). The first Mata call then stops with r(3499) "<function>() not found", and a Mata block that mentions a class of
the library stops the whole ado file with r(3000) "class ... undefined (error occurred while loading ...)". Running `mata mlib index`
by hand "fixes" it for that session only, which hid the bug in every manual test.
- Every entry program starts with `_nwergm_libcheck` (which runs `mata mlib index` once when a library function is not visible); do not
  call Mata before it.
- A **file-scope** `mata:` block in an .ado file is compiled when the file is auto-loaded, i.e. before any program of the file runs:
  `_nwergm_libcheck` is therefore also called at file scope (`capture quietly ...`) in front of such a block.
- Reproduce: `SMOKE_STALE=1 tools/smoke_fresh_install.sh <core> <models>` in the core repo builds exactly this state (the session's Mata
  index is made while only the core library is visible). Without `SMOKE_STALE` a plain new session usually finds all libraries,
  which is why a simple "install, restart, run" test passes.

## The default of `mcmcburnin()` is derived from `mcmcinterval()` (R: `MCMLE.burnin = MCMLE.interval * 16`)

In `nwergm.ado` the syntax line declares `MCMCBURNIN(integer -1)`: -1 means "not given", and the program then sets
`mcmcburnin = 16 * mcmcinterval` (same in `nwergm simulate`). So the burn-in default is 16384 only while the interval is
1024; `mcmcinterval(100)` alone gives a burn-in of 1600. Do not put a literal number back into the syntax line, and do
not read `mcmcburnin` before the derivation line right after `set more off`. The dialog hints, `nwergm.sthlp` and
`cscripts/test_nwergm_rdefaults.do` state the defaults; change all four together. The old (pre-1.2.0) fast settings are
`mcmcburnin(3000) mcmcinterval(50)`; tests that need a small, quick chain name their MCMC options explicitly.

## `nwset ... edgelist` makes a DIRECTED network unless you say `undirected` (benchmarks and loaders)

`nwset ego alter value, edgelist name(x)` with an edge list that holds each undirected edge once (upper triangle) creates a directed network. In the
timing scripts of the SJ article (`rcheck/bench_nwergm.do`, 2026-10-26) the undirected benchmark networks (100-node `gwesp`, 500-node, 1000-node sparse
`gwesp+gwnsp`) were therefore fitted as directed networks (`gwesp` then means OTP, the model is a different one), while R fitted the undirected model:
the "74.5 s" of the sparse model is the directed model; the undirected one takes about 18 s in 1.2.3. Always pass `directed` or `undirected` in a loader
and check `e(directed)` and `e(ties)` of the first fit against R.

## The native plugin publishes its generation; Mata sizes the frame from it (speed130)

`ergm_mcmc` sets the Stata scalar `__ergm_native_gen` on every call (2 since the speed work). With generation 2 the sampler writes the final network only if it
fits the frame it was given (`SF_nobs()`) and otherwise just reports `__ergm_native_nties_out`; `ErgmNativeSampleCore()` then enlarges the frame and repeats the
call (same seed, same result). A plugin of generation 1 (1.2.3 and earlier, or the first call of a session) is given one row per dyad as before, so an old
binary next to new Mata code is correct, only slower. Traps: `st_numscalar()` of a scalar that does not exist returns an empty matrix, not a missing value
(`gen < .` then fails with 3200 conformability); a plugin binary is only replaced after `rm` (macOS code-signature kill); the Linux and Windows binaries
change only after a push (CI), so test with the old binary too (`git show <tag>:lib/plugins/macos/ergm_mcmc_macos.plugin`).

## G is stale while native runs hand the network on as a tie list

In the adaptive MCMLE loop and in the bridge sampling (carry) the network travels between native runs as a plain tie list (`tiesin`/`tiesout` of
`ErgmNativeSampleCore()`); the Mata `ErgmGraph` (asarray adjacency, about 45 ms to rebuild for 1000 nodes and 6000 ties) is rebuilt once at the end by
`ergm_graph_load_ties()`. Code inside those loops must not read `G` (full statistics are carried as the last row of the previous sample instead). An error
in the middle leaves `G` out of date; the next `nwergm` call builds a new graph anyway.

## Plugin: the GW kernel table must survive `ops_free()`

`gw_kernel()` reads a table of the kernel for the counts 0..n+1 (built with the same expression as before, so results are bit-identical). The table is created
per decay value and released by the next call's `gwk_reset()`. `ops_free()` runs in the middle of the setup of every call; when it also reset the table, the
kernel silently fell back to `pow()`/`exp()` for every proposal (25% slower, no error). Profile with `sample <pid> 5` while a long run is going: `pow` and `exp`
near the top of `libsystem_m` mean the table is not in use.

## `ergm_mple_irls()` declined large designs because of an absolute 1e-9 check

The check "the log-likelihood must not decrease" used an absolute 1e-9; for 500,000 or more dyads the rounding noise of the sum is larger than that, the
function returned 0 and `nwergm` fitted the MPLE with Stata's `logit` on a dataset of all dyads (1.3 s for 1000 nodes). The check is relative now, and a design
with few distinct rows is compressed (`ergm_mple_compress()`, weighted likelihood; `uniqrows()` takes 0.17 s for 1,000,000 rows).

## Fits with the adaptive sample are as noisy as R's

With the target effective size 64 the coefficients scatter between seeds like those of R (about 0.03-0.05 standard errors at the Monte Carlo level), so a test
that compares one seed to an R value needs a tolerance of about 0.3 standard errors. Tests of fixed-size behaviour (`test_nwergm_ess`, `_estat`, `_rdefaults`) use
`mcmleeffectivesize(0)`.

## Mata `symeigensystem()` returns missing values for a matrix whose eigenvalues are all equal

Found while porting R's tolerance-region test (`ergm_ellipsoid_mahalanobis()`): `U^(-1/2) W U^(-1/2)` was a multiple of the identity (the tolerance matrix is a multiple of the
covariance matrix), and `symeigensystem()` returned all-missing eigenvalues for it even though the input was symmetric and finite (rounding noise in the off-diagonal, about 1e-16).
`eigenvalues()` (general matrix, complex result) works; take `Re()`. Also: `symeigensystem(A, X, L)` needs `X` and `L` to exist when called from an interactive `mata:` block, and in a
function `{ stmt; continue }` on one line is a syntax error (use separate lines).

## `nwinstall, buildmata(nwergm)` compiles the source files listed in the core (2026-11-03)

The user-side rebuild of lnwergm.mlib lives in the core (`nwinstall_buildmata.ado`, table `nwinstall_buildmata_tab`): it lists the source files of this package, the library names and the `mata mlib add` patterns copied from `lib/build.do`. If this package gets a new Mata source file (as nwsaom did with `unw_saom_struct.do`, included by `unw_saom.do`) or another library, the table must change, or the rebuild fails with "file ... not found" (r(601)) or leaves functions out. The sources fetched are those on `main`.

## Node i of an ErgmGraph is node i of the network object, whose names need not be n1, n2, ... (2026-11-06)

`ergm_bridge_obs()` and `ergm_bridge_from_netobj()` copy a network into an `ErgmGraph` by its internal node index. A network made from an edge list or loaded from a `.nwdta` file can store its nodes in another order than n1, n2, ... (lazega: n1, n10, n11, ..., n19, n2, ...). Any network written back with `nwset, mat()` must therefore get the names with `labs()` from `netobj->get_nodenames()`; without them it is named n1, n2, ... by position and node-level results are attached to the wrong nodes (`nwergm simulate` up to 1.3.6). `nwset, labsfromvar()` does not help: with `mat()` it falls back to the default names. Test node-level results with lazega, never only with networks whose names are already in natural order. `cscripts/test_nwergm_simnames.do`.

## The model of the last fit lives in fixed-name Mata objects (2026-11-12)

`estat gof`, `nwergm simulate` (from a fit) and `predict` read `__nwergm_last_M` / `__nwergm_last_G`, which every
`nwergm` call rebuilds. `nwergm` therefore runs a fit as `_nwergm_fit` inside `capture noisily` after saving those
objects (`_nwergm_hold save`, copies via `ergm_ops_copyM/G()`), restores them when the fit is refused or after
`nwergm simulate` from a given model, and drops the copy after a successful fit. Every successful fit stores a tag
in `e(fittag)` and in the Mata string `__nwergm_last_tag`; the postestimation commands refuse (r(498)) when they
differ (for example after `estimates restore` of an earlier fit). Operator sub-models (`submodel()`) bypass the hold;
`_nwergm_ops` keeps its own copies.
The `capture` calls inside the hold leave `_rc` non-zero, and many tests do `qui nwergm ...` then
`assert _rc == 0`: `_nwergm_hold` therefore ends with `capture confirm number 0` (body in `_nwergm_hold_body`,
because the body exits early).

## `estat gof` must put the fit's network back

`ergm_gof_run()` runs the chain on `__nwergm_last_G` itself; `_nwergm_gof.ado` saves its tie list before and
restores it with `ergm_graph_set_ties()` afterwards (as `_nwergm_simfit` does). Without that, a second `estat gof`
with the same seed started from the last gof draw and gave other tables.

## Geometrically weighted kernel: use the stable form

`exp(d)*(1-(1-exp(-d))^k)` cancels from a decay of about 30 and is exactly 0 from about 37. `gw_kernel()` (Mata) and
`gw_kernel_raw()` (plugin) compute `-exp(d)*expm1(k*log1mexp(d))`. Change both together.

## Mata `_error("long text")` loses the message (r(3300))

`_error()` fails itself with r(3300) when the text is longer than about 110 characters. Use `errprintf()` and
`exit(rc)`.

## Mata `select()` of a 1 x 1 matrix with a zero selector gives 0 x 0

`select(u, keep)` with `u` 1 x 1 and `keep` 0 returns a 0 x 0 matrix, not a 0 x 1 column vector; functions declared
to return a colvector then fail with r(3203). `_ergm_cov_pick()` returns `J(0, 1, .)` when no level is left.

## Curved MPLE: the first trust-region step follows the sign of LAPACK's eigenvector (found 2026-11-13)

The curved pseudolikelihood fit starts with the weight at 0, so the decay column of the Jacobian is 0 and the Hessian has an exact zero
eigenvalue; R's `trust` then takes its "hard case" step along that eigenvector, whose sign is whatever `eigen()` (LAPACK) returns. For a
2 x 2 problem (two estimated parameters, e.g. `offset(edges)` + `gwesp(fixed=FALSE)`) LAPACK returns it with its largest entry negative
(R: `eigen(diag(c(a, 0)))` gives `(0, -1)`), for 3 x 3 and larger positive. The step direction decides where the trust region ends on a
flat likelihood (decay 0.96 up instead of down gave weight 0.2187 instead of R's 0.2500). `ErgmCurvedMPLEFit()` and `curved_mple_fit_c()`
flip the vector for n = 2. Offsets of a curved model live in `ErgmModel.thfixed/thfixedvalue` (theta space), not in `isfixed`; the plugin
reads them from the scalars `__ergm_native_curved_fix<k>` and confirms with `__ergm_native_curved_fixok`, without which Mata fits. Test:
`cscripts/test_nwergm_offsetcurved.do`.

## Log-likelihood with an offset on a dyad-dependent term differs from R (open, 2026-11-13)

`edges + offset(gwesp(0.5, fixed=TRUE))` on flomarriage: R 4.12.0 reports -54.27 after MCMLE, nwergm -55.12 (MC s.e. 0.07); the MPLE
pseudolikelihoods agree. nwergm's value is the plausible one (the unconstrained fit has -54.00 and the offset lies 1.7 s.e. from its
estimate), so R's bridge from the dyad-independent submodel seems to mishandle the offset. Not changed; check before "fixing".

## Stata's `syntax` reports a repeated option as "option X() not allowed"

`nwergm net, edges edgecov(a) edgecov(b)` stopped (since the repeat support below, edgecov repeats are joined; the message stays for the options that cannot be repeated) with "option edgecov() not allowed", which reads as if the term did not exist (a reader of the book was told to add "a second edgecov()"). `syntax` rejects any option given twice with that message. Since 1.5.11 `nwergm` first calls `_nwergm_dupopt`, which scans the top-level options (not names inside `structural()` or other parentheses) and stops with r(198) and "Give it once and list the networks in it: edgecov(a b)". Several networks or variables always go into one option.

## Bayesian ERGM (1.9.0): plugin mode 7, subprograms and draw storage

- The sampler is mode 7 of `ergm_mcmc.c` (`native/ergm_bayes.h`); its extra input goes through the Stata scalars `__eb_*` and matrices `__eb_par`, `__eb_prec`, `__eb_theta0`. The plugin generation is 6 (`ERGM_NATIVE_GEN`); a stale plugin would run mode 7 as an ordinary simulation, so `ErgmBayesRun` checks `__ergm_native_gen >= 6`. A rebuilt macOS plugin must be `rm`ed before it is copied over a loaded one.
- The plugin keeps global static state: chains cannot run in threads, they run in sequence in one call.
- Stata ado subprograms are private to their file: `_nwergm_bayes_split`, `_nwergm_bayes` and `_nwergm_bayes_display` live in `nwergm.ado` because they need `_nwergm_tabopts`; a separate ado file for them fails with "command ... is unrecognized".
- The draws do not fit in a Stata BE matrix. They live in the Mata external `__nwergm_bdraws` (chain-major) and in the frame `nwergm_bayes_draws`; `estat gof` and `estat posterior` read them from there. After `clear all` the external is gone and the frame is the only copy.
- `nodecov(wealth)` on the Florentine data mixes badly in the exchange algorithm (scale of the statistic); Bergm behaves the same. Rescale the covariate.
- Tests of this feature compare with R's Bergm in constants (two seeds of 20,000 iterations); the Monte Carlo error of ADS chains is larger than the summed ESS suggests, so tolerances are 2 to 4 times the naive Monte Carlo error.

## `nwergm ego`: programs of `nwergm.ado` are private to that file; `weight()` is not an option name

- Every program defined inside `nwergm.ado` (`_nwergm_fit`, `_nwergm_tabopts`, `_nwergm_seed`, ...) is namespaced to that file (`program dir` shows `nwergm._nwergm_tabopts`): a separate `.ado` file cannot call it ("command _nwergm_tabopts is unrecognized"). The ego programs (`_nwergm_ego`, `_nwergm_egodisplay`) therefore live in `nwergm.ado`; `_nwergm_egogof.ado` only uses programs of its own file and the stand-alone helpers.
- An option called `weight()` in a `syntax` line makes `marksample` fail with "invalid syntax" (it reads the local `weight` as the weight type). The ego option is `weights()`.
- The target statistics of an ego fit are handed to `ErgmMCMLE()` in the external Mata vector `ergm_target`; `_nwergm_fit` drops it at its start so that a refused ego call cannot leak it into the next ordinary fit. Do not set it elsewhere.
- Reference values of ergm.ego depend on R's rounding: the pseudopopulation has round(N w_i / sum w) copies of ego i, and R rounds halves to the even number (2.5 -> 2), Mata's `round()` to the larger (3). `ergm_ego_reps()` does it R's way; with 400 equally weighted egos and N = 1000 this gives 800 nodes in R and here.
- The standard errors of an ego fit have Monte Carlo noise of about 10 percent from the information matrix (the covariance of the sampled statistics), in R as here, so tests compare them within a factor.

## Curved (free-decay) terms: the block width of a SAMPLING estimator must be the full range, not the observed maximum (fixed in 1.10.0)

- `gwespfree()`, `gwdspfree()`, `gwnspfree()` (and `bgwdspfree1/2()`) register the raw counts esp(1), ..., esp(k) as the statistics of the model, and the plugin drops a count above k silently. k from the observed network (`ergm_graph_max_shared_partners() + 1`, the directed variants, `_bx_maxsp()`) is exact for the pseudolikelihood only: a simulated network has dyads with more shared partners, so MCMLE, Bayes, CD and SA need k = nodes - 2 (nodes - 1 for degree terms, other mode size for two-mode terms). Releases 1.0.0 to 1.8.1 had the narrow k for MCMLE. In `nwergm.ado` the rule is `if "`method'" != "mple"` right after the observed bound; keep it when adding a curved term.
- R's `gwesp(fixed=FALSE)` uses min(cutoff, nodes - 2) counts with cutoff = 30 and STOPS with an error when the observed or a simulated count exceeds the cutoff (esp: shared partners of an edge; dsp, nsp: of a dyad; degree: of a node; the count must be above, equal is fine). nwergm does the same with `gwcutoff(#)` (default 30): `td.cutoff` (ErgmTermData) is set in `nwergm.ado` (`_nwergm_gwcut`, `_nwergm_bip_curved`) and `ErgmNativeSetup()` passes it as slot parameter p2 of the count terms (bipartite dsp: mode + 4 * cutoff); `change_term()` in the plugin arms the last count of the block (`g_cut_cur`), `ind_kernel()` / `degree_change_at()` record a count above it and the sampler returns 498 with the message (plugin generation 7). The observed network is checked in `_nwergm_gwcut` (`ergm_gwcut_obsmax()`). Without the native sampler nothing enforces the cutoff, so `nwergm.ado` refuses a cutoff below nodes - 2 there. A new curved term must set `td.cutoff` or its counts above the block are dropped silently.
- How it was found and how to check: a free decay fitted with `offset(gwesp_decay a)` must reproduce the fixed-decay `gwesp(a)` fit draw for draw (the curved block then is a weighted sum with the same statistic); on a 7-node network every graph can be enumerated (`cscripts/test_nwergm_curvedwidth.do`). Florentine free-decay fits end at a decay of 0 in R and here, where the width does not matter, so they cannot show the bug.


## A curved fit (gwespfree etc.) stops with r(498) for some seeds: this is degeneracy, not a sampler bug (checked 2026-11-20)

- `nwergm mesa, edges nodematch(grade racen) gwespfree(.25) seed(3)` ends with "Term gwespfree has encountered a network for which the number of shared partners on some edge (31) exceeded the cutoff of 30". It is raised by the fit, not by `estat gof`: `verbose` shows MCMLE iteration 12 moving the decay from about 1 to 10.7 (weight 0.79), a decay at which the simulated networks are clusters of triangles. `gwcutoff(35)` gives "(36)", `gwcutoff(100)` gives "(101)": the count follows the cutoff, so raising it only postpones the failure.
- R does the same: ergm 4.12.0 on faux.mesa.high (the same network) with `gwesp(.25, fixed = FALSE)` stops with "Term 'dgwesp' has encountered a network ... exceeded the cut-off setting of 30" for 10 of 17 seeds (1, 3, 6, 7, 10-14, 16), with cutoff 100 too, and with cutoff 203 with "Number of edges in a simulated network exceeds that in the observed by a factor of more than 20". nwergm fails for 9 of 20 seeds (3, 6, 8, 11, 12, 15, 17, 19, 20; the seed streams of the two programs are unrelated). Do not "fix" it by dropping the check (the cutoff check is part of matching R) and do not assume a seed that worked before 1.8.0 (when the check was added, plugin generation 7) still works: seed(3) of replication/stata/01_compare_estimates.do ran in 1.5.x because the cutoff was not enforced.
- What was done: the r(498) of the MCMLE of a curved fit now carries a paragraph saying what happened and what to try (fixed decay, another seed, larger mcmcsamplesize(), offset() on the decay). Test `test_nwergm_cutoffhint`. The default output of fits that succeed is unchanged.

## The default pictures of released plots must stay byte-identical (Stata Journal replication packs)

Two Stata Journal articles under review ship replication packs that call `estat gof, gof(odegree idegree distance) plot` and the Bayesian and MCMC plots. 1.10.0 drew exactly two panels (degree or in-degree, geodesic distance) on a one-mode network, whatever `gof()` asked for. The per-statistic panels of 1.11.0 therefore apply only where the old picture could not show the statistic (two-mode, `espartners`/`dspartners`/`triadcensus` outside the default set) or with `panels`; the old path is `__oldplot` in `_nwergm_gof.ado`. Titles of the old pictures go through `_nw_gfinish title ..., noblack` (no forced black, `size(medium)` as before). The forced `scheme(s2color)` of the Bayesian frame plots is also kept (changing it would change a picture under any other scheme; owner decision).
- Check: `cscripts/test_nwergm_plots.do` with `NWERGM_PLOT_REF` = a directory made by `cscripts/nwergm_plots_defaults.do` run with the released version after `cscript` (PNG bytes differ between a fresh and a used Stata process).
- `want` in `_nwergm_gof.ado` has a double blank after the model entry: compare lists with `itrim()`.
- Before 1.11.0 `estat gof, plot` after `nwergm ego` ended in r(3499) (`_nwergm_gofplot` takes Mata matrices, not Stata matrices); a quotation mark in an option rejected after ego ended in r(133) ({bf:} inside plain quotes).

## A model whose estimate does not exist: method(mple) and method(mcmle)

`e(mple_exists)` is 0 when the existence check of `mplecheck(on)` finds that the maximum pseudolikelihood estimate does not exist; with `method(mple)` that sets `e(converged)` = 0 (the fit is the pseudolikelihood itself). With `method(mcmle)` the pseudolikelihood is only the starting value (it goes through `logit`, which drops perfectly predicted terms, so the start is finite) and `e(mple_exists)` alone does not flag the fit. The maximum likelihood estimate is flagged separately: `e(mle_exists)` = 0, `e(converged)` = 0, a warning and no "MCMLE converged" when an observed statistic equals the minimum or the maximum of the final MCMC sample (no draw below it, or none above it). That is the sample form of R's `ergm.checkextreme.model()` ("at their smallest/greatest attainable values"), which compares the observed statistic with the declared minval/maxval of the term; nwergm has no per-term bounds. Zero triangles (`triangle`), no nodes with a covariate value (`nodecov`) and the like are caught; a separated model whose observed statistics lie inside the simulated ones (two groups, ties only inside: `edges nodematch`) is not, as in R. The check is skipped for curved terms, missing dyads, constraints and ego data. The flags are set where the results are posted: the `method(mple)` block and the MCMLE block of `_nwergm_fit` are separate (a Windows validation patch that set `e(converged)` only in the MCMLE block did nothing for `method(mple)`). A complete or empty network stops earlier with r(2000).

## `nwergm simulate` used the Mata sampler: native setup must run per draw's graph, and `nonative` is the old path

`nwergm_simulate` builds a fresh `ErgmGraph` per simulated network and used to call only `ns_native_setup()` (which enables the plug-in for `structural()` terms alone), because a plug-in call per draw was judged too expensive (harmonisation unit 83). That was wrong by two orders of magnitude: the sampler's cost per MC step in Mata dominates, the boundary costs milliseconds. It now calls `ErgmNativeSetup()` (a model the plug-in does not support silently stays on Mata). Option `nonative` restores the previous call, so a given `seed()` reproduces the networks of versions before this change; with the native sampler the same seed gives different (equally distributed) networks. What still dominates a native simulate with many draws is creating the networks (`nwset`, `drop _all`) per draw.

## A compiled helper that fills locals writes into the program that calls it

`nwf_syntax_named()` (and `nwf_syntax_current()`, `nwf_syntax_info()`) of the core set locals of the calling program when the name is found: `directed`, `valued`, `nodes`,
`selfloops`, `is2mode`, `istemporal`, `temporaltype`, `datasync`, `labs`, `__nwsx_info`. Inside a command that has options of the same names this overwrites them. In 1.15.2 and 1.16.0
`nwergm simulate` looked up the name of a draw with `capture mata: nwf_syntax_named(...)` before `nwdrop`; when the draw existed, `directed` was set, and every draw after the first of a repeated
`generate()` name was simulated as a directed network (undirected models: about half the edges, asymmetric matrices). Nothing failed and the first call was correct, which is why the simulate tests
(all calls with new names, or reuse only in directed models or with `output(stats)`) did not see it. Call such helpers only from a program of their own (`_nwergm_simexists`), which discards the locals,
and test repeated calls with the same `generate()` name for an undirected model, comparing the draws of the second call with those of the first.

## One syntax: options and structural() are rewritten into each other in `_nwergm_unify` (1.19.0)

`nwergm` rewrites the command text before anything reads it (hook at the top of `nwergm.ado`, helper `_nwergm_unify.ado`): option terms inside `structural()` become options, structural terms given as options
move into `structural()`. There is one code path, so the two forms give the same fit by construction. Traps: (1) the old options that exist with another argument style (`degree(1 2)`, `kstar()`, `mutual`,
`triangle`, ...) are NOT rerouted when written the old way, only when their arguments contain `name=value`; the option `degree(1 2)` names coefficients `degree_1`, the structural term `degree1` (unchanged since before);
a bare `mutual` inside `structural()` was the structural term until the next release (coefficient order and log-likelihood differed from the option, which allows the exact log-likelihood); since then it is the option. (2) Inside `structural()` a `gw*` term without
`fixed` is the curved term (R); the options `gwesp(.5)` are fixed. (3) The scanner reads only plain option text (names, parentheses, blanks); anything else (a top-level quote or symbol) leaves the call untouched and the old
messages appear. (4) Subcommands: `temporal`, `ergmito`, pooled `multi` are rewritten like `nwergm`; the word lists (`nterms()`, `L()` of `lterms()`, the lists of a joint `stergm`) are rewritten word by word (`_nwergm_unify_words`); `ego` accepts only its own terms; `valued` is not rewritten. `nwergm ergmito` cannot use structural terms that need the native sampler (error from the enumeration, as before). Probes that print a Stata command named `sh` do nothing (`sh` is the shell command): name test programs otherwise.

## ergm.multi 0.3.0: Layer() mis-places the ties of two-mode layers; gwb2dspL(0) is NaN (found 2026-12-08)

`Layer(la, lb, lc)` of bipartite networks gives a combined network (bipartite = sum of the first modes: the first modes of all layers come first, then the second modes) whose ties sit on the
wrong dyads (`summary(L ~ edges)` is far below the number of ties, ties join the first mode of one layer with the second mode of another; `L(~edges, ~la)` is 0), so every layer term of R
gives garbage. The reference script `cscripts/ref/multi_bip_ref.R` therefore builds the combined network with `Layer()`, deletes its ties and adds the ties of the layers on the dyads
(layer k: first-mode node (k-1)*n1+i, second-mode node K*n1+(k-1)*n2+j). With that network `b1dspL()` equals a brute-force count of the pairs with d shared partners in either order.
`gwb2dspL(0, fixed=TRUE)` returns NaN in R (0^0); nwergm gives the value 1 per pair with a shared partner. The MCMLE of `L(edges, ls(lc)) b1dspL(1, ls(la ; lb))` is degenerate in R (it ran for 15 minutes and ended with a coefficient of -9e29); the reference uses
`gwb2dspL(0.5)`, which converges in seconds.
In nwergm the union of two-mode layers is an ordinary undirected network of K*(n1+n2) nodes; the dyads within a mode are held out of every logical layer by the Layer context (`b1()` of the
operator; context column v[5] of the plugin), so they behave like the dyads between layers: inert, and counted in the log-likelihood correction of `nwergm multi`. The size of the first mode
travels in `p1` of the constituent (`nb1 * 65536 + path2 * 64 + ...`, ergm_layersp.h) and as the 12th number of `opnum` of the Mata term.


## Tripartite terms and the typed swap (integrated 2026-12-09 from the branch tripartite-1.5)

(1) `tpstarcov` and `tpcoloc` are native-only: term codes 1046 and 1047 in `native/ergm_struct.h` (the branch used 1041 and 1042, which `main` had meanwhile given to `transitiveties(attr=)` and `cyclicalties(attr=)`; renumbered at the merge).
The typed-swap proposal is `E6_TYPEDSWAP` = 38 in `native/ergm_mcmc_e6.h`. There is no plugin protocol number: the Mata side and the plugin travel together in one release.
(2) The typed swap keeps the degree of EVERY node (as R's `degrees` constraint does), not only the bounds of `bd`: the sample space is the set of networks with the observed degree sequence. A hand-made "exact" reference must enumerate that
space, not all networks with one agency and one club per player (`cscripts/ref/tripartite_ref.R` does it right; the first attempt did not and made the sampler look broken).
(3) `nwergm simulate` draws from the LAST fit, constraints included: a `method(mple)` fit of a drawn network in between replaces the model and the next draw is unconstrained. Refit before every pair of draws (the test does).
(4) The native CD sampler (`__ergm_native_cdsteps`) is used only for models with term codes 1046/1047; every other model keeps the Mata CD sampler and its numbers. Mata's `&` does not short-circuit: `cols(x) > 0 & x[1] != 0` fails on an empty `x`.
(5) The skipped MPLE (dyad-dependent constraint with `mcmle` or `cd`) must still return the values fixed by `init()` (partial init) and `offset()`; `__b_mple` is `isfixed :* fixedvalue` then, not zeros.
(6) MCMLE on the 39,200-network toy of the test overshoots at the third iteration with whole steps (`mcmlesteplength(1)`): the sample covariance of two discrete statistics is nearly singular. Half steps converge; the chain itself is exact.

## Terms given more than once: joined in `_nwergm_unify` (stage 2), split again in `_nwergm_cov`

`nodematch(a, diff) nodematch(b)` used to stop in `_nwergm_dupopt` because Stata's `syntax` takes each option once and every option has ONE shared set of suboptions. Now `_nwergm_unify` runs `_nwergm_rep_run` after its first pass: the repeats of a term listed in `_nwergm_rep_a()` / `_nwergm_rep_b()` become one option. Neighbouring repeats with the same suboptions are one piece (`nodecov(age seniority)`); pieces with different suboptions are joined with the marker ` @@ ` (`nodematch(gender, diff @@ office)`) and `_nwergm_cov` registers the pieces one after the other (`_nwergm_cov1` is the old body). Traps: (1) a macro with ` @@ ` reaches every reader of that option, so the marker is refused where another reader exists (`nwergm simulate`, `nodemix` of a two-mode network); the group-B terms (lists of numbers or networks) are only joined, never given a marker. (2) The fixed-decay gw terms now loop over the decays in the option (`gwesp(.3 .8)`; before, a second number gave "'.8' found where nothing expected"). (3) Order: terms are registered in the program's fixed order, as before; only the repeats of one term keep the order given, so a model that interleaves terms differs from R's formula order in the order of the coefficients, not in names or estimates. (4) Mata's `&` does not short-circuit: `j > 1 & tls[j-1]` stopped with r(3301) on the first element. (5) Exact duplicates are caught in `_nwergm_rep_run` by comparing items (numbers by value, `.3` and `0.3` are the same); a name clash from different forms is caught by `_nwergm_cov` against the coefficient names of the model so far.
