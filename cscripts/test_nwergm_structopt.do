* test_nwergm_structopt: a term that is an option of nwergm itself (gwesp(), nodematch()) given inside
* structural() is accepted since 1.19.0 (see test_nwergm_unify); the terms that exist only as options of
* simulate (no structural() form) and the structural terms keep their messages
cscript

* The core package nwcommands is found through the environment variable NWCORE (path of the core checkout).
local nwcore : env NWCORE
if `"`nwcore'"' == "" {
	di as error "set the environment variable NWCORE to the directory of the nwcommands (core) package"
	exit 198
}
adopath ++ `"`nwcore'"'
adopath ++ `"`c(pwd)'"'
quietly do `"`nwcore'/unw_core.do"'
do unw_ergm.do
set linesize 80
nwwebuse lazega, nwclear

* gwesp(.5) without fixed is the curved term of R; the string attribute office is encoded for the fit as for the option
nwergm lazega_adv, edges structural(gwesp(.5)) method(mple)
assert colnumb(e(b), "gwesp_decay") < .
nwergm lazega_adv, edges structural(twopath nodematch(office)) method(mple)
assert colnumb(e(b), "nodematch_office") < .
capture noisily nwergm lazega_adv, edges structural(degrangeto(2)) method(mple)
assert _rc == 198
nwergm lazega_adv, edges structural(twopath) method(mple)
assert colnumb(e(b), "twopath") < .
* the option itself, outside structural(), is what the message points to
nwergm lazega_adv, edges gwesp(.5) method(mple)
assert colnumb(e(b), "gwesp") < . | colnumb(e(b), "gwesp.fixed.0.5") < . | colsof(e(b)) == 2
di "PASS test_nwergm_structopt"
