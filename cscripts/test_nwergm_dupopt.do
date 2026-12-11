* test_nwergm_dupopt: an option that cannot be given twice (gwespfree(), hamweight(), ...) stops with a clear message; edgecov() given
* twice is one list; one edgecov() with several networks equals the fit it describes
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
* the output of a failing command, all lines joined, in a local of the caller
capture program drop _t_msg
program define _t_msg
	args lname
	gettoken lname 0 : 0
	tempfile lg
	quietly log using `"`lg'"', text replace name(_tdo)
	capture noisily `0'
	local rc = _rc
	quietly log close _tdo
	tempname fh
	local all ""
	file open `fh' using `"`lg'"', read text
	file read `fh' line
	while r(eof) == 0 {
		local all `"`all' `macval(line)'"'
		file read `fh' line
	}
	file close `fh'
	c_local `lname' `"`all'"'
	c_local rc `rc'
end
* 1. edgecov() twice is joined into one option (terms that may be repeated: see test_nwergm_repeat)
nwergm lazega_adv, edges edgecov(lazega_fr) edgecov(lazega_cow) method(mple)
matrix b0 = e(b)
nwergm lazega_adv, edges edgecov(lazega_fr lazega_cow) method(mple)
assert mreldif(e(b), b0) == 0
local names : colnames e(b)
assert "`names'" == "edges edgecov_lazega_fr edgecov_lazega_cow"
di as text "PASS: edgecov() twice equals edgecov(lazega_fr lazega_cow)"
* 2. an option that cannot be repeated names the one-option form or says to give it once
_t_msg out nwergm lazega_adv, edges gwespfree(.3) gwespfree(.8) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "gwespfree() is given more than once")
assert !strpos(`"`out'"', "not allowed")
_t_msg out nwergm lazega_adv, edges hamweight(lazega_fr) hamweight(lazega_cow) method(mple)
assert `rc' == 198
assert strpos(`"`out'"', "hamweight() is given more than once")
assert strpos(`"`out'"', "hamweight(lazega_fr lazega_cow)")
di as text "PASS: options that cannot be repeated"
* 3. a repeated option with suboptions is accepted
nwergm lazega_adv, edges nodefactor(seniority, levels(1)) nodefactor(age, levels(2)) method(mple)
di as text "PASS: repeated options with suboptions"
* 4. names inside an option (structural(), operators()) are not counted, nor are options given once
_t_msg out nwergm lazega_adv, edges nodecov(seniority) edgecov(lazega_fr) method(mple)
assert `rc' == 0
_t_msg out nwergm lazega_adv, edges structural(gwesp(.5, fixed)) edgecov(lazega_fr) method(mple)
assert !strpos(`"`out'"', "given more than once")
di as text "PASS: no false alarms"
