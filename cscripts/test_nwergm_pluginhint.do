* The message about an unusable plugin (_nwergm_pluginhint, used by _nwergm_slowwarn and the errors for models that need the plugin):
*  (a) the plugin of this tree loads            -> state 0, nothing displayed;
*  (b) no plugin on the adopath                 -> state 1, advice to compile with nwinstall, buildplugin(nwergm) and the install page;
*  (c) a file that is not a plugin              -> state 2, the system's own load error is quoted, same advice;
*  (d) the warning before a Mata-sampler run carries the same advice in cases (b) and (c).
* Work from the repository root with lib/plugins/<platform> on the adopath (cscripts/run_tests.sh does that).
clear all
local root `"`c(pwd)'"'
local os = cond(c(os) == "Windows", "windows", cond(c(os) == "MacOSX" | substr(c(machine_type), 1, 3) == "Mac", "macos", "unix"))
local pname ergm_mcmc_`os'.plugin
capture program drop _nwergm_pluginhint
capture program drop _nwergm_slowwarn

program define __chk_txt
	args cmd
	tempfile lg
	quietly log using `"`lg'"', text replace name(__chktxt)
	capture noisily `cmd'
	quietly log close __chktxt
	tempname fh
	local txt ""
	file open `fh' using `"`lg'"', read text
	file read `fh' line
	while r(eof) == 0 {
		local txt `"`txt' `macval(line)'"'
		file read `fh' line
	}
	file close `fh'
	c_local __txt `"`txt'"'
end

* (c) a file that is no plugin (first: Stata keeps a plugin of the same file name once it was loaded in the session, so the loadable file comes after)
quietly _nwergm_slowwarn "x" "fit"
tempfile __scx
local sc `"`__scx'_d"'
capture mkdir `"`sc'"'
file open fh using `"`sc'/`pname'"', write text replace
file write fh "this is not a plugin" _n
file close fh
adopath ++ `"`sc'"'
_nwergm_pluginhint, quiet
assert r(state) == 2
assert `"`r(msg)'"' != ""
__chk_txt "_nwergm_pluginhint"
assert strpos(`"`__txt'"', "exists but cannot be loaded") > 0
assert strpos(`"`__txt'"', "nwinstall, buildplugin(nwergm)") > 0
assert strpos(`"`__txt'"', "https://nwcommands.org/nwergm/install/") > 0
__chk_txt `"_nwergm_slowwarn "this fit" """'
assert strpos(`"`__txt'"', "cannot be loaded") > 0
assert strpos(`"`__txt'"', "nwinstall, buildplugin(nwergm)") > 0
di as text "  PASS: (c) unloadable plugin: the system message is quoted, the advice and the warning carry buildplugin"
capture adopath - `"`sc'"'
erase `"`sc'/`pname'"'

* (a)  (both programs are loaded here, before the adopath is changed)
capture findfile `pname'
if _rc {
	di as text "  note: no plugin of this platform in the tree, case (a) skipped"
}
else {
	_nwergm_pluginhint
	assert r(state) == 0
	di as text "  PASS: (a) the plugin of the tree loads, state 0"
}

* (b) no plugin anywhere
foreach __sub in macos unix windows {
	foreach __sep in "/" "\" {
		capture adopath - `"`root'`__sep'lib`__sep'plugins`__sep'`__sub'"'
	}
}
capture adopath - `"`root'"'
capture findfile `pname'
if !_rc {
	di as text "  note: the plugin is still found on the adopath (`r(fn)'); cases (b) and (d, missing) skipped"
}
else {
	__chk_txt "_nwergm_pluginhint"
	assert strpos(`"`__txt'"', "was not found") > 0
	assert strpos(`"`__txt'"', "nwinstall, buildplugin(nwergm)") > 0
	assert strpos(`"`__txt'"', "https://nwcommands.org/nwergm/install/") > 0
	_nwergm_pluginhint, quiet
	assert r(state) == 1
	__chk_txt `"_nwergm_slowwarn "this fit" """'
	assert strpos(`"`__txt'"', "nwinstall, buildplugin(nwergm)") > 0
	di as text "  PASS: (b) missing plugin: advice with buildplugin and the install page; the slow-run warning carries it"
}

di "test_nwergm_pluginhint: ALL OK"
