*! version 1.21.1  10dec2026 _nwergm_pluginhint: why the compiled plugin is not usable, and how to build it on this computer
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* _nwergm_pluginhint: displays nothing when the plugin file of this platform is found and loads. When it is missing, or exists but
* cannot be loaded (for example built against a newer C library than the computer has), it displays the reason (the system's own load
* error is quoted) and the advice to compile the plugin on this computer. Returns r(state): 0 plugin loads, 1 file not found,
* 2 file exists but cannot be loaded; r(msg) the system's message.
capture program drop _nwergm_pluginhint
program _nwergm_pluginhint, rclass
	syntax [, QUIet]
	local os = cond(c(os) == "Windows", "windows", cond(c(os) == "MacOSX" | substr(c(machine_type), 1, 3) == "Mac", "macos", "unix"))
	local fname ergm_mcmc_`os'.plugin
	local state 0
	local msg ""
	capture findfile `fname'
	if _rc local state 1
	else {
		local path `"`r(fn)'"'
		tempfile lg
		capture log close __nwergm_pl
		capture quietly log using `"`lg'"', text replace name(__nwergm_pl)
		capture program drop __nwergm_plchk
		capture noisily program __nwergm_plchk, plugin using(`"`path'"')
		local rc = _rc
		capture log close __nwergm_pl
		capture program drop __nwergm_plchk
		if `rc' != 0 & `rc' != 110 {
			local state 2
			// the system's message from the scratch log: lines joined, "> " marks the continuation of a long line
			mata: __ph_L = strtrim(cat(st_local("lg")))
			mata: __ph_L = select(__ph_L, (__ph_L :!= "") :& (substr(__ph_L, 1, 3) :!= "***") :& (substr(__ph_L, 1, 4) :!= "log:") :& (substr(__ph_L, 1, 7) :!= "capture") :& (substr(__ph_L, 1, 5) :!= "name:") :& (strpos(__ph_L, "opened on:") :== 0) :& (strpos(__ph_L, "__nwergm_plchk") :== 0))
			// a long log line is continued on the next line after "> ": those lines are glued to the one before
			mata: __ph_C = (substr(__ph_L, 1, 2) :== "> "); __ph_M = ""; for (__ph_i = 1; __ph_i <= rows(__ph_L); __ph_i++) __ph_M = __ph_M + (__ph_C[__ph_i] ? substr(__ph_L[__ph_i], 3, .) : (__ph_M == "" ? "" : " ") + __ph_L[__ph_i])
			mata: __ph_M = substr(__ph_M, 1, 300); st_local("msg", subinstr(subinstr(subinstr(subinstr(subinstr(__ph_M, char(123), "("), char(125), ")"), char(34), "'"), char(96), "'"), char(36), "S"))
			capture mata: mata drop __ph_L __ph_C __ph_M __ph_i
		}
	}
	return scalar state = `state'
	return local msg `"`msg'"'
	if "`quiet'" != "" exit
	if `state' == 1 {
		di as txt `"{p 0 0 2}The plugin file {bf:`fname'} was not found. Reinstall the package with {bf:net install nwergm, replace} or compile the plugin on this computer with {bf:nwinstall, buildplugin(nwergm)} (needs a C compiler: gcc and make on Linux; see {browse "https://nwcommands.org/nwergm/install/"}).{p_end}"'
	}
	else if `state' == 2 {
		local tail ""
		if `"`msg'"' != "" local tail " (`msg')"
		di as txt `"{p 0 0 2}The plugin file {bf:`fname'} exists but cannot be loaded on this computer`tail'. Compile the plugin on this computer with {bf:nwinstall, buildplugin(nwergm)} (needs a C compiler: gcc and make on Linux; see {browse "https://nwcommands.org/nwergm/install/"}).{p_end}"'
	}
end
