*! version 1.22.0  12dec2026 _nwergm_slowwarn: warning line before a long run on the Mata fallback sampler
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
* _nwergm_slowwarn: one warning line before a long computation that runs on the Mata fallback sampler (the
* compiled plugin is missing for the platform, option nonative, or the model is outside the plugin's capacity).
* The Mata sampler is orders of magnitude slower (the Lazega model: 31 s against 0.6 s), so the slowness must not be silent.
capture program drop _nwergm_slowwarn
program _nwergm_slowwarn
	args what nonative
	local os = cond(c(os) == "Windows", "windows", cond(c(os) == "MacOSX" | substr(c(machine_type), 1, 3) == "Mac", "macos", "unix"))
	local hint 0
	if "`nonative'" == "fit" local why "the fit ran without it"
	else if "`nonative'" != "" local why "option nonative"
	else {
		quietly _nwergm_pluginhint, quiet
		local hint = r(state)
		if `hint' == 1 local why "the plugin file ergm_mcmc_`os'.plugin was not found"
		else if `hint' == 2 local why "the plugin file ergm_mcmc_`os'.plugin cannot be loaded"
		else local why "the model is outside the capacity of the plugin"
	}
	di as txt "{p 0 0 2}(Warning: the compiled plugin is not used for `what' (`why'); the Mata fallback is much slower, possibly minutes to hours. See {help nwergm##native:Performance}.){p_end}"
	if `hint' > 0 _nwergm_pluginhint
end
