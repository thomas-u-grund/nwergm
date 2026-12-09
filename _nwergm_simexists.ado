*! version 1.21.0  09dec2026 _nwergm_simexists.ado -- is a network of this name stored?
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
// Is a network of this name stored? The lookup runs in a program of its own: the compiled call sets locals (directed, nodes, valued, labs, ...)
// of the program that calls it, and in nwergm_simulate that overwrote the local directed, so that every draw after the first of a repeated
// generate() name was simulated as a directed network (bug in 1.15.2 and 1.16.0).
capture program drop _nwergm_simexists
program _nwergm_simexists, rclass
	version 14
	args name
	return scalar id = 0
	capture mata: nwf_syntax_named("`name'", 1)
	if _rc == 0 {
		capture confirm number `r(id)'
		if _rc == 0 return scalar id = `r(id)'
	}
end
