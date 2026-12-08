*! version 1.20.0  08dec2026 _nwergm_simname.ado -- name() of nwergm simulate
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
// nwergm simulate: name() is the same option as generate(). Called after -syntax-; sets generate in the caller.
capture program drop _nwergm_simname
program _nwergm_simname
	version 14
	syntax [, name(string) generate(string)]
	if `"`name'"' != "" & `"`generate'"' != "" & `"`name'"' != `"`generate'"' {
		di as err "{p 0 0 2}Specify {bf:name()} or {bf:generate()}, not both (they are the same option here).{p_end}"
		exit 198
	}
	if `"`name'"' != "" c_local generate `"`name'"'
end
