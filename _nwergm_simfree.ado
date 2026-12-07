*! version 1.18.1  07dec2026 _nwergm_simfree.ado -- typed names of nwergm simulate are free
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
// A name that the user typed is not overwritten without replace: all the names are looked at before the first draw.
// output(stats) writes a frame of that name, otherwise each draw is a network.
capture program drop _nwergm_simfree
program _nwergm_simfree
	version 14
	args stub nsim output
	if "`output'" == "stats" {
		if c(stata_version) >= 16 {
			capture confirm frame `stub'
			if !_rc {
				di as err "{p 0 0 2}Frame {bf:`stub'} already exists. Specify option {bf:replace} to overwrite it, or choose another name.{p_end}"
				exit 110
			}
		}
		exit
	}
	forvalues s = 1/`nsim' {
		local nm = cond(`nsim' == 1, "`stub'", "`stub'_`s'")
		_nwergm_simexists `nm'
		if r(id) > 0 {
			di as err "{p 0 0 2}Network {bf:`nm'} already exists. Specify option {bf:replace} to overwrite it, or choose another name.{p_end}"
			exit 483
		}
	}
end
