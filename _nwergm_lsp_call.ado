*! version 1.21.0  09dec2026 _nwergm_lsp_call: layer-aware shared-partner and two-star terms of R's ergm.multi (twostarL, espL, dspL, nspL, gwespL, gwdspL, gwnspL) for nwergm multi, layers
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.
*
* _nwergm_lsp_call: translates one call of lterms() (for example espL(0 1 2, lbase(lc) ls(la ; lb) type(OTP))) into an operator call LSP(...)
* of the operators() machinery and the coefficient names of R.  Returns s(op) and s(pnames).
capture program drop _nwergm_lsp_call
program _nwergm_lsp_call, sclass
	version 14
	syntax [anything(name=first)] , CName(string) NAMES(string) NL(integer) K(integer) DIR(string) [NB1(integer 0) LBase(string asis) LS(string asis) TYpe(string) INorder NODistinct]
	sreturn clear
	local isdir = ("`dir'" == "true")
	local c "`cname'"
	local alias "despl espl ddspl dspl dnspl nspl dgwespl gwespl dgwdspl gwdspl dgwnspl gwnspl"
	forvalues a = 1(2)11 {
		local from : word `a' of `alias'
		local to : word `=`a'+1' of `alias'
		if "`c'" == "`from'" local c "`to'"
	}
	local istwo = ("`c'" == "twostarl")
	// the terms of two-mode layers: b1dspL and b2dspL (pairs of nodes of the first or second mode) and their geometrically weighted forms
	local isb = inlist("`c'", "b1dspl", "b2dspl", "gwb1dspl", "gwb2dspl")
	local gw = inlist("`c'", "gwespl", "gwdspl", "gwnspl", "gwb1dspl", "gwb2dspl")
	local sk = cond(inlist("`c'", "espl", "gwespl"), 0, cond(inlist("`c'", "nspl", "gwnspl"), 1, cond(`istwo', 3, 2)))
	local root = cond(`sk' == 0, "esp", cond(`sk' == 1, "nsp", "dsp"))
	local CN = cond(`istwo', "twostarL", cond(`gw', "gw", "") + cond(`sk' == 0, "esp", cond(`sk' == 1, "nsp", "dsp")) + "L")
	if `isb' {
		local bm = cond(inlist("`c'", "b1dspl", "gwb1dspl"), 1, 2)
		local root "b`bm'dsp"
		local CN = cond(`gw', "gw", "") + "b`bm'dspL"
		if `nb1' == 0 {
			di as err "{p 0 0 2}`CN'(): the layers are one-mode networks; the term is for the layers of a two-mode network (use dspL(), espL() or nspL()){p_end}"
			exit 198
		}
		if "`type'`inorder'`nodistinct'" != "" | `"`lbase'"' != "" {
			di as err "{p 0 0 2}`CN'(): the options are ls() only{p_end}"
			exit 198
		}
	}
	else if `nb1' > 0 {
		di as err "{p 0 0 2}the layers are two-mode networks: use b1dspL(), b2dspL(), gwb1dspL() or gwb2dspL(); {bf:`c'()} is for one-mode layers{p_end}"
		exit 198
	}
	local lnames `names'
	// the logical layers of ls()
	local nls 0
	if `"`ls'"' != "" {
		mata: __ll = ergm_ops_split(st_local("ls"), ";")
		mata: st_local("nls", strofreal(cols(__ll)))
		forvalues q = 1/`nls' {
			mata: st_local("lg`q'", strtrim(__ll[`q']))
			local lgn`q' = subinstr(`"`lg`q''"', " ", "", .)
			mata: st_local("tb`q'", strofreal(ergm_ll_table(st_local("lg`q'"), tokens(st_local("lnames"))), "%21.0f"))
		}
		mata: mata drop __ll
	}
	if `nls' > 2 {
		di as err "{p 0 0 2}`CN'(): ls() takes one or two logical layers{p_end}"
		exit 198
	}
	if `istwo' {
		if `nls' != 2 {
			di as err "{p 0 0 2}twostarL(): two logical layers are needed: twostarL(ls(a ; b) type(out|in|path)){p_end}"
			exit 198
		}
		if `"`lbase'`first'"' != "" {
			di as err "{p 0 0 2}twostarL(): the options are ls(), type() and nodistinct{p_end}"
			exit 198
		}
		local ty = lower("`type'")
		if `isdir' {
			if "`ty'" == "" {
				di as err "{p 0 0 2}twostarL(): type() is required for directed networks (out, in or path){p_end}"
				exit 198
			}
			if !inlist("`ty'", "out", "in", "path") {
				di as err "{p 0 0 2}twostarL(): type() is out, in or path{p_end}"
				exit 198
			}
			local tcode = cond("`ty'" == "out", 1, cond("`ty'" == "in", 2, 3))
			local rep = cond("`ty'" == "out", "<>", cond("`ty'" == "in", "><", ">>"))
		}
		else {
			local tcode 0
			local rep "--"
		}
		local dist = ("`nodistinct'" == "")
		local pn "twostarL(`lgn1'`rep'`lgn2'`=cond(`dist', ",distinct", "")')"
		if strlen("`pn'") > 32 {
			di as err "{p 0 0 2}twostarL(): the coefficient name {bf:`pn'} is longer than the 32 characters Stata allows for a matrix column; use shorter layer names{p_end}"
			exit 198
		}
		sreturn local pnames "`pn'"
		sreturn local op `"LSP(x, nl(`nl') k(`k') tb(0) t1(`tb1') t2(`tb2') dir(`isdir') type(`tcode') inord(`dist') sk(3) gw(0) par(0) names(`pn') b1(`nb1'))"'
		exit
	}
	if "`nodistinct'" != "" {
		di as err "{p 0 0 2}`CN'(): nodistinct is an option of twostarL(){p_end}"
		exit 198
	}
	// the layers of the base and of the two-path
	local hasbase = (`sk' < 2)
	if `"`lbase'"' != "" & !`hasbase' {
		di as err "{p 0 0 2}`CN'(): there is no base layer; the option lbase() belongs to the terms that count edgewise or non-edgewise shared partners{p_end}"
		exit 198
	}
	if `nls' == 0 & `"`lbase'"' == "" {
		di as err "{p 0 0 2}`CN'(): no layer specification found; give ls() and/or lbase(), or use the term of the ordinary network{p_end}"
		exit 198
	}
	if `nls' == 0 {
		local lg1 `"`lbase'"'
		local nls 1
	}
	if `nls' == 1 {
		local lg2 `"`lg1'"'
		local lgn2 "`lgn1'"
		local tb2 "`tb1'"
	}
	if `"`lbase'"' != "" {
		local lgb `"`lbase'"'
	}
	else local lgb `"`lg1'"'
	local lgbn = subinstr(`"`lgb'"', " ", "", .)
	if `"`lgn1'"' == "" local lgn1 = subinstr(`"`lg1'"', " ", "", .)
	if `"`lgn2'"' == "" local lgn2 = subinstr(`"`lg2'"', " ", "", .)
	if `"`tb1'"' == "" mata: st_local("tb1", strofreal(ergm_ll_table(st_local("lg1"), tokens(st_local("lnames"))), "%21.0f"))
	if `"`tb2'"' == "" mata: st_local("tb2", strofreal(ergm_ll_table(st_local("lg2"), tokens(st_local("lnames"))), "%21.0f"))
	local tbb 0
	if `hasbase' mata: st_local("tbb", strofreal(ergm_ll_table(st_local("lgb"), tokens(st_local("lnames"))), "%21.0f"))
	// the type
	local ty = upper("`type'")
	if `isb' {
		local ty ""
		local tcode = 4 + `bm'
	}
	else if `isdir' {
		if "`ty'" == "" local ty "OTP"
		if "`ty'" == "RTP" {
			di as err "{p 0 0 2}`CN'(): layer-aware shared partner terms do not support reciprocated two-paths (type RTP) at this time{p_end}"
			exit 198
		}
		if !inlist("`ty'", "OTP", "ITP", "OSP", "ISP") {
			di as err "{p 0 0 2}`CN'(): type() is OTP, ITP, OSP or ISP for directed networks{p_end}"
			exit 198
		}
		if "`inorder'" != "" & inlist("`ty'", "OSP", "ISP") {
			di as err "{p 0 0 2}`CN'(): inorder is available for the types OTP and ITP{p_end}"
			exit 198
		}
		local tcode = cond("`ty'" == "OTP", 0, cond("`ty'" == "ITP", 1, cond("`ty'" == "OSP", 2, 3)))
	}
	else {
		local ty ""
		local tcode 4
	}
	local inord = ("`inorder'" != "")
	// the statistics
	local pnames ""
	local plist ""
	local sfx = cond("`ty'" == "", "", "_`ty'")
	// Stata limits the names of matrix columns to 32 characters: the layers are written as L(pth|base), "pth1>pth2" when the order matters
	local pjoin = cond(`inord' & `isdir', ">", ",")
	local pstr "`lgn1'"
	if "`lgn1'" != "`lgn2'" local pstr "`lgn1'`pjoin'`lgn2'"
	local pref "L(`pstr'`=cond(`hasbase', "|`lgbn'", "")')~"
	if `gw' {
		local first = strtrim(`"`first'"')
		capture confirm number `first'
		if _rc | `: word count `first'' != 1 {
			di as err "{p 0 0 2}`CN'(): the first argument is the decay parameter (a number){p_end}"
			exit 198
		}
		if `first' < 0 {
			di as err "{p 0 0 2}`CN'(): the decay parameter must not be negative{p_end}"
			exit 198
		}
		local pnames "`pref'gw`root'`sfx'_`=strtrim(strofreal(`first', "%18.0g"))'"
		local plist "`first'"
	}
	else {
		capture numlist "`first'", integer range(>=0)
		if _rc | "`first'" == "" {
			di as err "{p 0 0 2}`CN'(): the first argument is a list of non-negative integers{p_end}"
			exit 198
		}
		local plist "`r(numlist)'"
		foreach d of local plist {
			local pnames "`pnames' `pref'`root'`sfx'`d'"
		}
		local pnames = strtrim("`pnames'")
	}
	foreach nm of local pnames {
		if strlen("`nm'") > 32 {
			di as err "{p 0 0 2}`CN'(): the coefficient name {bf:`nm'} is longer than the 32 characters Stata allows for a matrix column; use shorter layer names{p_end}"
			exit 198
		}
	}
	sreturn local pnames "`pnames'"
	sreturn local op `"LSP(x, nl(`nl') k(`k') tb(`tbb') t1(`tb1') t2(`tb2') dir(`isdir') type(`tcode') inord(`inord') sk(`sk') gw(`gw') par(`plist') names(`pnames') b1(`nb1'))"'
end
