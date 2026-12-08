*! version 1.18.3  08dec2026 _nwergm_unify: one syntax for the whole model, structural() and the options are interchangeable
* Copyright (C) 2026 Thomas U. Grund
* This file is part of nwergm, a Stata package derived from the R package 'ergm (statnet)' (Mark S. Handcock, David R. Hunter, Carter T. Butts, Steven M. Goodreau, Pavel N. Krivitsky, Martina Morris and contributors; GPL-3 (+ file LICENSE)).
* nwergm is free software: you can redistribute it and/or modify it under the terms of the GNU General
* Public License, version 3, as published by the Free Software Foundation. It is distributed in the hope
* that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
* or FITNESS FOR A PARTICULAR PURPOSE. See the file LICENSE for the full text.

/* The terms of a model can be written in two places: as options of nwergm (edges, gwesp(), nodematch(), ...) or inside
   structural(termlist) (twopath, cycle(), ...). This helper rewrites the command text before anything else reads it,
   so that both ways are one code path and give the same fit (coefficients, names, output):
     - a term that is an option of nwergm, given inside structural(), is moved to its option (translated where R's
       argument style differs: gwesp(decay=.5 fixed) is gwesp(.5), without fixed it is gwespfree(.5));
     - a structural term given as an option (twopath, cycle(3 4), altkstar(...), opentriad, ..., and the terms that
       are options too when they carry arguments in R's style: degree(d=1 by=sex), triangle(attr=sex diff), ...) is
       moved into structural() unchanged.
   A term given both as an option and inside structural(), or twice, stops with r(198). A call that needs no change is
   returned as it came. The new command text is r(cmd). nwergm simulate is handled the same way, with the options that
   simulate has. */
capture program drop _nwergm_unify
program _nwergm_unify, rclass
	version 14
	mata: _nwergm_unify_run(st_local("0"))
	if `"`__err'"' != "" {
		di as err `"{p 0 0 2}`__err'{p_end}"'
		exit 198
	}
	return local cmd `"`__new0'"'
end

mata:
// position of the parenthesis that closes the one at position p of s (quotes respected); 0 if there is none
real scalar _nwergm_unify_close(string scalar s, real scalar p)
{
	real scalar i, depth, inq
	string scalar c
	depth = 0
	inq = 0
	for (i = p; i <= strlen(s); i++) {
		c = substr(s, i, 1)
		if (c == `"""') inq = !inq
		if (inq) continue
		if (c == "(") depth++
		else if (c == ")") {
			depth--
			if (depth == 0) return(i)
		}
	}
	return(0)
}

real scalar _nwergm_unify_isname(string scalar c)
{
	return(ustrregexm(c, "^[A-Za-z0-9_.]$"))
}

real scalar _nwergm_unify_isspace(string scalar c)
{
	return(c == " " | c == "+" | c == char(9) | c == char(10) | c == char(13))
}

// splits a text into its top-level items name or name(args): names, args, hasparen, text. Returns 0 when the text has
// anything else (unbalanced parentheses, quotes, symbols), 1 otherwise. sep: also read commas as blanks
real scalar _nwergm_unify_items(string scalar o, real scalar sep, string rowvector nm, string rowvector ar, real rowvector hs, string rowvector tx)
{
	real scalar i, n, j, k, q
	string scalar c, name
	nm = J(1, 0, "")
	ar = J(1, 0, "")
	hs = J(1, 0, .)
	tx = J(1, 0, "")
	n = strlen(o)
	i = 1
	while (i <= n) {
		c = substr(o, i, 1)
		if (_nwergm_unify_isspace(c) | (sep & c == ",")) {
			i++
			continue
		}
		if (!_nwergm_unify_isname(c)) return(0)
		j = i
		while (j <= n) {
			if (!_nwergm_unify_isname(substr(o, j, 1))) break
			j++
		}
		name = substr(o, i, j - i)
		k = j
		while (k <= n) {
			if (substr(o, k, 1) != " ") break
			k++
		}
		if (k <= n) {
			if (substr(o, k, 1) == "(") {
				q = _nwergm_unify_close(o, k)
				if (q == 0) return(0)
				nm = (nm, name)
				ar = (ar, strtrim(substr(o, k + 1, q - k - 1)))
				hs = (hs, 1)
				tx = (tx, name + substr(o, k, q - k + 1))
				i = q + 1
				continue
			}
		}
		nm = (nm, name)
		ar = (ar, "")
		hs = (hs, 0)
		tx = (tx, name)
		i = j
	}
	return(1)
}

// an argument text of a covariate term as the option takes it: no quotes, no leading attr=, diff=TRUE as diff
string scalar _nwergm_unify_arg(string scalar a)
{
	a = subinstr(a, `"""', "")
	a = ustrregexra(a, "^[ ]*attr(name)?[ ]*=[ ]*", "")
	a = ustrregexra(a, "(?i)(^|[ ,])diff[ ]*=[ ]*(TRUE|T|1)($|[ ,])", "$1diff$3")
	a = ustrregexra(a, "(?i)[ ]*,?[ ]*(^|[ ,])diff[ ]*=[ ]*(FALSE|F|0)($|[ ,])", "$3")
	a = strtrim(a)
	a = ustrregexra(a, "[ ]*,[ ]*$", "")
	return(strtrim(a))
}

void _nwergm_unify_run(string scalar s)
{
	real scalar i, n, q, c0, depth, inq, sim, ok, iss, ntk, changed, dupchk
	string scalar c, head, optstr, content, name, args, on, ft, a_, tval, cval, dec, fx, key, val, tok, ty, cu, tn, k1
	string rowvector tk, subc, flags, passn, numn, gwn, sonly, clash, simpass, simflags
	string rowvector onm, oar, otx, tnm, tar, ttx, kept, keptn, newopts, done, tks, outs, segs, movedn
	real rowvector ohs, thsp, rem

	st_local("__err", "")
	st_local("__new0", s)
	tk = tokens(s)
	if (cols(tk) == 0) return
	subc = ("ego", "temporal", "stergm", "valued", "multi", "ergmito", "version")
	if (any(tk[1] :== subc)) return
	sim = (tk[1] == "simulate")
	// the first comma outside parentheses: what follows are the options
	depth = 0; inq = 0; c0 = 0
	for (i = 1; i <= strlen(s); i++) {
		c = substr(s, i, 1)
		if (c == `"""') inq = !inq
		if (inq) continue
		if (c == "(") depth++
		else if (c == ")") depth--
		else if (c == "," & depth == 0) {
			c0 = i
			break
		}
	}
	if (c0 == 0) return
	head = substr(s, 1, c0)
	optstr = substr(s, c0 + 1, .)
	if (!_nwergm_unify_items(optstr, 1, onm, oar, ohs, otx)) return
	// the structural option
	q = 0
	for (i = 1; i <= cols(onm); i++) {
		if (onm[i] == "structural") {
			if (q > 0) return
			q = i
		}
	}
	content = ""
	if (q > 0) {
		if (!ohs[q]) return
		content = oar[q]
		if (!_nwergm_unify_items(content, 1, tnm, tar, thsp, ttx)) {
			// not a termlist this helper understands: Stata and _nwergm_struct report it
			return
		}
	}
	else {
		tnm = J(1, 0, "")
		tar = J(1, 0, "")
		thsp = J(1, 0, .)
		ttx = J(1, 0, "")
	}

	flags = ("edges", "sender", "receiver")
	passn = ("nodematch", "nodematchdiff", "nodecov", "nodeicov", "nodeocov", "nodecovrange", "nodeocovrange", "nodeicovrange",
		"nodefactor", "nodeofactor", "nodeifactor", "nodefactordistinct", "nodeofactordistinct", "nodeifactordistinct",
		"nodemix", "mm", "absdist", "absdiff", "absdiffcat", "diff", "smalldiff", "sociality", "attrcov", "dyadcov",
		"edgecov", "hamming", "hamweight")
	// the options nwergm simulate has
	simpass = ("nodematch", "nodematchdiff", "nodecov", "nodeicov", "nodeocov", "nodefactor", "nodeofactor", "nodeifactor", "nodemix",
		"absdist", "absdiff", "edgecov", "hamming")
	numn = ("esp", "dsp")
	gwn = ("gwesp", "gwdsp", "gwnsp", "gwdegree", "gwodegree", "gwidegree")
	// structural terms that are no option of nwergm: given as an option they move into structural() unchanged
	sonly = ("isolatededges", "degcrossprod", "degcor", "opentriad", "concurrentties", "twopath", "isolates", "density", "meandeg",
		"m2star", "transitive", "intransitive", "nearsimmelian", "simmelian", "simmelianties", "asymmetric", "ttriple", "tripercent",
		"balance", "threetrail", "threepath", "triadcensus", "localtriangle", "cycle", "altkstar", "nsp",
		"degree1.5", "odegree1.5", "idegree1.5")
	// structural terms that are options too (with other arguments): moved only when written in R's style, name=value
	clash = ("degree", "odegree", "idegree", "kstar", "ostar", "istar", "degrange", "odegrange", "idegrange", "gwdegree", "gwodegree",
		"gwidegree", "mutual", "triangle", "ctriple", "concurrent", "transitiveties", "cyclicalties")

	kept = J(1, 0, "")
	keptn = J(1, 0, "")
	newopts = J(1, 0, "")
	done = J(1, 0, "")
	movedn = J(1, 0, "")
	rem = J(1, cols(onm), 0)
	if (q > 0) rem[q] = 1
	ty = ""
	cu = ""
	changed = 0

	// ---- terms inside structural() that are options ----
	for (i = 1; i <= cols(tnm); i++) {
		name = tnm[i]
		args = tar[i]
		on = ""
		ft = ""
		if (any(flags :== name)) {
			if (thsp[i] & args != "") {
				st_local("__err", "structural(): term {bf:" + name + "} takes no arguments.")
				return
			}
			on = name
			ft = name
		}
		else if ((name == "transitiveties" | name == "cyclicalties") & args == "") {
			on = name
			ft = name
		}
		else if (any((sim ? simpass : passn) :== name)) {
			on = (name == "absdiff" ? "absdist" : name)
			a_ = _nwergm_unify_arg(args)
			if (a_ == "") {
				st_local("__err", "structural(): term {bf:" + name + "} needs its argument, for example {bf:" + name + "(varname)}.")
				return
			}
			ft = on + "(" + a_ + ")"
		}
		else if (any(numn :== name)) {
			on = name
			a_ = ustrregexra(args, "^[ ]*d[ ]*=[ ]*", "")
			a_ = ustrregexra(subinstr(a_, ",", " "), ":", "/")
			a_ = strtrim(a_)
			if (a_ == "") {
				st_local("__err", "structural(): term {bf:" + name + "} needs the argument {bf:d}.")
				return
			}
			ft = name + "(" + a_ + ")"
		}
		else if (any(gwn :== name) & !ustrregexm(args, "(^|[ ,])attr(name)?[ ]*=")) {
			dec = ""
			fx = "0"
			cval = ""
			tval = ""
			tks = tokens(subinstr(args, ",", " "))
			for (n = 1; n <= cols(tks); n++) {
				tok = tks[n]
				if (strpos(tok, "=")) {
					key = strlower(substr(tok, 1, strpos(tok, "=") - 1))
					val = substr(tok, strpos(tok, "=") + 1, .)
					if (key == "alpha") key = "decay"
				}
				else {
					key = ""
					val = tok
					if (strlower(tok) == "fixed") {
						key = "fixed"
						val = "TRUE"
					}
					else if (strtoreal(tok) < .) key = "decay"
				}
				if (key == "decay") {
					if (strtoreal(val) >= .) {
						st_local("__err", "structural(): {bf:" + name + "}: decay must be a number.")
						return
					}
					if (dec != "") {
						st_local("__err", "structural(): {bf:" + name + "}: decay is given twice.")
						return
					}
					dec = val
				}
				else if (key == "fixed") fx = (any(strlower(val) :== ("true", "t", "1")) ? "1" : "0")
				else if (key == "cutoff") cval = val
				else if (key == "type" & any(name :== ("gwesp", "gwdsp", "gwnsp"))) tval = strupper(val)
				else {
					st_local("__err", "structural(): unknown argument {bf:" + tok + "} for term {bf:" + name + "}.")
					return
				}
			}
			if (dec == "") {
				st_local("__err", "structural(): {bf:" + name + "} needs the argument {bf:decay}, for example {bf:" + name + "(decay=0.5 fixed)}.")
				return
			}
			// as in R, a term without fixed has an estimated (curved) decay; nwergm simulate has no such term: left in structural()
			if (sim & fx != "1") {
				kept = (kept, ttx[i])
				keptn = (keptn, name)
				continue
			}
			on = name + (fx == "1" ? "" : "free")
			ft = on + "(" + dec + ")"
			if (tval != "") {
				if (ty != "" & ty != tval) {
					st_local("__err", "structural(): the terms have different {bf:type=} values ({bf:" + ty + "}, {bf:" + tval + "}); nwergm takes one type for all shared-partner terms.")
					return
				}
				ty = tval
			}
			if (cval != "" & fx != "1") {
				if (cu != "" & cu != cval) {
					st_local("__err", "structural(): the curved terms have different {bf:cutoff=} values ({bf:" + cu + "}, {bf:" + cval + "}); nwergm takes one {bf:gwcutoff()} for all of them.")
					return
				}
				cu = cval
			}
		}
		else {
			kept = (kept, ttx[i])
			keptn = (keptn, name)
			continue
		}
		if (sim & !any((flags, simpass, numn, gwn, "transitiveties", "cyclicalties") :== on)) {
			kept = (kept, ttx[i])
			keptn = (keptn, name)
			continue
		}
		if (any(done :== on)) {
			st_local("__err", "structural(): the term {bf:" + on + "} is given twice. List all variables or values of a term in one {bf:" + on + "()}.")
			return
		}
		segs = select(onm, !rem)
		if (any(segs :== on)) {
			st_local("__err", "the term {bf:" + on + "} is given both as an option and inside structural(); give it once.")
			return
		}
		done = (done, on)
		newopts = (newopts, ft)
		changed = 1
	}

	// ---- options that are structural terms ----
	for (i = 1; i <= cols(onm); i++) {
		if (i == q) continue
		name = onm[i]
		args = oar[i]
		if (any(sonly :== name) | (any(clash :== name) & ohs[i] & strpos(args, "="))) {
			// a flag of its own cannot carry arguments except these terms; sonly terms may have or not
			if (any(movedn :== name) & any(sonly :== name)) {
				st_local("__err", "the term {bf:" + name + "} is given twice; give it once, with everything it should contain, for example {bf:" + name + "(3 4)}.")
				return
			}
			if (any(sonly :== name) & any(keptn :== name)) {
				st_local("__err", "the term {bf:" + name + "} is given both as an option and inside structural(); give it once.")
				return
			}
			if (any(clash :== name) & any(kept :== otx[i])) {
				st_local("__err", "the term {bf:" + otx[i] + "} is given both as an option and inside structural(); give it once.")
				return
			}
			rem[i] = 1
			kept = (kept, otx[i])
			keptn = (keptn, name)
			movedn = (movedn, name)
			changed = 1
		}
	}
	if (!changed) return

	// ---- type() and gwcutoff() hold for the whole model ----
	if (ty != "") {
		n = 0
		for (i = 1; i <= cols(onm); i++) if (onm[i] == "type" & !rem[i]) n = i
		if (n > 0) {
			if (strupper(strtrim(oar[n])) != ty) {
				st_local("__err", "structural(): {bf:type=" + ty + "} contradicts the option {bf:type()}.")
				return
			}
		}
		else newopts = (newopts, "type(" + ty + ")")
	}
	if (cu != "") {
		n = 0
		for (i = 1; i <= cols(onm); i++) if (onm[i] == "gwcutoff" & !rem[i]) n = i
		if (n > 0) {
			if (strtrim(oar[n]) != cu) {
				st_local("__err", "structural(): {bf:cutoff=" + cu + "} contradicts the option {bf:gwcutoff()}.")
				return
			}
		}
		else newopts = (newopts, "gwcutoff(" + cu + ")")
	}
	// ---- the new command text ----
	outs = J(1, 0, "")
	for (i = 1; i <= cols(onm); i++) {
		if (!rem[i]) outs = (outs, otx[i])
	}
	if (cols(kept) > 0) outs = (outs, "structural(" + invtokens(kept) + ")")
	outs = (outs, newopts)
	st_local("__new0", head + " " + invtokens(outs))
}
end
