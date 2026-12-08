*! version 1.19.0  08dec2026 _nwergm_unify: one syntax for the whole model, structural() and the options are interchangeable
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

// the structural terms that are no option of nwergm: given as an option they move into structural() unchanged
string rowvector _nwergm_unify_sonly()
{
	return(("isolatededges", "degcrossprod", "degcor", "opentriad", "concurrentties", "twopath", "isolates", "density", "meandeg",
		"m2star", "transitive", "intransitive", "nearsimmelian", "simmelian", "simmelianties", "asymmetric", "ttriple", "tripercent",
		"balance", "threetrail", "threepath", "triadcensus", "localtriangle", "cycle", "altkstar", "nsp",
		"degree1.5", "odegree1.5", "idegree1.5"))
}

// the structural terms that are options too (with other arguments): moved only when written in R's style, name=value
string rowvector _nwergm_unify_clash()
{
	return(("degree", "odegree", "idegree", "kstar", "ostar", "istar", "degrange", "odegrange", "idegrange", "gwdegree", "gwodegree",
		"gwidegree", "mutual", "triangle", "ctriple", "concurrent", "transitiveties", "cyclicalties"))
}

// One term of a structural() list that is an option of nwergm, as its option text. mode 0: nwergm; 1: nwergm simulate (the
// options it has); 3: nwergm ego (the options of the ego fit). Returns 1 when translated (on: the option, ft: its text; ty and cu
// are set by type= and cutoff=), 0 when the term stays where it is, 2 when it stays because simulate has no such option, -1 on
// an error (err).
real scalar _nwergm_unify_tr(string scalar name, string scalar args, real scalar hasp, real scalar mode, string scalar on, string scalar ft, string scalar ty, string scalar cu, string scalar err)
{
	real scalar n
	string scalar a_, tval, cval, dec, fx, key, val, tok
	string rowvector flags, passn, numn, gwn, simpass, egopass, tks

	flags = ("edges", "sender", "receiver")
	passn = ("nodematch", "nodematchdiff", "nodecov", "nodeicov", "nodeocov", "nodecovrange", "nodeocovrange", "nodeicovrange",
		"nodefactor", "nodeofactor", "nodeifactor", "nodefactordistinct", "nodeofactordistinct", "nodeifactordistinct",
		"nodemix", "mm", "absdist", "absdiff", "absdiffcat", "diff", "smalldiff", "sociality", "attrcov", "dyadcov",
		"edgecov", "hamming", "hamweight")
	// the options nwergm simulate has
	simpass = ("nodematch", "nodematchdiff", "nodecov", "nodeicov", "nodeocov", "nodefactor", "nodeofactor", "nodeifactor", "nodemix",
		"absdist", "absdiff", "edgecov", "hamming")
	// the options nwergm ego has (one variable list each)
	egopass = ("nodematch", "nodematchdiff", "nodecov", "nodefactor", "absdist", "absdiff")
	numn = ("esp", "dsp")
	gwn = ("gwesp", "gwdsp", "gwnsp", "gwdegree", "gwodegree", "gwidegree")
	on = ""
	ft = ""
	if (mode == 3) {
		if (name == "edges") {
			if (hasp & args != "") {
				err = "structural(): term {bf:edges} takes no arguments."
				return(-1)
			}
			on = "edges"
			ft = "edges"
			return(1)
		}
		if (name == "concurrent" & args == "") {
			on = "concurrent"
			ft = "concurrent"
			return(1)
		}
		if (any(egopass :== name)) {
			on = (name == "absdiff" ? "absdist" : name)
			a_ = _nwergm_unify_arg(args)
			if (a_ == "") {
				err = "structural(): term {bf:" + name + "} needs its argument, for example {bf:" + name + "(varname)}."
				return(-1)
			}
			ft = on + "(" + a_ + ")"
			return(1)
		}
		return(0)
	}
	if (any(flags :== name)) {
		if (hasp & args != "") {
			err = "structural(): term {bf:" + name + "} takes no arguments."
			return(-1)
		}
		on = name
		ft = name
	}
	else if ((name == "transitiveties" | name == "cyclicalties" | name == "mutual") & args == "") {
		// the bare term mutual is the option mutual (both forms give the same fit); mutual(same=) and mutual(by=) stay structural terms
		on = name
		ft = name
	}
	else if (any((mode == 1 ? simpass : passn) :== name)) {
		on = (name == "absdiff" ? "absdist" : name)
		a_ = _nwergm_unify_arg(args)
		if (a_ == "") {
			err = "structural(): term {bf:" + name + "} needs its argument, for example {bf:" + name + "(varname)}."
			return(-1)
		}
		ft = on + "(" + a_ + ")"
	}
	else if (any(numn :== name)) {
		on = name
		a_ = ustrregexra(args, "^[ ]*d[ ]*=[ ]*", "")
		a_ = ustrregexra(subinstr(a_, ",", " "), ":", "/")
		a_ = strtrim(a_)
		if (a_ == "") {
			err = "structural(): term {bf:" + name + "} needs the argument {bf:d}."
			return(-1)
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
					err = "structural(): {bf:" + name + "}: decay must be a number."
					return(-1)
				}
				if (dec != "") {
					err = "structural(): {bf:" + name + "}: decay is given twice."
					return(-1)
				}
				dec = val
			}
			else if (key == "fixed") fx = (any(strlower(val) :== ("true", "t", "1")) ? "1" : "0")
			else if (key == "cutoff") cval = val
			else if (key == "type" & any(name :== ("gwesp", "gwdsp", "gwnsp"))) tval = strupper(val)
			else {
				err = "structural(): unknown argument {bf:" + tok + "} for term {bf:" + name + "}."
				return(-1)
			}
		}
		if (dec == "") {
			err = "structural(): {bf:" + name + "} needs the argument {bf:decay}, for example {bf:" + name + "(decay=0.5 fixed)}."
			return(-1)
		}
		// as in R, a term without fixed has an estimated (curved) decay; nwergm simulate has no such term: left in structural()
		if (mode == 1 & fx != "1") return(2)
		on = name + (fx == "1" ? "" : "free")
		ft = on + "(" + dec + ")"
		if (tval != "") {
			if (ty != "" & ty != tval) {
				err = "structural(): the terms have different {bf:type=} values ({bf:" + ty + "}, {bf:" + tval + "}); nwergm takes one type for all shared-partner terms."
				return(-1)
			}
			ty = tval
		}
		if (cval != "" & fx != "1") {
			if (cu != "" & cu != cval) {
				err = "structural(): the curved terms have different {bf:cutoff=} values ({bf:" + cu + "}, {bf:" + cval + "}); nwergm takes one {bf:gwcutoff()} for all of them."
				return(-1)
			}
			cu = cval
		}
	}
	else return(0)
	if (mode == 1 & !any((flags, simpass, numn, gwn, "transitiveties", "cyclicalties", "mutual") :== on)) return(2)
	return(1)
}

// the text of a term list of a subcommand whose terms are words (the lists of nterms(), lterms(), cross(), change(), ...):
// structural() holds the option terms (each one becomes a word of its own), and a structural term written as a word goes into
// structural(). out is the new text; returns 0 when nothing changes, 1 when the text changed, -1 on an error (err)
real scalar _nwergm_unify_words(string scalar content, string scalar out, string scalar err)
{
	real scalar i, j, k, r, changed, tchg
	string scalar ty, cu, on, ft, nm
	string rowvector nm0, ar0, tx0, nm1, ar1, tx1, words, kept, sonly, clash
	real rowvector hs0, hs1

	out = content
	if (!_nwergm_unify_items(content, 0, nm0, ar0, hs0, tx0)) return(0)
	sonly = _nwergm_unify_sonly()
	clash = _nwergm_unify_clash()
	words = J(1, 0, "")
	changed = 0
	for (i = 1; i <= cols(nm0); i++) {
		if (nm0[i] == "structural" & hs0[i]) {
			if (!_nwergm_unify_items(ar0[i], 1, nm1, ar1, hs1, tx1)) {
				words = (words, tx0[i])
				continue
			}
			ty = ""
			cu = ""
			kept = J(1, 0, "")
			tchg = 0
			for (j = 1; j <= cols(nm1); j++) {
				r = _nwergm_unify_tr(nm1[j], ar1[j], hs1[j], 0, on, ft, ty, cu, err)
				if (r < 0) return(-1)
				if (r == 1) {
					words = (words, ft)
					tchg = 1
				}
				else kept = (kept, tx1[j])
			}
			// a type= or cutoff= belongs to the whole model: such a list is left as it is
			if (tchg & (ty != "" | cu != "")) {
				words = (words, tx0[i])
				continue
			}
			if (!tchg) {
				words = (words, tx0[i])
				continue
			}
			if (cols(kept) > 0) words = (words, "structural(" + invtokens(kept) + ")")
			changed = 1
		}
		else if (any(sonly :== nm0[i]) | (any(clash :== nm0[i]) & hs0[i] & strpos(ar0[i], "="))) {
			words = (words, "structural(" + tx0[i] + ")")
			changed = 1
		}
		else words = (words, tx0[i])
	}
	if (!changed) return(0)
	for (i = 1; i <= cols(words); i++) {
		for (k = i + 1; k <= cols(words); k++) {
			if (words[i] == words[k]) {
				err = "the term {bf:" + words[i] + "} is given twice in one list; give it once."
				return(-1)
			}
		}
	}
	out = invtokens(words)
	return(1)
}

// the position of the first comma outside parentheses and quotes of s (0 if there is none)
real scalar _nwergm_unify_comma(string scalar s)
{
	real scalar i, depth, inq
	string scalar c
	depth = 0
	inq = 0
	for (i = 1; i <= strlen(s); i++) {
		c = substr(s, i, 1)
		if (c == `"""') inq = !inq
		if (inq) continue
		if (c == "(") depth++
		else if (c == ")") depth--
		else if (c == "," & depth == 0) return(i)
	}
	return(0)
}

// the term lists of the subcommands whose terms are words: nterms() and lterms() of multi, the lists of a joint stergm.
// optn: the options whose content is a term list; layer: the content is a list of calls, the terms are those of L().
// Returns the new option text, or "" when nothing changes; err is set on an error
string scalar _nwergm_unify_wordopts(string rowvector onm, string rowvector oar, string rowvector otx, real rowvector ohs, string rowvector optn, real scalar layer, string scalar err)
{
	real scalar i, j, k, r, ch, c1
	string scalar nw, ln, a1, rest
	string rowvector outs, cnm, car, ctx
	real rowvector chs

	outs = otx
	ch = 0
	for (i = 1; i <= cols(onm); i++) {
		if (!any(optn :== onm[i]) | !ohs[i]) continue
		if (!layer) {
			r = _nwergm_unify_words(oar[i], nw, err)
			if (r < 0) return("")
			if (r == 1) {
				outs[i] = onm[i] + "(" + nw + ")"
				ch = 1
			}
		}
		else {
			if (!_nwergm_unify_items(oar[i], 0, cnm, car, chs, ctx)) continue
			ln = ""
			k = 0
			for (j = 1; j <= cols(cnm); j++) {
				if (cnm[j] == "L" & chs[j]) {
					c1 = _nwergm_unify_comma(car[j])
					if (c1 > 0) {
						a1 = substr(car[j], 1, c1 - 1)
						rest = substr(car[j], c1, .)
					}
					else {
						a1 = car[j]
						rest = ""
					}
					r = _nwergm_unify_words(a1, nw, err)
					if (r < 0) return("")
					if (r == 1) {
						ctx[j] = "L(" + nw + rest + ")"
						k = 1
					}
				}
			}
			if (k) {
				outs[i] = onm[i] + "(" + invtokens(ctx) + ")"
				ch = 1
			}
		}
	}
	if (!ch) return("")
	return(invtokens(outs))
}

void _nwergm_unify_run(string scalar s)
{
	real scalar i, n, q, c0, sim, ego, iss, ntk, changed, r
	string scalar head, optstr, content, name, args, on, ft, ty, cu, sub, nw
	string rowvector tk, flags, sonly, clash, err1
	string rowvector onm, oar, otx, tnm, tar, ttx, kept, keptn, newopts, done, outs, segs, movedn
	real rowvector ohs, thsp, rem

	st_local("__err", "")
	st_local("__new0", s)
	tk = tokens(s)
	if (cols(tk) == 0) return
	// the subcommands that read their terms as the options of nwergm do, or as lists of words
	sub = ""
	if (ustrregexm(s, "^[ ]*(temporal|stergm)[ ]+[^, ]+[ ]+[^, ]+")) sub = ustrregexs(1)
	else if (ustrregexm(s, "^[ ]*(multi|ergmito)[ ]+[^, ]+")) sub = ustrregexs(1)
	else if (tk[1] == "ego" & ustrregexm(s, "(egoid|alters|egodegree)[ ]*\\(")) sub = "ego"
	else if (any(tk[1] :== ("ego", "temporal", "stergm", "valued", "multi", "ergmito", "version"))) return
	sim = (tk[1] == "simulate")
	ego = (sub == "ego")
	// the first comma outside parentheses: what follows are the options
	c0 = _nwergm_unify_comma(s)
	if (c0 == 0) return
	head = substr(s, 1, c0)
	optstr = substr(s, c0 + 1, .)
	if (!_nwergm_unify_items(optstr, 1, onm, oar, ohs, otx)) return
	// multi with nterms() or layers, and stergm with cross() or change(): the terms are lists of words
	if (sub == "multi" | sub == "stergm") {
		nw = ""
		if (sub == "multi" & any(onm :== "nterms")) nw = _nwergm_unify_wordopts(onm, oar, otx, ohs, ("nterms"), 0, err1 = "")
		else if (sub == "multi" & any(onm :== "lterms")) nw = _nwergm_unify_wordopts(onm, oar, otx, ohs, ("lterms"), 1, err1 = "")
		else if (sub == "stergm" & (any(onm :== "cross") | any(onm :== "change"))) nw = _nwergm_unify_wordopts(onm, oar, otx, ohs, ("form", "persist", "diss", "cross", "change"), 0, err1 = "")
		else if (sub == "stergm") return
		// (the error text of the helper is in the local __err)
		if (st_local("__err") != "") return
		if (nw != "") st_local("__new0", head + " " + nw)
		if (sub == "stergm" | any(onm :== "nterms") | any(onm :== "lterms")) return
	}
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
	sonly = _nwergm_unify_sonly()
	clash = _nwergm_unify_clash()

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
		r = _nwergm_unify_tr(name, args, thsp[i], (ego ? 3 : sim), on, ft, ty, cu, err1 = "")
		if (r < 0) {
			st_local("__err", err1)
			return
		}
		if (r != 1) {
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
	// nwergm ego has no other terms: what is left in structural() cannot be used
	if (ego & cols(kept) > 0) {
		st_local("__err", "structural(): the term {bf:" + keptn[1] + "} is not available in nwergm ego; its terms are edges, concurrent, nodefactor(), nodematch(), nodematchdiff(), nodecov() and absdist().")
		return
	}

	// ---- options that are structural terms ----
	for (i = 1; i <= cols(onm) & !ego; i++) {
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
