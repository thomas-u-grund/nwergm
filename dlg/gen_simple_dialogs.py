#!/usr/bin/env python3
"""Writes the dialogs of the commands nwergm temporal, ergmito, stergm, multi and valued (one command per dialog, a few tabs each).
Usage: python3 dlg/gen_simple_dialogs.py   (rewrites nwergm_<cmd>.dlg in the package root)
These dialogs are plain: the networks and the terms are typed as text (the term syntax is that of the help file), the options are fields.
Field kinds: raw (text put in front of the options, e.g. the terms), opt (edit, option(name)), check (flag), combo (list of values)."""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def raw(id, label, hint, width=560):
    return dict(k="raw", id=id, label=label, hint=hint, width=width)
def opt(id, name, hint, width=110):
    return dict(k="opt", id=id, label=name + "()", name=name, hint=hint, width=width)
def chk(id, name, hint):
    return dict(k="check", id=id, label=name, name=name, hint=hint)
def combo(id, name, values, hint):
    return dict(k="combo", id=id, label=name + "()", name=name, values=values, hint=hint)

CMDS = {
 "temporal": dict(
   title="nwergm temporal - temporal ERGM for a sequence of networks (R: btergm)",
   first=("nets", "Networks", "the networks in time order, e.g. y1 y2 y3 y4"),
   tabs=[
    ("Model", [raw("terms", "terms", "nwergm terms, e.g. edges mutual gwesp(0.5, fixed) structural(twopath cycle(k=3 4)); @ stands for the time step; help nwergm_structural"),
               combo("memory", "memory", ["autoregression", "stability", "innovation", "loss"], "temporal memory term"),
               opt("memlag", "memlag", "lag of the memory term; default 1"),
               chk("delrecip", "delrecip", "delayed reciprocity"),
               opt("delrlag", "delrlag", "lag of delrecip; default 1"),
               chk("delrmutuality", "delrmutuality", "use mutuality in delrecip")]),
    ("Bootstrap", [opt("bootstrap", "bootstrap", "replications of the time-step bootstrap; default 500"),
               opt("seed", "seed", "random-number seed"),
               opt("level", "level", "confidence level; default 95"),
               chk("nolog", "nolog", "suppress the progress lines")])]),
 "ergmito": dict(
   title="nwergm ergmito - exact likelihood for a sample of small networks (R: ergmito)",
   first=("nets", "Networks", "the small networks (same direction); at most 22 dyads each"),
   tabs=[("Model", [raw("terms", "terms", "nwergm terms, e.g. edges mutual; @ in an option stands for the position of the network"),
                    opt("level", "level", "confidence level; default 95"),
                    opt("maxit", "maxit", "Newton iterations; default 50"),
                    chk("nolog", "nolog", "suppress the progress lines")])]),
 "stergm": dict(
   title="nwergm stergm - separable temporal ERGM, formation and persistence (R: tergm, CMLE)",
   first=("nets", "Networks", "the networks in time order, at least two"),
   tabs=[("Models", [opt("form", "form", "terms of the formation model, e.g. edges mutual structural(twopath); help nwergm_structural", 560),
                     opt("persist", "persist", "terms of the persistence model", 560),
                     opt("diss", "diss", "terms of the dissolution model (signs reversed)", 560),
                     opt("cross", "cross", "terms evaluated on the network at t (R Cross()); edgecov(), hamming() allowed", 560),
                     opt("change", "change", "terms evaluated on the network of changed dyads (R Change()); edgecov(), hamming() allowed", 560),
                     raw("terms", "other options", "other nwergm options, e.g. method(mple) mcmcsamplesize(20000)")]),
         ("Output", [opt("level", "level", "confidence level; default 95"),
                     opt("seed", "seed", "random-number seed"),
                     chk("nolog", "nolog", "suppress the progress lines")])]),
 "multi": dict(
   title="nwergm multi - ERGM for a sample of networks (R: ergm.multi)",
   first=("nets", "Networks", "the networks of the sample"),
   tabs=[("Model", [raw("terms", "terms", "nwergm terms evaluated on the pooled sample, e.g. edges nodematch(x) structural(twopath); help nwergm_structural"),
                    opt("nterms", "nterms", "terms evaluated on each network (R: N())", 560),
                    opt("lm", "lm", "network-level covariates (variables) of N()", 560),
                    opt("subset", "subset", "condition on the networks for N()", 560),
                    chk("bynet", "bynet", "one coefficient set per network")]),
         ("Layers", [chk("layers", "layers", "the networks are layers of one multilayer network"),
                     opt("lterms", "lterms", "layer terms, e.g. L(edges, ls(la&!lb)) mutualL(ls(la ; lb))", 560),
                     opt("edgecov", "edgecov", "covariate networks, c@ = one per position", 560)]),
         ("Output", [opt("level", "level", "confidence level; default 95"),
                     chk("nolog", "nolog", "suppress the progress lines")])]),
 "valued": dict(
   title="nwergm valued - ERGM for valued (count) ties (R: ergm.count)",
   first=("net", "Network", "the valued network"),
   tabs=[("Model", [opt("terms", "terms", "e.g. sum nonzero mutual(min) nodecov(x)", 560),
                    opt("reference", "reference", "poisson (default), geometric, bernoulli, binomial #, discunif # #", 300),
                    chk("summary", "summary", "only the observed statistics (e(stats)), no estimation")]),
         ("MCMC", [opt("samplesize", "samplesize", "draws per iteration; default 1000"),
                   opt("interval", "interval", "proposals between draws"),
                   opt("burnin", "burnin", "burn-in proposals"),
                   opt("maxit", "maxit", "iterations; default 25"),
                   opt("seed", "seed", "random-number seed"),
                   opt("parallel", "parallel", "chains in parallel processes (macOS, Linux)"),
                   opt("level", "level", "confidence level; default 95"),
                   chk("nolog", "nolog", "suppress the progress lines")]),
         ("Constraints", [opt("fixallbut", "fixallbut", "network: only its ties' dyads are free", 300),
                          opt("fixed", "fixed", "network: its dyads keep their values", 300),
                          opt("blockdiag", "blockdiag", "variable: ties only within the blocks", 300),
                          opt("offset", "offset", "coefficients held fixed: name value ..., e.g. nonzero -0.3", 300)]),
         ("Simulate", [opt("simulate", "simulate", "simulate # networks from the fit (or from coef())"),
                       opt("saving", "saving", "stub of the simulated networks", 300),
                       opt("coef", "coef", "coefficients to simulate from, without fitting", 300),
                       chk("gof", "gof", "goodness of fit: observed statistics against simulated"),
                       opt("gofsims", "gofsims", "simulations for gof; default 100")])]),
}

def row_y(i): return 12 + 21 * i

def gen(cmd, spec):
    nm = "nwergm_" + cmd
    out = []
    out.append("/* %s.dlg - generated by dlg/gen_simple_dialogs.py; do not edit by hand. */" % nm)
    out += ["VERSION 14.0", "SYNCHRONOUS_ONLY", "", "INCLUDE _std_xxwide", "DEFINE _dlgwd 1000", "DEFINE _dlght 360", "INCLUDE header", "",
            'HELP hlp1, view("help %s")' % nm, "RESET res1", ""]
    lists = []
    cmdbody = []
    fid, label, hint = spec["first"]
    firstid = "main_" + fid
    ntab = 0
    for ti, (tabtitle, fields) in enumerate(spec["tabs"]):
        tkey = "main" if ti == 0 else "t%d" % ti
        out.append("DIALOG %s%s" % (tkey, ', label("%s") tabtitle("%s")' % (spec["title"], tabtitle) if ti == 0 else ', tabtitle("%s")' % tabtitle))
        out.append("BEGIN")
        y = 0
        if ti == 0:
            out.append('  TEXT      tx_%s 10 %d 200 ., label("%s")' % (fid, row_y(y) + 2, label))
            out.append('  EDIT      ed_%s 215 %d 560 ., nomem' % (fid, row_y(y)))
            out.append('  TEXT      tx_h_%s 215 %d 760 ., label("%s")' % (fid, row_y(y) + 21, hint))
            y = 2
        for f in fields:
            yy = row_y(y)
            cid = f["id"]
            if f["k"] == "raw":
                out.append('  TEXT      tx_%s 10 %d 200 ., label("%s")' % (cid, yy + 2, f["label"]))
                out.append('  EDIT      ed_%s 215 %d %d ., nomem' % (cid, yy, f["width"]))
                out.append('  TEXT      tx_h_%s 215 %d 760 ., label("%s")' % (cid, yy + 21, f["hint"]))
                y += 2
                cmdbody.append(("raw", tkey, cid))
            elif f["k"] == "opt":
                out.append('  TEXT      tx_%s 10 %d 200 ., label("%s")' % (cid, yy + 2, f["label"]))
                out.append('  EDIT      ed_%s 215 %d %d ., option(%s) nomem' % (cid, yy, f["width"], f["name"]))
                out.append('  TEXT      tx_h_%s %d %d 700 ., label("%s")' % (cid, 215 + f["width"] + 10, yy + 2, f["hint"]) if f["width"] < 300 else '  TEXT      tx_h_%s 215 %d 760 ., label("%s")' % (cid, yy + 21, f["hint"]))
                y += 1 if f["width"] < 300 else 2
                cmdbody.append(("opt", tkey, cid))
            elif f["k"] == "check":
                out.append('  CHECKBOX  cx_%s 10 %d 200 ., label("%s") default(0) nomem' % (cid, yy, f["label"]))
                out.append('  TEXT      tx_h_%s 220 %d 765 ., label("%s")' % (cid, yy + 2, f["hint"]))
                y += 1
                cmdbody.append(("check", tkey, cid, f["name"]))
            elif f["k"] == "combo":
                out.append('  TEXT      tx_%s 10 %d 200 ., label("%s")' % (cid, yy + 2, f["label"]))
                out.append('  COMBOBOX  cb_%s 215 %d 150 ., dropdownlist contents(l_%s) values(l_%s_v) option(%s) nomem' % (cid, yy, cid, cid, f["name"]))
                out.append('  TEXT      tx_h_%s 375 %d 600 ., label("%s")' % (cid, yy + 2, f["hint"]))
                y += 1
                lists.append((cid, f["values"]))
                cmdbody.append(("combo", tkey, cid))
        out += ["END", ""]
    for cid, vals in lists:
        out += ["LIST l_%s" % cid, "BEGIN", '\t"(default)"'] + ["\t%s" % v for v in vals] + ["END", "", "LIST l_%s_v" % cid, "BEGIN", '\t""'] + ["\t%s" % v for v in vals] + ["END", ""]
    out += ["PROGRAM command", "BEGIN", '\tput "nwergm %s " main.ed_%s' % (cmd, fid), "\tbeginoptions"]
    for item in cmdbody:
        if item[0] == "raw":
            out.append('\t\tput " " %s.ed_%s' % (item[1], item[2]))
        elif item[0] == "opt":
            out.append("\t\toptionarg %s.ed_%s" % (item[1], item[2]))
        elif item[0] == "check":
            out += ["\t\tif %s.cx_%s {" % (item[1], item[2]), '\t\t\tput " %s"' % item[3], "\t\t}"]
        elif item[0] == "combo":
            out.append("\t\toptionarg %s.cb_%s" % (item[1], item[2]))
    out += ["\tendoptions", "\tstata", "END", ""]
    open(os.path.join(ROOT, nm + ".dlg"), "w").write("\n".join(out))

if __name__ == "__main__":
    for c, s in CMDS.items():
        gen(c, s)
        print("wrote nwergm_%s.dlg" % c)
