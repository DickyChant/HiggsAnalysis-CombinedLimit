#!/usr/bin/env python3
"""A copied CMSHistSum must read the parameters it is redirected to.

RooWorkspace::import and RooWorkspace::Clone copy each node and only then
redirect the copy to the workspace's own parameters. If the copy constructor
fills CMSHistSum's cache of parameter pointers, the copy keeps reading the
parameters of the source (or deleted temporaries).

An imported and a cloned CMSHistSum are compared with one read back from a
file, which is initialized from its own parameters. Each workspace's
parameters are changed while the others keep their defaults, so a copy that
reads another object's parameters gives a different value.
"""

import sys

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")

EDGES = (0.0, 1.0, 2.0, 3.0)
TEMPLATES = ((4.0, 9.0, 2.0), (7.0, 3.0, 5.0))


def make_workspace():
    x = ROOT.RooRealVar("x", "", 0.5, EDGES[0], EDGES[-1])
    x.setBins(len(EDGES) - 1)
    keep = [x]
    funcs, rates = ROOT.RooArgList(), ROOT.RooArgList()
    for i, contents in enumerate(TEMPLATES):
        h = ROOT.TH1D("h%d" % i, "", len(EDGES) - 1, EDGES[0], EDGES[-1])
        h.SetDirectory(0)
        for b, v in enumerate(contents, 1):
            h.SetBinContent(b, v)
            h.SetBinError(b, 0.3 * v**0.5)
        f = ROOT.CMSHistFunc("func%d" % i, "", x, h)
        f.prepareStorage()
        rate = ROOT.RooRealVar("rate%d" % i, "", 1.0, 0.0, 5.0)
        funcs.add(f)
        rates.add(rate)
        keep += [h, f, rate]
    total = ROOT.CMSHistSum("total", "", x, funcs, rates)
    binpars = total.setupBinPars(0.0)
    keep += [funcs, rates, total, binpars]
    w = ROOT.RooWorkspace("w")
    getattr(w, "import")(total, ROOT.RooFit.Silence())
    params = [rates.at(i) for i in range(rates.getSize())]
    params += [binpars.at(i) for i in range(binpars.getSize()) if binpars.at(i).InheritsFrom("RooRealVar")]
    defaults = {p.GetName(): p.getVal() for p in params}
    return w, defaults, keep


def values(ws, settings, defaults):
    for name, default in defaults.items():
        ws.var(name).setVal(settings.get(name, default))
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        ws.var("x").setVal(0.5 * (lo + hi))
        out.append(ws.function("total").getVal())
    return out


def main():
    imported, defaults, keep = make_workspace()
    memory = ROOT.TMemFile("cmshistsum_copy.root", "RECREATE")
    memory.WriteObject(imported, "w")
    reference = memory.Get("w")
    cloned = imported.Clone()
    workspaces = {"imported": imported, "cloned": cloned, "file": reference}
    binpar_names = [n for n in defaults if n not in ("rate0", "rate1")]
    if not binpar_names:
        print("setupBinPars created no bin parameters")
        return 1
    cases = [
        {},
        {"rate0": 2.5},
        {"rate0": 0.7, "rate1": 1.8},
        dict({"rate1": 0.4}, **{n: 0.3 for n in binpar_names}),
    ]
    failures = 0
    for settings in cases:
        for name, ws in workspaces.items():
            for other in workspaces.values():
                if other is not ws:
                    values(other, {}, defaults)
            got = values(ws, settings, defaults)
            for o in workspaces.values():
                values(o, {}, defaults)
            expected = values(reference, settings, defaults)
            values(reference, {}, defaults)
            ok = all(abs(g - e) <= 1e-9 * max(1.0, abs(e)) for g, e in zip(got, expected))
            failures += not ok
            print("%-8s %-40s %s %s" % (name, settings or "defaults", "ok  " if ok else "FAIL",
                                        " ".join("%.6g" % v for v in got)))
    print("bin parameters:", ", ".join(binpar_names))
    if failures:
        print("%d comparisons differ from the CMSHistSum read from a file" % failures)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
