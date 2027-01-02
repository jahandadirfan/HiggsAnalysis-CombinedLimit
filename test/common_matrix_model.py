#!/usr/bin/env python3
"""Check the parameters and the yields of the model LHCHCGModels:D1.

It writes a counting datacard to the current directory and runs
text2workspace.py on it with several physics options. The yield of each process
must then be the nominal one times mu_<decay> for ggH, and times
mu_<decay> * l_<production> * l_<production>_<decay> for the others."""

import math
import subprocess
import sys

import ROOT

PRODUCTIONS = {"ggH": None, "qqH": "VBF", "WH": "WH", "ZH": "ZH", "ggZH": "ZH", "ttH": "ttH", "tHq": "ttH", "tHW": "ttH"}
# Without options, hzg shares the parameters of hgg, and hcc and hgluglu those of hbb
DECAYS = {"hww": "WW", "hzz": "ZZ", "hgg": "gamgam", "htt": "tautau", "hbb": "bb", "hzg": "gamgam", "hmm": "mumu", "hcc": "bb", "hgluglu": "bb"}
RATES = {(d, p): 1 + 0.5 * i for i, (d, p) in enumerate((d, p) for d in DECAYS for p in PRODUCTIONS)}

# (name, physics options, decays with other parameters than in DECAYS, mu_<decay> that are parameters of interest)
CASES = [
    ("default", [], {}, []),
    ("hmm_as_htt", ["dohmm=0"], {"hmm": "tautau"}, []),
    ("separate_decays", ["dohzg=1", "dohccgluglu=1"], {"hzg": "Zgam", "hcc": "cc", "hgluglu": "gluglu"}, []),
    ("fixed_hmm", ["fixDecays=hmm"], {}, ["mu_mumu"]),
]


def write_card(name):
    columns = [(d + "_13TeV", p, i - len(PRODUCTIONS) + 1, RATES[d, p]) for d in DECAYS for i, p in enumerate(PRODUCTIONS)]
    columns += [(d + "_13TeV", "bkg", 1, 100) for d in DECAYS]
    with open(name, "w") as f:
        f.write("imax *\njmax *\nkmax *\n---\n")
        f.write(" ".join(["bin"] + [d + "_13TeV" for d in DECAYS]) + "\nobservation" + " 100" * len(DECAYS) + "\n---\n")
        for label, values in zip(["bin", "process", "process", "rate"], zip(*columns)):
            f.write(" ".join([label, *map(str, values)]) + "\n")


def check(name, options, changed, fixed):
    out = f"common_matrix_model_{name}.root"
    cmd = ["text2workspace.py", "common_matrix_model.txt", "-o", out, "-m", "125", "-P", "HiggsAnalysis.CombinedLimit.LHCHCGModels:D1"]
    for option in options:
        cmd += ["--PO", option]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        return ["text2workspace.py failed:\n" + res.stderr]
    f = ROOT.TFile.Open(out)
    w = f.Get("w")
    errors = []

    decays = {**DECAYS, **changed}
    rows = {p for p in PRODUCTIONS.values() if p}
    mus = {f"mu_{d}" for d in decays.values()}
    lambdas = {f"l_{p}" for p in rows} | {f"l_{p}_{d}" for p in rows for d in decays.values()}
    found = {v.GetName() for v in w.allVars() if v.GetName().startswith(("mu_", "l_"))}
    if found != mus | lambdas:
        return [f"wrong parameters: {sorted(found ^ (mus | lambdas))} are missing or not expected"]
    pois = {v.GetName() for v in w.set("POI")}
    if pois != lambdas | set(fixed):
        errors.append(f"wrong parameters of interest: {sorted(pois ^ (lambdas | set(fixed)))} are missing or not expected")
    # the mu float and the l are constant, and all of them start at 1
    for n in sorted(found):
        v = w.var(n)
        state = (v.getVal(), v.getMin(), v.getMax(), bool(v.isConstant()))
        expected = (1, 0, 5, False) if n in mus else (1, 0, 10, True)
        if state != expected:
            errors.append(f"{n} has (value, min, max, constant) = {state}, expected {expected}")

    # a different value for each parameter shows if a yield uses the wrong one
    for i, n in enumerate(sorted(found)):
        w.var(n).setVal(0.5 + 0.03 * i)
    for (d, p), rate in RATES.items():
        expected = rate * w.var("mu_" + decays[d]).getVal()
        if PRODUCTIONS[p]:
            expected *= w.var("l_" + PRODUCTIONS[p]).getVal() * w.var(f"l_{PRODUCTIONS[p]}_{decays[d]}").getVal()
        value = w.function(f"n_exp_bin{d}_13TeV_proc_{p}").getVal()
        if not math.isclose(value, expected, rel_tol=1e-6):
            errors.append(f"yield of {p} in {d} is {value}, expected {expected}")
    f.Close()
    return errors


def main():
    write_card("common_matrix_model.txt")
    failures = []
    for name, *case in CASES:
        errors = check(name, *case)
        print(f"{name}: {'WRONG' if errors else 'OK'}")
        for error in errors[:10]:
            print("  " + error)
        if errors:
            failures.append(name)
    if failures:
        print("FAILED: " + ", ".join(failures))
        sys.exit(1)


if __name__ == "__main__":
    main()
