"""Build the compact data bundle embedded in the research website."""
import json, math, sys
import numpy as np
sys.path.insert(0, ".")
from primelab.wheel import wheel_T_many
from primelab.numtheory import euler_phi

R = lambda n: json.load(open(f"results/{n}.json"))
res, wh, races, gaps, pairs, gb, cnt = (R("residues"), R("wheel"), R("races"),
                                        R("gaps"), R("pairs"), R("goldbach"), R("counting"))
r4 = lambda a, k=4: [round(float(v), k) for v in a]
out = {}
L = res["window_lnx"]
out["lnx"] = r4(L, 3)
out["mods"] = {}
ys = [2, 3, 5, 7, 11, 13, 17, 19]
for qs, d in res["moduli"].items():
    q = int(qs)
    entry = {"res": d["residues"], "data": [[r4(row, 5) for row in T] for T in d["mats"]],
             "rows": d["row_counts"], "model": {}}
    W0 = 1
    for y in ys:
        W0 *= y
        W = W0 * q // math.gcd(W0, q)
        if euler_phi(W) * len(d["residues"]) > 8e7:
            continue
        P = wheel_T_many(W, q, [(W / euler_phi(W)) / l for l in L])
        entry["model"][str(y)] = {"W": W, "T": [[r4(row, 5) for row in M] for M in P]}
    out["mods"][qs] = entry
    print("q", q, "done", flush=True)
idx = np.unique(np.round(np.geomspace(1, len(races["mod4"]["xs"]) - 1, 900)).astype(int))
out["races"] = {k: {"x": [races[k]["xs"][i] for i in idx], "E": r4([races[k]["E"][i] for i in idx], 3)}
                for k in ("mod4", "mod3")}
sw = np.array(gaps["spectrum_window"], float)
out["gaps"] = {"g": list(range(2, 121, 2)), "share": r4((sw[2:121:2] / sw.sum()).tolist(), 5)}
out["pairs"] = {"h": pairs["hs"], "ratio": r4([pairs["ratio_at_X"][str(h)] for h in pairs["hs"]], 6),
                "rel": r4([pairs["counts"][str(h)][-1] / pairs["counts"]["2"][-1] for h in pairs["hs"]], 4),
                "sing": r4([pairs["singular"][str(h)] / pairs["singular"]["2"] for h in pairs["hs"]], 4)}
c = gb["comet"]
k = np.unique(np.round(np.linspace(0, len(c["N"]) - 1, 3000)).astype(int))
out["comet"] = {"N": [c["N"][i] for i in k], "r": [c["r"][i] for i in k],
                "p": [round(c["pred"][i], 1) for i in k]}
out["pmin"] = [[x["n2"], x["pmin"]] for x in gb["pmin_records"]]
out["counting"] = [[t["x"], t["pi"], round(t["li_minus_pi"], 1), round(t["R_minus_pi"], 1)] for t in cnt["table"]]
json.dump(out, open("web/data.json", "w"), separators=(",", ":"))
print("bytes", len(json.dumps(out)))

# assemble the site served by GitHub Pages
t = open("web/template.html").read()
open("docs/index.html", "w").write(t.replace("/*DATA*/null", json.dumps(out, separators=(",", ":"))))
