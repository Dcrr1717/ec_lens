"""Which errors matter most: Sobol indices by groups of errors, for four designs.

Designs: the reference triplet and, at track <= 60 mm, the designs of N, R and L from the
replicate whose final P90 is the median of its strategy. Output variable: RMS spot (um) of
the perturbed system. Eight groups: radius, thickness, air space, index, Abbe number,
decentre, tilt, temperature. Saltelli sampling with groups and the estimators of SALib;
95 % intervals from its bootstrap.

Writes results/robust/sensitivity.md and sensitivity.json.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from SALib.analyze import sobol as sobol_analyze
from SALib.sample import sobol as sobol_sample

from analyse_robust import MAIN, load, values
from eclens.robust import GROUPS, MonteCarlo, draw_shapes, standardise
from eclens.variants import VARIANTS

ROOT = Path(__file__).resolve().parents[1]
LABEL = {"radius": "radius", "thickness": "lens thickness", "air": "air space", "index": "refractive index",
         "abbe": "Abbe number", "decentre": "decentre", "tilt": "tilt", "temp": "temperature"}


def to_draws(U, shapes):
    out, k = {}, 0
    for g in GROUPS:
        m = int(np.prod(shapes[g], dtype=int))
        x = U[:, k:k + m].reshape((len(U),) + shapes[g])
        out[g] = x if g == "temp" else standardise(x)
        k += m
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "robust"))
    ap.add_argument("--n", type=int, default=4096)
    a = ap.parse_args()
    folder = Path(a.folder)
    v = VARIANTS["robust"]
    space = v.space()
    D, reps = load(folder)
    xc, g = v.reference(space)
    designs = [("reference triplet", xc[0], g[0])]
    for n in ("N", "R", "L"):
        p = values(D, reps, n, MAIN)
        i = int(np.argsort(p, kind="stable")[(len(p) - 1) // 2])
        o = D[n, reps[i]]["designs"][MAIN]
        designs.append((f"{n}, replicate {reps[i]}", space.from_unit(np.array(o["u"])[None])[0], np.array(o["glass"])))
    shapes = draw_shapes(space)
    names, groups = [], []
    for gr in GROUPS:
        for j in range(int(np.prod(shapes[gr], dtype=int))):
            names.append(f"{gr}{j}")
            groups.append(gr)
    prob = {"num_vars": len(names), "names": names, "groups": groups, "bounds": [[0.0, 1.0]] * len(names)}
    eps = 1e-12                                   # keep the inverse normal away from 0 and 1
    U = np.clip(sobol_sample.sample(prob, a.n, calc_second_order=False, seed=20261223), eps, 1 - eps)
    mc = MonteCarlo(space, to_draws(U, shapes))
    L = ["# Sensitivity of the spot to each group of errors", "",
         f"Sobol indices by groups, {len(U)} systems per design (base sample {a.n}), tolerances of the model. "
         "First order S1: share of the variance of the RMS spot explained by that group alone. "
         "Total ST: with its interactions. In brackets, half width of the 95 % interval.", ""]
    out = {}
    for name, x, gl in designs:
        ev, (c, t, _) = space.evaluate(x[None], gl[None])
        y = mc.system(c[0], t[0], gl)
        assert np.isfinite(y).all()
        r = sobol_analyze.analyze(prob, y, calc_second_order=False, seed=1)
        out[name] = {"nominal": float(ev.rms[0]), "track": float(ev.track[0]), "mean": float(y.mean()),
                     "std": float(y.std()), "glasses": [space.catalog.names[i] for i in gl],
                     "S1": dict(zip(GROUPS, map(float, r["S1"]))), "ST": dict(zip(GROUPS, map(float, r["ST"]))),
                     "S1_conf": dict(zip(GROUPS, map(float, r["S1_conf"]))),
                     "ST_conf": dict(zip(GROUPS, map(float, r["ST_conf"])))}
        d = out[name]
        L += [f"## {name}", "", f"{' / '.join(d['glasses'])}, nominal {d['nominal']:.3f} um, track {d['track']:.2f} mm; "
              f"with errors: mean {d['mean']:.3f} um, standard deviation {d['std']:.3f} um.", "",
              "| Errors | S1 | ST |", "|---|---|---|"]
        for gr in sorted(GROUPS, key=lambda q: -d["ST"][q]):
            L.append(f"| {LABEL[gr]} | {d['S1'][gr]:.3f} [{d['S1_conf'][gr]:.3f}] | {d['ST'][gr]:.3f} [{d['ST_conf'][gr]:.3f}] |")
        L.append("")
    (folder / "sensitivity.md").write_text("\n".join(L), encoding="utf-8")
    (folder / "sensitivity.json").write_text(json.dumps(out, indent=1) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
