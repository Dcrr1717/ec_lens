"""Independent checks of the study of error levels. Writes results/levels/verification.txt.

1. Every delivered design is feasible, respects its track limit and has the stored nominal RMS.
2. The stored P90 of the 64 training samples is what those samples give.
3. The final P90 of the best designs of L and R at every level with the vectorised tracer and
   plain numpy instead of the compiled kernel, on the same 10 000 samples; 20 samples of each
   one rebuilt in optiland with a really turned image plane.
4. In the simulated lenses nothing touches the stop: smallest clearance over 2 000 copies of
   every delivered design at its own level.
5. Strategies of one replicate run again from its stored nominal runs: same designs.
6. Stability of the seven comparisons: replicates whose removal changes their significance.
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from analyse_levels import ALPHA, LEVELS, MAIN, NAMES, USEFUL, load, sign_flip, values  # noqa: E402
from analyse_robust import holm, log_ratio, paired  # noqa: E402
from validate_levels_optiland import tilted_spots  # noqa: E402

from eclens.lens import evaluate  # noqa: E402
from eclens.levels import solve  # noqa: E402
from eclens.robust import MonteCarlo, ToleranceModel, draw, perturbed_batch, risk, robust_spec  # noqa: E402
from eclens.robust_runs import train_draws  # noqa: E402
from eclens.variants import VARIANTS  # noqa: E402


def comparisons(v, keep):
    d = {f"R/{b} x{k:g}": log_ratio(v["R", k], v[b, k])[keep] for k in LEVELS for b in ("L", "S")}
    d["H3"] = d["R/L x4"] - d["R/L x1"]
    return d


def outcomes(d):
    w = holm([paired(x)["p"] for x in d.values()])
    p = holm([sign_flip(x, n=20_000) for x in d.values()])
    return {n: (a < ALPHA and b < ALPHA, a < ALPHA and b < ALPHA and np.exp(np.median(x)) <= 1 - USEFUL)
            for (n, x), a, b in zip(d.items(), w, p)}


def main():
    warnings.filterwarnings("ignore")
    logging.disable(logging.WARNING)
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "levels"))
    ap.add_argument("--raw", default=str(ROOT / "results_raw" / "levels"))
    a = ap.parse_args()
    folder, raw = Path(a.folder), Path(a.raw)
    env = json.loads((folder / "levels_environment.json").read_text())
    base = env["base_seed"]
    D, reps = load(folder)
    sp = VARIANTS["levels"].space()
    spec = robust_spec(sp.spec)
    L = []

    def say(s):
        print(s, flush=True)
        L.append(s)

    n = bad = 0
    dr = dt = dq = 0.0
    few = draw(np.random.default_rng(31), 2000, sp)
    clear = {k: np.inf for k in LEVELS}
    for (name, k, rep), r in D.items():
        tol = ToleranceModel().scaled(k)
        mc = MonteCarlo(sp, train_draws(sp, base, rep), tol, image_tilt=True)
        items = [(float(c), o, g) for g in ("designs", "before") if r[g] for c, o in r[g].items() if o]
        X = sp.from_unit(np.array([o["u"] for _, o, _ in items]))
        G = np.array([o["glass"] for _, o, _ in items])
        ev, (c, t, _) = sp.evaluate(X, G)
        done = set()
        for b, (cap, o, g) in enumerate(items):
            n += 1
            bad += int(not ev.feasible[b] or ev.track[b] > cap)
            dr = max(dr, abs(ev.rms[b] / o["rms"] - 1))
            dt = max(dt, abs(ev.track[b] - o["track"]))
            dq = max(dq, abs(float(risk(mc.system(c[b], t[b], G[b]), "p90")) / o["train"] - 1))
            key = tuple(o["u"]) + tuple(o["glass"])
            if g == "designs" and key not in done and cap == float(MAIN):
                done.add(key)
                ck, tk, nm, *_ = perturbed_batch(sp, c[b], t[b], G[b], few, tol)
                pe = evaluate(ck, tk, nm, sp.topo, spec)
                # a tilted lens brings its edge nearer by its semi-diameter times the angle
                edge = (pe.extra["sd"].max(axis=1) + spec.margin) * np.sin(np.deg2rad(tol.tilt_arcmin / 60)) * np.sqrt(2)
                clear[k] = min(clear[k], float((pe.extra["stop_clearance"].min(axis=1) - edge).min()))
    say(f"1. {n} delivered designs evaluated again: {bad} infeasible or too long; nominal RMS within {dr:.1e} "
        f"(relative), track within {dt:.1e} mm")
    say(f"2. training P90 evaluated again: within {dq:.1e} (relative)")
    draws = draw(np.random.default_rng([base, 999_999]), env["test_samples"], sp)
    for k in LEVELS:
        tol = ToleranceModel().scaled(k)
        for name in ("L", "R"):
            v = values(D, reps, name, k)
            rep = reps[int(np.argmin(v))]
            o = D[name, k, rep]["designs"][MAIN]
            g = np.array(o["glass"])
            _, (c, t, _) = sp.evaluate(sp.from_unit(np.array(o["u"])[None]), g[None])
            m = np.concatenate([tilted_spots(sp, c[0], t[0], g, {q: x[i:i + 250] for q, x in draws.items()}, tol, False)[1]
                                for i in range(0, env["test_samples"], 250)])
            op, *_ = tilted_spots(sp, c[0], t[0], g, {q: x[:20] for q, x in draws.items()}, tol)
            say(f"3. x{k:g}, best of {name} (replicate {rep}): stored P90 {v.min():.6f} um, plain numpy {risk(m, 'p90'):.6f} um; "
                f"optiland on 20 samples: largest relative difference {np.abs(m[:20] / op - 1).max():.1e}")
    say("4. smallest clearance to the stop over 2 000 copies of every design at track <= 60 mm: "
        + ", ".join(f"x{k:g} {x:.3f} mm" for k, x in clear.items()))
    rep = reps[-1]
    with tempfile.TemporaryDirectory() as tmp:
        for f in raw.glob(f"nominal_r{rep:02d}_*.npz"):
            (Path(tmp) / f.name).write_bytes(f.read_bytes())
        for name, k in (("S", 4.0), ("L", 4.0), ("R", 4.0), ("R", 1.0)):
            r, _ = solve(tmp, "levels", base, rep, k, env["units"], env["nominal_run"], **env["settings"][f"{k:g}"][name])
            old = D[name, k, rep]["designs"]
            same = all(r["designs"][c][q] == old[c][q] for c in old if old[c] for q in ("u", "glass", "rms", "train"))
            say(f"5. replicate {rep}, {name} at x{k:g} run again: {'the same designs, bit by bit' if same else 'DIFFERENT designs'}")
    v = {(m, k): values(D, reps, m, k) for m in NAMES for k in LEVELS}
    full = outcomes(comparisons(v, np.arange(len(reps))))
    out = [outcomes(comparisons(v, np.delete(np.arange(len(reps)), i))) for i in range(len(reps))]
    for m in full:
        say(f"6. {m}: significant {full[m][0]}, lower by 5 % or more {full[m][1]}; without one replicate these change in "
            f"{sum(o[m][0] != full[m][0] for o in out)} and {sum(o[m][1] != full[m][1] for o in out)} of {len(reps)} cases")
    (folder / "verification.txt").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
