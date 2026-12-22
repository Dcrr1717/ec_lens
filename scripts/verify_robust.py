"""Independent checks of the robustness study. Writes results/robust/verification.txt.

1. Every delivered design is feasible, respects its track limit and has the stored nominal RMS.
2. The stored training risk of every design is what the training samples give.
3. The final P90 of the best design of N, S, R and L with the vectorised code instead of the
   compiled kernel, on the same 10 000 samples.
4. The same designs with 20 of those samples rebuilt and traced in optiland.
5. A sign-flip permutation test as a second opinion on the Wilcoxon tests.
6. The strategies of one replicate run again from its stored nominal runs: same designs.
"""
from __future__ import annotations

import argparse
import json
import logging
import warnings
from pathlib import Path

import numpy as np

from analyse_robust import MAIN, NAMES, load, log_ratio, values
from eclens.lens import evaluate
from eclens.robust import ToleranceModel, draw, monte_carlo, perturbed_batch, risk, rms_reference, robust_spec
from eclens.robust_runs import train_draws
from eclens.trace import first_order, launch_rays, pupil_grid
from eclens.variants import VARIANTS

ROOT = Path(__file__).resolve().parents[1]
KIND = {"R_mean": "mean", "R_cvar": "cvar90"}


def optiland_rms(sp, c, t, g, draws, tol):
    """RMS of the perturbed copies of one system traced by optiland."""
    import optiland.backend as be
    from optiland.rays import RealRays
    from validate_optiland_perturbed import build

    spec = robust_spec(sp.spec)
    pup = pupil_grid(spec.n_rings, spec.n_arms)
    one = np.ones(len(pup))
    ck, tk, nm, dec, tilt = perturbed_batch(sp, c, t, g, draws, tol)
    ev = evaluate(ck, tk, nm, sp.topo, spec, dec=dec, tilt=tilt, keep_rays=True)
    zep = first_order(ck, tk, nm[:, :, spec.primary], sp.topo.stop)["z_ep"]
    out = np.empty(len(ck))
    for k in range(len(ck)):
        pts = [[] for _ in spec.field_fractions]
        for w, wl in enumerate(spec.wavelengths):
            op = build(ck[k], tk[k], nm[k, :, w], dec[k], tilt[k], sp.topo.stop, ev.extra["z_img"][k], spec)
            for f, th in enumerate(spec.fields_deg):
                P, D = launch_rays(zep[k:k + 1], spec.epd, np.full(len(pup), th), pup, z_start=-10.0)
                op.surfaces.trace(RealRays(*P[0].T, *D[0].T, one, one * wl))
                pts[f].append(np.stack([be.to_numpy(op.surfaces.x[-1]).ravel(), be.to_numpy(op.surfaces.y[-1]).ravel()], 1))
        ms = 0.0
        for f, wf in enumerate(spec.field_weights):
            q = np.concatenate(pts[f])
            ms += wf * ((q - q.mean(axis=0)) ** 2).sum(axis=1).mean()
        out[k] = 1e3 * np.sqrt(ms)
    return out


def main():
    warnings.filterwarnings("ignore")
    logging.disable(logging.WARNING)
    ap = argparse.ArgumentParser()
    ap.add_argument("--folder", default=str(ROOT / "results" / "robust"))
    ap.add_argument("--raw", default=str(ROOT / "results_raw" / "robust"))
    a = ap.parse_args()
    folder = Path(a.folder)
    env = json.loads((folder / "robust_environment.json").read_text())
    base = env["base_seed"]
    D, reps = load(folder)
    sp = VARIANTS["robust"].space()
    L = []

    def say(s):
        print(s, flush=True)
        L.append(s)

    n = bad = 0
    dr = dt = dq = 0.0
    for (name, rep), r in D.items():
        d = train_draws(sp, base, rep)
        for group in ("designs", "before"):
            items = [(float(c), o) for c, o in r[group].items() if o is not None]
            if not items:
                continue
            X = sp.from_unit(np.array([o["u"] for _, o in items]))
            G = np.array([o["glass"] for _, o in items])
            ev, _ = sp.evaluate(X, G)
            for b, (cap, o) in enumerate(items):
                n += 1
                bad += int(not ev.feasible[b] or ev.track[b] > cap)
                dr = max(dr, abs(ev.rms[b] / o["rms"] - 1))
                dt = max(dt, abs(ev.track[b] - o["track"]))
            if items[0][1]["train"] is not None:
                q = risk(monte_carlo(sp, X, G, d), KIND.get(name, "p90"))
                dq = max(dq, max(abs(q[b] / o["train"] - 1) for b, (_, o) in enumerate(items)))
    say(f"1. {n} delivered designs evaluated again: {bad} infeasible or too long; nominal RMS within {dr:.1e} "
        f"(relative), track within {dt:.1e} mm")
    say(f"2. training risk evaluated again: within {dq:.1e} (relative)")
    draws = draw(np.random.default_rng([base, 999_999]), env["test_samples"], sp)
    tol = ToleranceModel()
    for name in ("N", "S", "R", "L"):
        v = values(D, reps, name, MAIN)
        rep = reps[int(np.argmin(v))]
        o = D[name, rep]["designs"][MAIN]
        g = np.array(o["glass"])
        _, (c, t, _) = sp.evaluate(sp.from_unit(np.array(o["u"])[None]), g[None])
        r = np.concatenate([rms_reference(sp, c[0], t[0], g, {k: x[i:i + 250] for k, x in draws.items()}, tol)
                            for i in range(0, env["test_samples"], 250)])
        few = {k: x[:20] for k, x in draws.items()}
        op = optiland_rms(sp, c[0], t[0], g, few, tol)
        say(f"3-4. best of {name} (replicate {rep}): stored P90 {v.min():.6f} um, vectorised code {risk(r, 'p90'):.6f} um; "
            f"optiland on 20 samples: max |difference| {np.abs(op - r[:20]).max():.1e} um")
    rng = np.random.default_rng(5)
    v = {k: values(D, reps, k, MAIN) for k in NAMES}
    pairs = {"T1": (v["S"], v["N"]), "T2": (v["R"], v["S"]), "T2c": (v["R"], v["L"]), "T2b": (v["L"], v["S"]),
             "T3S": (v["S"], values(D, reps, "S", MAIN, "train")), "T3R": (v["R"], values(D, reps, "R", MAIN, "train"))}
    flips = rng.choice([-1.0, 1.0], (200_000, len(reps)))
    for k, (x, y) in pairs.items():
        d = log_ratio(x, y)
        p = (1 + np.sum(np.abs(flips @ d) >= abs(d.sum()) - 1e-12)) / (len(flips) + 1)
        say(f"5. {k}: mean ln ratio {d.mean():+.4f} ({100 * (np.exp(d.mean()) - 1):+.1f} %), sign-flip permutation p = {p:.2g}")
    from eclens.robust_runs import load_pool, seed_of
    from eclens.strategies import SETTINGS_R, SETTINGS_S, strategy_R, strategy_S
    rep = reps[-1]
    d = train_draws(sp, base, rep)
    units = env["units"] - 9 * env["nominal_run"]
    s = strategy_S(sp, load_pool(a.raw, rep, 9), d, units, **SETTINGS_S)[0]
    r = strategy_R(sp, load_pool(a.raw, rep, 5), d, env["units"] - 5 * env["nominal_run"], seed=seed_of(base, rep, 2),
                   **SETTINGS_R)[0]
    for name, out in (("S", s), ("R", r)):
        old = D[name, rep]["designs"]
        same = all(out[c]["u"] == old[f"{c:g}"]["u"] and out[c]["train"] == old[f"{c:g}"]["train"] for c in out)
        say(f"6. replicate {rep}, {name} run again: {'the same designs, bit by bit' if same else 'DIFFERENT designs'}")
    (folder / "verification.txt").write_text("\n".join(L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
