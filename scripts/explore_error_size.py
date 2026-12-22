"""Exploration that led to the study of error levels. Nothing is optimised here.

It uses the designs stored by the first robustness study (track <= 60 mm), which were all
chosen for its own tolerances (x1), and measures
  1. how well the nominal spot predicts the P90 of the built lens when the errors grow,
  2. what two more compensators change: turning the image plane, moving the last lens,
  3. how large a difference between R and L that study could have seen.
Seen before the pre-registration of the new study, which discloses it.

Writes results/robust/exploration.md and exploration.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from analyse_robust import load, log_ratio, values  # noqa: E402

from eclens.robust import MonteCarlo, ToleranceModel, draw, risk  # noqa: E402
from eclens.variants import VARIANTS  # noqa: E402

LEVELS = (1, 2, 4)


def main():
    folder = ROOT / "results" / "robust"
    D, reps = load(folder)
    sp = VARIANTS["robust"].space()
    d = log_ratio(values(D, reps, "R", "60"), values(D, reps, "L", "60"))
    power = 2.8 * d.std(ddof=1) / np.sqrt(len(d))
    designs = {}
    for (n, r), run in D.items():
        q = run["designs"]["60"]
        designs.setdefault((tuple(q["u"]), tuple(q["glass"])), q["rms"])
    X = np.array([sp.from_unit(np.array(u)[None])[0] for u, _ in designs])
    G = np.array([g for _, g in designs])
    nom = np.array(list(designs.values()))
    _, (c, t, _) = sp.evaluate(X, G)
    smp = draw(np.random.default_rng(777), 2000, sp)
    few = {k: v[:400] for k, v in smp.items()}
    out = {"designs": len(X), "detectable_ln_ratio_80_percent_power": float(power), "levels": {},
           "nominal": nom.round(4).tolist(), "p90": {}}
    L = ["# Exploration: does the nominal spot predict the built lens?", "",
         f"{len(X)} different designs of the first robustness study (track <= 60 mm), all of them chosen for x1. "
         "Nothing was optimised. 2 000 samples per design; 400 where the last lens moves.", "",
         "| Errors | Compensators | P90 / nominal spot (median) | rank correlation of nominal spot and P90 | median P90 (um) |",
         "|---|---|---|---|---|"]
    for k in LEVELS:
        tol = ToleranceModel().scaled(k)
        rows = {}
        for name, s, tilt, move in (("refocus", smp, False, False), ("+ turn of the image plane", smp, True, False),
                                    ("+ last lens", few, True, True)):
            mc = MonteCarlo(sp, s, tol, image_tilt=tilt)
            P = np.array([risk((mc.system_last_lens if move else mc.system)(c[i], t[i], G[i]), "p90") for i in range(len(X))])
            assert np.isfinite(P).all()
            if name.startswith("+ turn"):
                out["p90"][f"x{k}"] = P.round(4).tolist()
            rows[name] = [float(np.median(P / nom)), float(spearmanr(nom, P)[0]), float(np.median(P))]
            L.append(f"| x{k} | {name} | {rows[name][0]:.2f} | {rows[name][1]:+.2f} | {rows[name][2]:.2f} |")
        out["levels"][f"x{k}"] = rows
    L += ["", f"With 25 replicates, the first study could see a difference between R and L of about {100 * power:.1f} % "
          "(80 % power, before the correction for several tests)."]
    (folder / "exploration.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    (folder / "exploration.json").write_text(json.dumps(out) + "\n", newline="\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
