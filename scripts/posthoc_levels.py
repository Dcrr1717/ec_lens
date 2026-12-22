"""Checks decided after seeing the results of the study of error levels (not pre-registered).

1. Which final scores contain samples with a failed ray.
2. What choosing by P90 is worth: the design of L against the best nominal design of the same
   search, both on the 10 000 unseen samples.
3. L against S with the two tests of the study, without correction.

Writes results/levels/posthoc.md and posthoc.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from analyse_levels import LEVELS, MAIN, NAMES, counts, load, med, show, test, values  # noqa: E402
from analyse_robust import log_ratio  # noqa: E402

from eclens.levels import score, searched_pool  # noqa: E402
from eclens.robust import draw  # noqa: E402
from eclens.strategies import shortlist  # noqa: E402
from eclens.variants import VARIANTS  # noqa: E402


def main():
    folder, raw = ROOT / "results" / "levels", ROOT / "results_raw" / "levels"
    env = json.loads((folder / "levels_environment.json").read_text())
    base = env["base_seed"]
    D, reps = load(folder)
    sp = VARIANTS["levels"].space()
    L = ["# Study of error levels: checks decided after the results", "",
         "Not pre-registered. All numbers come from `scripts/posthoc_levels.py`.", "", "## Samples with a failed ray", ""]
    n_scores = own = 0
    for (n, k, r), run in sorted(D.items()):
        for cap, o in run["designs"].items():
            for what, t in o["test"].items():
                n_scores += 1
                if t["failed"]:
                    own += what in ("own", "own_few", "focus", "last_lens")
                    L.append(f"- {n} x{k:g}, replicate {r}, track <= {cap} mm, measured '{what}': {t['failed']} samples.")
    L += ["", f"{n_scores} final scores in total; {own} of those listed are at the level the strategy worked for. A failed "
          "sample counts as an infinite spot, so it raises the P90 only if more than one in ten fail.", "",
          "## What choosing by the built lens is worth", "",
          "L against the design with the best nominal spot of the same search (track <= 60 mm, unseen samples). "
          "The choice costs 10 % of the units left after the nominal runs.", "",
          "| Level | best nominal: spot | its P90 | L: spot | its P90 | change | lower / equal / higher |", "|---|---|---|---|---|---|---|"]
    d = draw(np.random.default_rng([base, 999_999]), env["test_samples"], sp)
    nominal = []
    for r in reps:
        pool, _ = searched_pool(raw, "levels", base, r, 5, 0.9 * (env["units"] - 5 * env["nominal_run"]))
        i = shortlist(pool, float(MAIN), 1)[0]
        o = {"u": pool.u[i].tolist(), "glass": pool.glass[i].tolist()}
        nominal.append(dict(o, rms=float(pool.rms[i]), **{f"x{k:g}": score(sp, o, d, k)["p90"] for k in LEVELS}))
    out = {"best_nominal_of_L": nominal, "choice": {}, "L_S": {}}
    for k in LEVELS:
        x, v = np.array([o[f"x{k:g}"] for o in nominal]), values(D, reps, "L", k)
        t = test(log_ratio(v, x))
        out["choice"][f"x{k:g}"] = t
        L.append(f"| x{k:g} | {med([o['rms'] for o in nominal]):.3f} | {med(x):.3f} | {med(values(D, reps, 'L', k, what='rms')):.3f} "
                 f"| {med(v):.3f} | {show(t)} | {counts(t)} |")
    L += ["", "## L against S", "", "| Level | Change | Counts | p Wilcoxon | p permutation |", "|---|---|---|---|---|"]
    for k in LEVELS:
        t = test(log_ratio(values(D, reps, "L", k), values(D, reps, "S", k)))
        out["L_S"][f"x{k:g}"] = t
        L.append(f"| x{k:g} | {show(t)} | {counts(t)} | {t['p']:.2g} | {t['p_perm']:.2g} |")
    L += ["", "The p values are not corrected for several tests."]
    (folder / "posthoc.md").write_text("\n".join(L) + "\n", encoding="utf-8", newline="\n")
    (folder / "posthoc.json").write_text(json.dumps(out, indent=1) + "\n", newline="\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
