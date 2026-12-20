"""Optical glass catalogue read from the refractiveindex.info database (CC0).

Each glass file gives a Sellmeier dispersion formula (relative to air at 20 C),
the Schott thermal-dispersion constants (D0, D1, D2, E0, E1, lambda_tk), the
linear thermal expansion coefficient and the density. The files shipped in
``data/glass/schott`` come unchanged from the commit named in ``SOURCE.md``.

Temperature model (Schott TIE-19, the same model optical design codes use):

    n_abs(lambda, T0) = n_rel(lambda, T0) * n_air(lambda, T0)
    dn_abs = (n_rel^2 - 1) / (2 n_rel) * (D0 dT + D1 dT^2 + D2 dT^3
                                          + (E0 dT + E1 dT^2) / (lambda^2 - lambda_tk^2))
    n_rel(lambda, T) = (n_abs(lambda, T0) + dn_abs) / n_air(lambda, T)

with T0 = 20 C and the air index of Edlen's formula at 1 atm. Wavelengths are in
micrometres throughout this module.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "glass" / "schott"

# Fraunhofer lines used for the merit function and the Abbe number (micrometres).
LINE_F = 0.4861327
LINE_D = 0.5875618
LINE_C = 0.6562725
T_REF = 20.0  # catalogue reference temperature, Celsius


def air_index(wl_um, temp_c=T_REF, pressure_atm=1.0):
    """Refractive index of dry air (Edlen 1953 form, as used by Schott and Zemax)."""
    wl = np.asarray(wl_um, dtype=float)
    s2 = 1.0 / wl**2
    n15 = 1.0 + 1e-8 * (6432.8 + 2949810.0 / (146.0 - s2) + 25540.0 / (41.0 - s2))
    return 1.0 + (n15 - 1.0) * pressure_atm / (1.0 + 3.4785e-3 * (np.asarray(temp_c) - 15.0))


@dataclass(frozen=True)
class Glass:
    name: str
    nd: float
    vd: float
    density: float          # kg / m^3
    alpha: float            # 1 / K, linear thermal expansion (-30 .. +70 C)
    sellmeier_b: tuple      # (B1, B2, B3)
    sellmeier_c: tuple      # (C1, C2, C3) in um^2
    thermal: tuple          # (D0, D1, D2, E0, E1, lambda_tk)

    def n_catalog(self, wl_um):
        """Index relative to air at 20 C and 1 atm (the catalogue convention)."""
        wl2 = np.asarray(wl_um, dtype=float) ** 2
        b = self.sellmeier_b
        c = self.sellmeier_c
        n2 = 1.0 + sum(b[i] * wl2 / (wl2 - c[i]) for i in range(3))
        return np.sqrt(n2)

    def n(self, wl_um, temp_c=T_REF):
        """Index relative to the surrounding air at temperature ``temp_c``."""
        wl = np.asarray(wl_um, dtype=float)
        n_rel0 = self.n_catalog(wl)
        if np.all(np.asarray(temp_c) == T_REF):
            return n_rel0
        d0, d1, d2, e0, e1, ltk = self.thermal
        dt = np.asarray(temp_c, dtype=float) - T_REF
        dn_abs = (n_rel0**2 - 1.0) / (2.0 * n_rel0) * (
            d0 * dt + d1 * dt**2 + d2 * dt**3 + (e0 * dt + e1 * dt**2) / (wl**2 - ltk**2)
        )
        n_abs = n_rel0 * air_index(wl, T_REF) + dn_abs
        return n_abs / air_index(wl, temp_c)


def load_glass(path: Path) -> Glass:
    y = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    formula = y["DATA"][0]
    if formula["type"] != "formula 2":
        raise ValueError(f"{path.name}: expected Sellmeier 'formula 2', got {formula['type']}")
    coef = [float(v) for v in str(formula["coefficients"]).split()]
    if len(coef) != 7 or coef[0] != 0.0:
        raise ValueError(f"{path.name}: unexpected Sellmeier coefficients {coef}")
    props = y["PROPERTIES"]
    therm = props["thermal_dispersion"][0]
    if therm["type"] != "formula A":
        raise ValueError(f"{path.name}: unexpected thermal formula {therm['type']}")
    tcoef = tuple(float(v) for v in str(therm["coefficients"]).split())
    # expansion coefficient of the -30..+70 C range (243..343 K)
    alpha = None
    for entry in props["thermal_expansion"]:
        lo, hi = (float(v) for v in str(entry["temperature_range"]).split())
        if lo == 243 and hi == 343:
            alpha = float(entry["value"])
    if alpha is None:
        raise ValueError(f"{path.name}: no -30..+70 C expansion coefficient")
    return Glass(
        name=path.stem,
        nd=float(props["nd"]),
        vd=float(props["Vd"]),
        density=float(props["density"][0]["value"]),
        alpha=alpha,
        sellmeier_b=(coef[1], coef[3], coef[5]),
        sellmeier_c=(coef[2], coef[4], coef[6]),
        thermal=tcoef,
    )


class Catalog:
    """An ordered list of glasses; a design refers to a glass by its position."""

    def __init__(self, names=None, folder: Path = DATA_DIR):
        files = sorted(Path(folder).glob("*.yml"))
        glasses = {f.stem: load_glass(f) for f in files}
        if names is None:
            names = sorted(glasses, key=lambda k: (glasses[k].nd, -glasses[k].vd))
        self.glasses = [glasses[k] for k in names]
        self.names = [g.name for g in self.glasses]
        self.nd = np.array([g.nd for g in self.glasses])
        self.vd = np.array([g.vd for g in self.glasses])
        self.density = np.array([g.density for g in self.glasses])
        self.alpha = np.array([g.alpha for g in self.glasses])

    def __len__(self):
        return len(self.glasses)

    def index(self, name):
        return self.names.index(name)

    def n_table(self, wavelengths_um, temp_c=T_REF):
        """Array (n_glasses, n_wavelengths) of indices relative to air."""
        wl = np.asarray(wavelengths_um, dtype=float)
        return np.stack([g.n(wl, temp_c) for g in self.glasses])

    def nearest(self, nd, vd):
        """Index of the catalogue glass closest to (nd, vd) on the normalised glass map."""
        span_n = self.nd.max() - self.nd.min()
        span_v = self.vd.max() - self.vd.min()
        d2 = ((self.nd[None, :] - np.atleast_1d(nd)[:, None]) / span_n) ** 2 + (
            (self.vd[None, :] - np.atleast_1d(vd)[:, None]) / span_v
        ) ** 2
        return np.argmin(d2, axis=1)
