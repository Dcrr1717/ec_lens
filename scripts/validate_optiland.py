"""Ray-by-ray comparison of eclens with optiland on a reference Cooke triplet."""
import numpy as np
import optiland.backend as be
from optiland import optic as oo
from eclens.glass import Catalog, LINE_F, LINE_D, LINE_C
from eclens.trace import first_order, trace_real, launch_rays, intercept

R = [22.01359, -435.76044, -22.21328, 20.29192, 79.68360, -18.39533]
T = [3.25896, 6.00755, 0.99997, 4.75041, 2.95208, 42.20778]
GL = {1: "N-SK16", 3: "F2", 5: "N-SK16"}
WL = [LINE_F, LINE_D, LINE_C]

op = oo.Optic()
op.surfaces.add(index=0, radius=be.inf, thickness=be.inf)
for i in range(6):
    kw = dict(index=i + 1, radius=R[i], thickness=T[i])
    if i + 1 in GL:
        kw["material"] = (GL[i + 1], "schott")
    if i + 1 == 4:
        kw["is_stop"] = True
    op.surfaces.add(**kw)
op.surfaces.add(index=7)
op.set_aperture(aperture_type="EPD", value=10)
op.fields.set_type(field_type="angle")
for f in (0, 14, 20):
    op.fields.add(y=f)
for i, w in enumerate(WL):
    op.wavelengths.add(value=w, is_primary=(i == 1))
op.ray_tracer.set_aiming("paraxial")

cat = Catalog()
# eclens system: surfaces L1f L1b L2f L2b stop L3f L3b
c = np.array([[1 / R[0], 1 / R[1], 1 / R[2], 1 / R[3], 0.0, 1 / R[4], 1 / R[5]]])
t = np.array([[T[0], T[1], T[2], 0.0, T[3], T[4], T[5]]])
gid = [-1, "N-SK16", -1, "F2", -1, -1, "N-SK16", -1]
ntab = cat.n_table(WL)
n_media = np.ones((1, 8, 3))
for k, g in enumerate(gid):
    if g != -1:
        n_media[0, k] = ntab[cat.index(g)]

# material indices: optiland database vs eclens files
for name in ("N-SK16", "F2"):
    m = op.surfaces[1].material_post if name == "N-SK16" else op.surfaces[3].material_post
    no = np.array([np.ravel(be.to_numpy(m.n(w)))[0] for w in WL])
    print(f"{name}: max |n_optiland - n_eclens| = {np.abs(no - ntab[cat.index(name)]).max():.2e}")

fo = first_order(c, t, n_media[:, :, 1], stop=4)
print(f"EFL  optiland {float(op.paraxial.f2()):.10f}  eclens {fo['efl'][0]:.10f}")
print(f"EPL  optiland {float(op.paraxial.EPL()):.10f}  eclens {fo['z_ep'][0]:.10f}")

rng = np.random.default_rng(1)
worst = 0.0
for w_i, w in enumerate(WL):
    for Hy in (0.0, 0.7, 1.0):
        Px = rng.uniform(-0.7, 0.7, 40)
        Py = rng.uniform(-0.7, 0.7, 40)
        op.trace_generic(np.zeros_like(Px), np.full_like(Px, Hy), Px, Py, w)
        xo = be.to_numpy(op.surface_group.x[-1]); yo = be.to_numpy(op.surface_group.y[-1])
        P0, D0 = launch_rays(fo["z_ep"], 10.0, np.full(Px.size, 20.0 * Hy), np.stack([Px, Py], 1))
        nr = np.repeat(n_media[:, :, w_i:w_i + 1], Px.size, axis=2)
        Pq, Dq, h, ok = trace_real(c, t, nr, P0, D0)
        z_img = np.array([t[0].sum()])
        xe, ye = intercept(Pq, Dq, z_img)
        d = max(np.abs(xe[0] - xo).max(), np.abs(ye[0] - yo).max())
        worst = max(worst, d)
        assert ok.all()
print(f"max |image intercept difference| over 360 rays: {worst:.2e} mm")
