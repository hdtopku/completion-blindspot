"""Experiment A: one completion output, two references, opposite verdicts.

On the main facade of the largest wall in FZK-Haus:
  1. inject a known Gaussian bulge along the wall normal (amplitude A, scale sigma);
  2. mark the bulge region as unobserved with an occlusion mask
     (scaffolding, attached equipment, render/plaster covering);
  3. complete by design prior: fill the occluded area with points on the
     as-designed plane;
  4. evaluate the completed surface against two references:
       - the design model   (the only reference available in deployment)
       - the true deformed surface (ground truth; available in experiments only)

This module also provides the shared geometry and deformation model used by
detectability.py.

Outputs: results/blindspot_table.csv, results/blindspot.png

Run: python blindspot.py
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

import ifcopenshell
import ifcopenshell.geom
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy import ndimage

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
# Override with the FZK_IFC environment variable if the model lives elsewhere.
IFC_PATH = Path(os.environ.get("FZK_IFC", HERE / "data" / "AC20-FZK-Haus.ifc"))

POINTS_PER_SQM = 2500        # sampling density, close to a real TLS wall scan
SIGMA_FRAC = 0.06            # reference defect scale = fraction of the short wall side
TOL_MM = 15.0                # LOA30 tolerance

AMPLITUDES_MM = (10, 25, 50, 100)
RADIUS_OVER_SIGMA = (1.0, 1.5, 2.0, 3.0)
DEMO_CASE = (50, 3.0)        # row shown in the 2x2 figure


# ------------------------------------------------------------------ geometry


def triangle_areas(verts, faces):
    a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)


def triangle_normals(verts, faces):
    a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    n = np.cross(b - a, c - a)
    return n / np.maximum(np.linalg.norm(n, axis=1), 1e-12)[:, None], 0.5 * np.linalg.norm(n, axis=1)


def pick_largest_wall(ifc, settings):
    """Return (verts, faces, GlobalId) of the IfcWall with the largest area."""
    best = None
    for wall in ifc.by_type("IfcWall"):
        try:
            shape = ifcopenshell.geom.create_shape(settings, wall)
        except Exception:
            continue
        v = np.array(shape.geometry.verts, dtype=float).reshape(-1, 3)
        f = np.array(shape.geometry.faces, dtype=int).reshape(-1, 3)
        if len(v) == 0 or len(f) == 0:
            continue
        area = triangle_areas(v, f).sum()
        if best is None or area > best[0]:
            best = (area, v, f, wall.GlobalId)
    if best is None:
        raise RuntimeError("No usable IfcWall geometry found in the IFC model")
    print(f"Selected wall GlobalId={best[3]}, surface area {best[0]:.2f} m2")
    return best[1], best[2], best[3]


def main_face_mask(verts, faces):
    """Find the largest set of coplanar triangles (the wall's main facade)."""
    normals, areas = triangle_normals(verts, faces)
    i = int(np.argmax(areas))
    n0, p0 = normals[i], verts[faces[i, 0]]
    parallel = np.abs(normals @ n0) > np.cos(np.deg2rad(5.0))
    coplanar = np.abs((verts[faces[:, 0]] - p0) @ n0) < 0.01
    return parallel & coplanar, n0, p0


def plane_basis(n):
    n = n / np.linalg.norm(n)
    seed = np.array([1.0, 0.0, 0.0]) if abs(n[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(n, seed)
    u /= np.linalg.norm(u)
    return u, np.cross(n, u)


def sample_on_triangles(verts, faces, density, seed=0):
    """Uniform sampling on triangles, proportional to area."""
    rng = np.random.default_rng(seed)
    areas = triangle_areas(verts, faces)
    n = max(int(round(areas.sum() * density)), 100)
    idx = rng.choice(len(faces), size=n, p=areas / areas.sum())
    r1, r2 = np.sqrt(rng.random(n)), rng.random(n)
    a, b, c = verts[faces[idx, 0]], verts[faces[idx, 1]], verts[faces[idx, 2]]
    return (1 - r1)[:, None] * a + (r1 * (1 - r2))[:, None] * b + (r1 * r2)[:, None] * c


def interior_point(uv, sigma):
    """Find the point of the solid wall region farthest from any boundary.

    Uses the maximum of the distance transform (centre of the largest inscribed
    circle) rather than the centroid of the eroded region: the centroid is
    pulled towards the opening by the large notch, which would place the bulge
    centre on the window edge with half of its radius falling into the hole.
    """
    cell = max(sigma / 4.0, 1e-3)
    lo = uv.min(axis=0) - 2.0 * cell
    hi = uv.max(axis=0) + 2.0 * cell
    nx = max(int(np.ceil((hi[0] - lo[0]) / cell)) + 1, 4)
    ny = max(int(np.ceil((hi[1] - lo[1]) / cell)) + 1, 4)
    occ = np.zeros((ny, nx), dtype=bool)
    xi = np.clip(((uv[:, 0] - lo[0]) / cell).astype(int), 0, nx - 1)
    yi = np.clip(((uv[:, 1] - lo[1]) / cell).astype(int), 0, ny - 1)
    occ[yi, xi] = True
    dist = ndimage.distance_transform_edt(occ)   # distance to the nearest empty cell
    iy, ix = np.unravel_index(int(np.argmax(dist)), dist.shape)
    target = np.array([ix * cell + lo[0], iy * cell + lo[1]])
    return uv[int(np.argmin(np.linalg.norm(uv - target, axis=1)))]


def build_patch():
    """Sample the main facade of the largest wall; return planar 2-D coords uv (m)."""
    ifc = ifcopenshell.open(str(IFC_PATH))
    settings = ifcopenshell.geom.settings()
    settings.set(settings.USE_WORLD_COORDS, True)

    verts, faces, _ = pick_largest_wall(ifc, settings)
    mask, n0, p0 = main_face_mask(verts, faces)
    face_idx = np.where(mask)[0]
    remap = -np.ones(len(verts), dtype=int)
    used = np.unique(faces[face_idx])
    remap[used] = np.arange(len(used))
    pts = sample_on_triangles(verts[used], remap[faces[face_idx]], POINTS_PER_SQM)
    print(f"Main facade triangles {mask.sum()}/{len(faces)}, area "
          f"{triangle_areas(verts, faces)[mask].sum():.2f} m2, {len(pts)} sampled points")

    n = n0 / np.linalg.norm(n0)
    if np.mean((pts - p0) @ n) < 0:      # make the normal point outwards
        n = -n
    u, w = plane_basis(n)
    return np.column_stack([(pts - p0) @ u, (pts - p0) @ w])


def short_side(uv):
    return float((uv.max(axis=0) - uv.min(axis=0)).min())


def loa_tier(dist_m):
    """Map a single deviation reading (metres) to an LOA tier of Table 5.

    Note: LOA is formally defined as "95% of points within tolerance", so strict
    acceptance should be judged on p95. This helper only converts one deviation
    value into a tier label; it does not choose a quantile. Whether max or p95
    is passed in is up to the caller, and the two mean different things.
    """
    mm = dist_m * 1000.0
    if mm <= 1:
        return "LOA50"
    if mm <= 5:
        return "LOA40"
    if mm <= 15:
        return "LOA30"
    if mm <= 50:
        return "LOA20"
    return "LOA10"


# -------------------------------------------------- shared deformation model


def gaussian_bulge(uv, centre, sigma, amp_mm):
    """Gaussian bulge peaked at `centre`, along the wall normal; height field (m)."""
    r = np.linalg.norm(uv - centre, axis=1)
    return (amp_mm / 1000.0) * np.exp(-(r ** 2) / (2.0 * sigma ** 2))


# ----------------------------------------------------- Experiment A: two refs


def run_case(uv, short, amp_mm, radius_over_sigma):
    """Inject deformation + occlusion + design-prior completion.

    Returns (metrics row, intermediate state for plotting).
    """
    sigma = SIGMA_FRAC * short
    radius = radius_over_sigma * sigma
    centre = interior_point(uv, sigma)       # the wall has a window; pick a deep interior point

    h = gaussian_bulge(uv, centre, sigma, amp_mm)
    observed = np.linalg.norm(uv - centre, axis=1) > radius
    artificial = ~observed

    # Completion: unobserved area is filled with points on the design plane (z = 0)
    z_done = np.where(observed, h, 0.0)
    d_design = np.abs(z_done)

    # Truth reference: approximate point-to-surface distance to the deformed surface
    grad = h[:, None] * (-(uv - centre) / sigma ** 2)
    d_truth = np.abs(z_done - h) / np.sqrt(1.0 + (grad ** 2).sum(axis=1))

    rec = {
        "amplitude_mm": amp_mm,
        "radius_over_sigma": radius_over_sigma,
        "radius_m": radius,
        "sigma_m": sigma,
        "occluded_pct": 100.0 * (1.0 - observed.mean()),
        "design_max_mm": 1000 * d_design.max(),
        "design_p95_mm": 1000 * np.percentile(d_design, 95),
        "design_tier": loa_tier(d_design.max()),
        "truth_max_mm": 1000 * d_truth.max(),
        "truth_p95_mm": 1000 * np.percentile(d_truth, 95),
        "truth_tier": loa_tier(d_truth.max()),
        # deformation claimed by completion inside the occluded region
        # (artificial points sit on the design plane, hence 0)
        "claimed_deformation_mm": 1000 * np.abs(z_done[artificial]).max(),
        "true_deformation_mm": 1000 * h[artificial].max(),
        # the design reference only sees the tail of the bulge;
        # underestimate factor = true deformation / max deviation read against design
        "underestimate_x": float(h[artificial].max() / max(d_design.max(), 1e-12)),
    }
    state = dict(uv=uv, h=h, observed=observed, centre=centre, radius=radius,
                 sigma=sigma, d_design=d_design, d_truth=d_truth)
    return rec, state


def figure_blindspot(state, cfg, out_png):
    """2x2 spatial fields: truth / occluded scan / vs design / vs truth."""
    uv, h = state["uv"], state["h"]
    centre, radius, sigma = state["centre"], state["radius"], state["sigma"]
    d_design, d_truth, observed = state["d_design"], state["d_truth"], state["observed"]

    fig, axes = plt.subplots(2, 2, figsize=(11, 9), constrained_layout=True)
    vmax = max(cfg["amplitude_mm"], 1.0)
    half = 4.0 * sigma      # zoom near the bulge; a 1 m bulge is invisible on a 12 m wall
    xmin, xmax, ymin, ymax = (centre[0] - half, centre[0] + half,
                              centre[1] - half, centre[1] + half)

    def field(ax, val, title, mask=None, label=""):
        """Bin scattered points onto a regular grid before rendering."""
        mask = np.ones(len(uv), bool) if mask is None else mask
        n = 80
        acc, cnt = np.zeros((n, n)), np.zeros((n, n), dtype=int)
        xi = ((uv[mask, 0] - xmin) / (xmax - xmin) * (n - 1)).astype(int)
        yi = ((uv[mask, 1] - ymin) / (ymax - ymin) * (n - 1)).astype(int)
        ok = (xi >= 0) & (xi < n) & (yi >= 0) & (yi < n)
        np.add.at(acc, (yi[ok], xi[ok]), val[mask][ok])
        np.add.at(cnt, (yi[ok], xi[ok]), 1)
        img = np.divide(acc, cnt, out=np.full_like(acc, np.nan), where=cnt > 0)
        im = ax.imshow(img, origin="lower", extent=[xmin, xmax, ymin, ymax],
                       cmap="viridis", vmin=0, vmax=vmax, interpolation="nearest")
        ax.add_patch(Circle(centre, radius, fill=False, ec="red", ls="--", lw=1.5))
        ax.set(xlim=(xmin, xmax), ylim=(ymin, ymax), aspect="equal",
               xlabel="u (m)", ylabel="v (m)", title=title)
        ax.title.set_fontsize(9.5)
        ax.xaxis.label.set_fontsize(8)
        ax.yaxis.label.set_fontsize(8)
        ax.tick_params(labelsize=7)
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="mm").ax.tick_params(labelsize=7)
        if label:
            ax.text(0.03, 0.97, label, transform=ax.transAxes, va="top", fontsize=8,
                    bbox=dict(fc="white", ec="none", alpha=0.85))

    field(axes[0, 0], h * 1000, "(a) Ground truth: real bulge",
          label=f"peak {cfg['amplitude_mm']:.0f} mm")
    field(axes[0, 1], h * 1000, "(b) Simulated scan: bulge is occluded",
          mask=observed, label=f"unobserved {cfg['occluded_pct']:.1f}% of face")
    field(axes[1, 0], d_design * 1000, "(c) Completed vs DESIGN (deployment reference)",
          label=f"max {cfg['design_max_mm']:.2f} mm")
    field(axes[1, 1], d_truth * 1000, "(d) Completed vs TRUE surface (experiment only)",
          label=f"max {cfg['truth_max_mm']:.2f} mm")

    fig.suptitle("Completion erases deformation: same output, two references, opposite verdicts\n"
                 f"(red circle = occluded region; full wall is 2.7 m x 12.0 m, view zoomed to +-4 sigma)",
                 fontsize=11)
    fig.savefig(out_png, dpi=170)
    plt.close(fig)


def main():
    RESULTS.mkdir(exist_ok=True)
    uv = build_patch()
    short = short_side(uv)

    rows, demo = [], None
    for amp in AMPLITUDES_MM:
        for ratio in RADIUS_OVER_SIGMA:
            cfg, state = run_case(uv, short, amp, ratio)
            rows.append(cfg)
            if (amp, ratio) == DEMO_CASE:
                demo = (cfg, state)

    header = (f"{'A(mm)':>6} {'R/sig':>6} {'occl%':>6} {'vsDESIGN':>9} {'tier':>8} "
              f"{'vsTRUE':>8} {'tier':>8} {'under':>6}")
    print("\n" + header + "\n" + "-" * len(header))
    for r in rows:
        print(f"{r['amplitude_mm']:>6} {r['radius_over_sigma']:>6.1f} {r['occluded_pct']:>6.1f} "
              f"{r['design_max_mm']:>9.2f} {r['design_tier']:>8} "
              f"{r['truth_max_mm']:>8.2f} {r['truth_tier']:>8} {r['underestimate_x']:>5.0f}x")

    with open(RESULTS / "blindspot_table.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    cfg, state = demo
    figure_blindspot(state, cfg, RESULTS / "blindspot.png")
    print(f"\n=== Row shown in the 2x2 figure: amplitude {cfg['amplitude_mm']} mm, "
          f"occlusion radius {cfg['radius_over_sigma']:.1f} sigma ===")
    print(f"True deformation                    : {cfg['true_deformation_mm']:.1f} mm")
    print(f"Max deformation claimed by completion: {cfg['claimed_deformation_mm']:.1f} mm")
    print(f"Max deviation vs design model        : {cfg['design_max_mm']:.2f} mm -> {cfg['design_tier']}")
    print(f"Max deviation vs true surface        : {cfg['truth_max_mm']:.2f} mm -> {cfg['truth_tier']}")
    print(f"Underestimate factor                 : {cfg['underestimate_x']:.0f}x")
    print(f"Saved {RESULTS / 'blindspot_table.csv'} and {RESULTS / 'blindspot.png'}")


if __name__ == "__main__":
    main()
