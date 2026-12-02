"""Experiment B: when do the three statistics (max / p99 / p95) fail to see a real deformation?

Practice uses LOA ("95% of points within tolerance") for acceptance, but defects in
existing buildings are always local. As long as the defect occupies less than 5% of the
element area, the 95th percentile is blind to it regardless of data quality or amplitude.
This experiment turns that conflict into a measurable boundary:

  axis 1  defect scale sigma      (0.02% -> 40% of element area above tolerance)
  axis 2  deformation amplitude A (25 / 50 / 100 mm)
  axis 3  occlusion              (none / 1-3 sigma radius mask over the peak),
                                 combined with design-prior completion
  metrics max / p99 / p95, with a uniform tolerance of LOA30 = 15 mm

A random rectangular mask control is added (scaffolding shadows, attached equipment,
delaminated render) to answer "does a mask ever happen to land on the defect?" --
defects in existing buildings tend to sit at openings, under render, or behind fittings.

Outputs: results/detectability.csv, results/detectability_random.csv,
         results/detectability.png

Run: python detectability.py
"""
from __future__ import annotations

import csv

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from blindspot import (RESULTS, SIGMA_FRAC, TOL_MM, build_patch, gaussian_bulge,
                       interior_point, loa_tier, short_side)

AMPLITUDES_MM = (25.0, 50.0, 100.0)
SIGMA_FRACS = (0.01, 0.02, 0.03, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14,
               0.16, 0.18, 0.20, 0.25, 0.30, 0.40)
OCCLUSIONS = (("none", 0.0), ("1-sigma", 1.0), ("2-sigma", 2.0), ("3-sigma", 3.0))

RANDOM_COVERAGES = (0.02, 0.05, 0.10, 0.20)
N_PLACEMENTS = 12
SEED = 20261128

FIELDS = ["amplitude_mm", "sigma_frac", "sigma_m", "occlusion", "artificial_pct",
          "peak_masked", "footprint_pct", "reported_max_mm", "reported_p99_mm",
          "reported_p95_mm", "reported_p50_mm", "p95_observed_mm",
          "overwritten_peak_mm", "tier_max", "detect_max", "detect_p99",
          "detect_p95", "artificial_is_exact"]


def rectangular_mask(uv, coverage, rng):
    """Random rectangle mask with a random aspect ratio; keeps coverage near target."""
    lo, hi = uv.min(axis=0), uv.max(axis=0)
    area = coverage * float(np.prod(hi - lo))
    best, best_err = None, np.inf
    for _ in range(8):
        ar = rng.uniform(0.4, 2.5)
        hgt = np.sqrt(area / ar)
        wid = area / hgt
        cx = rng.uniform(lo[0] - wid / 2, hi[0] + wid / 2)
        cy = rng.uniform(lo[1] - hgt / 2, hi[1] + hgt / 2)
        m = (np.abs(uv[:, 0] - cx) <= wid / 2) & (np.abs(uv[:, 1] - cy) <= hgt / 2)
        err = abs(m.mean() - coverage) / max(coverage, 1e-9)
        if err < best_err:
            best, best_err = m, err
        if err < 0.35:
            break
    return best


def measure(h, mask, amp_mm):
    """Occlusion -> design-prior completion -> three statistics -> tolerance flags."""
    observed = ~mask
    z_done = h.copy()
    z_done[mask] = 0.0                  # unobserved points are placed on the design plane
    d_design = np.abs(z_done)

    reported = {k: 1000.0 * float(np.percentile(d_design, q))
                for k, q in (("max", 100), ("p99", 99), ("p95", 95), ("p50", 50))}
    d_obs = np.abs(h[observed])
    p95_observed = 1000.0 * float(np.percentile(d_obs, 95)) if observed.any() else 0.0

    return {
        "amplitude_mm": amp_mm,
        "artificial_pct": 100.0 * float(mask.mean()),
        "peak_masked": int(bool(mask[int(np.argmax(h))])) if mask.any() else 0,
        "footprint_pct": 100.0 * float(np.mean(h * 1000.0 > TOL_MM)),
        "reported_max_mm": reported["max"],
        "reported_p99_mm": reported["p99"],
        "reported_p95_mm": reported["p95"],
        "reported_p50_mm": reported["p50"],
        "p95_observed_mm": p95_observed,
        "overwritten_peak_mm": 1000.0 * (float(h[mask].max()) if mask.any() else 0.0),
        "tier_max": loa_tier(reported["max"] / 1000.0),
        "detect_max": int(reported["max"] > TOL_MM),
        "detect_p99": int(reported["p99"] > TOL_MM),
        "detect_p95": int(reported["p95"] > TOL_MM),
        "artificial_is_exact": int(bool(mask.any() and np.all(d_design[mask] == 0.0))),
    }


def first_crossing(rows, key):
    """Defect area share (%) at which a statistic first crosses tolerance; None if never."""
    hit = sorted(r["footprint_pct"] for r in rows if r[key] > TOL_MM)
    return hit[0] if hit else None


def figure(rows, out_png):
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.5), constrained_layout=True)
    keys = (("reported_max_mm", "max", "-"), ("reported_p99_mm", "p99", "--"),
            ("reported_p95_mm", "p95", ":"))

    for ax, occ, title in ((axes[0], "none", "(a) Complete data, no occlusion"),
                           (axes[1], "2-sigma", "(b) Defect peak occluded, design-prior completion")):
        sel = sorted((r for r in rows if r["occlusion"] == occ and r["amplitude_mm"] == 100.0),
                     key=lambda r: r["footprint_pct"])
        x = [max(r["footprint_pct"], 1e-3) for r in sel]
        for key, label, ls in keys:
            ax.plot(x, [max(r[key], 1e-3) for r in sel], ls, marker="o", ms=3.5, label=label)
        ax.axhline(TOL_MM, color="#E8463A", lw=1.2, ls="-.")
        ax.text(0.1, TOL_MM * 0.62, "LOA30 tolerance 15 mm", color="#E8463A", fontsize=8)
        ax.axvspan(0.01, 5.0, color="#EFEFF2", zorder=0)
        ax.axvline(5.0, color="#52525B", lw=0.9, ls=":", zorder=1)
        ax.text(0.013, 210, "silent zone: defect < 5% of element",
                color="#52525B", fontsize=8, va="top", ha="left")
        ax.set(xscale="log", yscale="log", xlim=(0.01, 60), ylim=(1e-3, 300),
               xlabel="defect footprint: share of element area above 15 mm (%)",
               ylabel="reported deviation (mm, log)", title=title)
        ax.title.set_fontsize(10)
        ax.grid(alpha=0.25, lw=0.5)
        ax.legend(fontsize=8, frameon=False, title="statistic", title_fontsize=8,
                  loc="lower right")

    fig.suptitle("Design-referenced fidelity vs 100 mm deformation: "
                 "the statistic decides what is visible", fontsize=11.5)
    fig.savefig(out_png, dpi=170)
    plt.close(fig)


def main():
    RESULTS.mkdir(exist_ok=True)
    uv = build_patch()
    short = short_side(uv)
    centre = interior_point(uv, SIGMA_FRAC * short)   # fixed centre so scales are comparable

    rows = []
    for amp in AMPLITUDES_MM:
        for sf in SIGMA_FRACS:
            sigma = sf * short
            h = gaussian_bulge(uv, centre, sigma, amp)
            r = np.linalg.norm(uv - centre, axis=1)
            for occ, ratio in OCCLUSIONS:
                mask = (r <= ratio * sigma) if ratio > 0 else np.zeros(len(uv), dtype=bool)
                rec = measure(h, mask, amp)
                rec.update({"sigma_frac": sf, "sigma_m": sigma, "occlusion": occ})
                rows.append(rec)

    with open(RESULTS / "detectability.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    print("=== Visibility boundary per statistic (no occlusion): "
          "defect area share at first crossing of 15 mm ===")
    for amp in AMPLITUDES_MM:
        base = [r for r in rows if r["amplitude_mm"] == amp and r["occlusion"] == "none"]
        parts = []
        for key, name in (("reported_max_mm", "max"), ("reported_p99_mm", "p99"),
                          ("reported_p95_mm", "p95")):
            c = first_crossing(base, key)
            parts.append(f"{name} >{c:.2f}%" if c is not None else f"{name} never crosses")
        print(f"  A={amp:>3.0f} mm: " + ", ".join(parts))

    print("\n=== Max deviation collapses under occlusion (100 mm deformation) ===")
    for sf in (0.03, 0.06, 0.10):
        sel = {o: next(x for x in rows if x["amplitude_mm"] == 100.0
                       and x["sigma_frac"] == sf and x["occlusion"] == o)
               for o, _ in OCCLUSIONS}
        print(f"  footprint {sel['none']['footprint_pct']:.2f}%: "
              + " -> ".join(f"{sel[o]['reported_max_mm']:.1f} mm ({sel[o]['tier_max']})"
                            for o, _ in OCCLUSIONS))

    print("\n=== Random rectangular mask control (100 mm deformation; does it hit the defect?) ===")
    h = gaussian_bulge(uv, centre, SIGMA_FRAC * short, 100.0)
    rnd_rows = []
    for cov in RANDOM_COVERAGES:
        for rep in range(N_PLACEMENTS):
            rng = np.random.default_rng(SEED + 1000 * int(round(100 * cov)) + rep)
            rec = measure(h, rectangular_mask(uv, cov, rng), 100.0)
            rec.update({"target_coverage": cov, "replicate": rep})
            rnd_rows.append(rec)

    with open(RESULTS / "detectability_random.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["target_coverage", "replicate"] + FIELDS,
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rnd_rows)

    for cov in RANDOM_COVERAGES:
        sel = [r for r in rnd_rows if r["target_coverage"] == cov]
        print(f"  target coverage {100 * cov:>2.0f}%: peak masked "
              f"{int(np.sum([r['peak_masked'] for r in sel])):>2}/{len(sel)}, "
              f"max detection rate {np.mean([r['detect_max'] for r in sel]):.2f}, "
              f"median reported max {np.median([r['reported_max_mm'] for r in sel]):.1f} mm")
    print(f"  p95 detections across all {len(rnd_rows)} trials: "
          f"{sum(r['detect_p95'] for r in rnd_rows)}")

    figure(rows, RESULTS / "detectability.png")
    print(f"\nSaved {RESULTS / 'detectability.csv'}, {RESULTS / 'detectability_random.csv'} "
          f"and {RESULTS / 'detectability.png'}")


if __name__ == "__main__":
    main()
