# completion-blindspot

**Does design-prior point-cloud completion hide defects in existing buildings?**

Design-prior completion fills occluded or unscannable regions of a laser scan with
points taken from the as-designed model. It makes the cloud "complete" and lets an
IFC model be regenerated — but in an existing building, the missing region may contain
a real defect. This repository quantifies two ways in which completion can make such a
defect invisible, using a controlled, fully reproducible experiment on a single wall.

Two questions are addressed:

- **Q1 — bounded visibility.** When completion covers a defect peak, how does the
  reported deviation decay with the occlusion radius, and where is the boundary between
  "defect still visible" and "defect erased"?
- **Q2 — statistic blind spot.** With a correct reference and no occlusion at all, which
  local defects can the LOA 95% quantile actually see?

---

## Key results

| Finding | Value |
|---|---|
| Critical occlusion radius (A = 100 mm, TOL = 15 mm) | `R_crit = 1.95 σ` |
| Reported max at 2σ occlusion | 13.3–13.5 mm — **below the 15 mm LOA30 tolerance** |
| p95 blind zone | defects below **5%** of element area are invisible, at any LOA tolerance |
| Random mask control, 2–10% coverage | peak masked **0/12** times; max detection rate 1.00 |
| Random mask control, 20% coverage | peak masked **6/12** times; max detection rate 0.58 |
| p95 detections across all 48 random trials | **0** |

The consequence: **"LOA-compliant after completion" does not imply "no significant local
defect"**. The same completed surface is judged LOA10 (fail) against the true surface and
LOA30 (pass) against the design model.

![Experiment A](results/blindspot.png)

![Experiment B](results/detectability.png)

---

## Repository layout

```
completion-blindspot/
├── blindspot.py          # Experiment A: one completion output, two references
├── detectability.py      # Experiment B: max / p99 / p95 visibility boundaries
├── data/
│   └── AC20-FZK-Haus.ifc # IfcOpenShell sample model (KIT, FZK-Haus)
└── results/              # generated CSV tables and figures
```

## Method

**Geometry.** The largest `IfcWall` in the IFC model is loaded, its main facade is
extracted as the largest set of coplanar triangles, and points are sampled on it at
2,500 pts/m². The facade is 2.70 m × 12.0 m (25.2 m², ~63,000 points) and contains a
window opening.

**Defect.** A Gaussian bulge along the wall normal:

```
h(r) = A · exp(−r² / 2σ²)
```

with amplitude `A ∈ {10, 25, 50, 100} mm` and width `σ = sigma_frac × short_side`
(15 values from 1% to 40% of the 2.70 m short side).

**Completion.** A simplified design-prior rule: every occluded point is filled with the
as-designed plane (`z = 0`). This isolates the mechanism under study ("the missing
region is filled with design geometry"). It is *not* a reimplementation of a full
registration + rescale pipeline — see Limitations.

**Occlusion.** Experiment A uses circular masks of radius `0, 1σ, 2σ, 3σ` centred on the
defect peak (worst case). Experiment B adds a random-rectangle control with 2%, 5%, 10%
and 20% target coverage, 12 placements each, fixed seeds.

**Metrics.** `max`, `p99`, `p95`, with a uniform tolerance of 15 mm (LOA30). Following
Table 5 of Hu et al. (2026), LOA10 is the loosest tier (≥ 50 mm) and LOA50 the strictest
(≤ 1 mm).

All variables funnel into just two intermediate quantities:

| Intermediate quantity | Determined by | Which statistic it moves |
|---|---|---|
| defect area share (points with h > 15 mm) | amplitude, scale, shape | p99 (>1%), p95 (>5%) |
| whether the peak falls inside the unobserved region | mask position and size | max (≥ 1 point) |

## Running

```bash
pip install -r requirements.txt
python blindspot.py        # Experiment A -> results/blindspot_table.csv, blindspot.png
python detectability.py    # Experiment B -> results/detectability*.csv, detectability.png
```

Both scripts are deterministic. If the IFC model is stored elsewhere, set `FZK_IFC`:

```bash
FZK_IFC=/path/to/AC20-FZK-Haus.ifc python blindspot.py
```

## Outputs

| File | Content |
|---|---|
| `results/blindspot_table.csv` | 16 rows: amplitude × occlusion radius, design vs truth reference |
| `results/blindspot.png` | 2×2 fields: truth / occluded scan / vs design / vs truth |
| `results/detectability.csv` | 180 rows: amplitude × scale × occlusion, all statistics |
| `results/detectability_random.csv` | 48 rows: random rectangle control |
| `results/detectability.png` | statistic visibility curves, no occlusion vs 2σ occlusion |

## Limitations

- **Synthetic data.** Points are sampled from IFC geometry — no scanner noise, clutter,
  or construction deviation. Results are a mechanism check, not field accuracy.
- **Single wall, single defect profile.** Only one 25.2 m² wall and a Gaussian profile are
  tested. The identity `reported_max = h(R)` holds for any monotone profile, but the
  numerical coefficient depends on the profile; sharp-edged defects (delamination,
  cracks) are expected to be erased more completely.
- **Simplified completion.** ICP alignment and rescaling are not implemented. For the
  mechanism studied here the simplification does not favour the conclusion: a full
  pipeline aligns on the visible region, which is exactly the defect-free remainder.
- **Quantile convention.** The ~5% blind zone of p95 follows from the definition of the
  quantile; exact crossing points also depend on sampling density and the percentile
  algorithm.

## References

1. Hu, Z., et al. (2026). *Final manuscript — Risk-26-1033*. Design-prior completion and
   tessellation framework; the LOA tiers in Table 5 follow its reference [58].
2. Hu, Z., & Brilakis, I. (2024). Matching design-intent planar, curved, and linear
   structural instances in point clouds. *Automation in Construction*, 158, 105219.

## Data acknowledgement

`data/AC20-FZK-Haus.ifc` is the FZK-Haus sample model distributed with IfcOpenShell
(Karlsruhe Institute of Technology). It is included here so the experiments run
out of the box; refer to the original distribution for licensing terms.
