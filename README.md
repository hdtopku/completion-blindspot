# Completion-Induced Blind Spots in Scan-vs-BIM

**Question:** When missing scan regions are filled with as-designed geometry, can distance-based accuracy summaries still reveal a local defect?

[GitHub repository](https://github.com/hdtopku/completion-blindspot)

This controlled synthetic study isolates **peak occlusion** and **statistic blind zones** in model-prior-assisted completion. It neither reimplements Hu et al.'s full pipeline nor estimates field accuracy.

**Headline result:** a 100 mm bulge hidden by a `2σ` circular mask is reported as only **13.3–13.5 mm** from the design after completion—below the **15 mm LOA30 tolerance**—although the true peak remains 100 mm.

## Experimental design

`IFC wall → synthetic defect → occlusion → model-prior-assisted completion → design vs true-surface evaluation`

- **Geometry:** the largest FZK-Haus wall, sampled at 2,500 points/m² (25.2 m², about 63,000 points).
- **Defect and occlusion:** a Gaussian bulge is added to the wall; circular masks of `0–3σ` are centred on its peak.
- **Completion and metrics:** masked points are replaced by the design plane. The completed cloud is compared with both the design and the known true surface using `max`, `p99` and `p95`. **Defect area is the share of evaluated points exceeding 15 mm**, the upper bound of LOA30 in Hu et al. (2026, Table 5).
- **Control:** 48 random-rectangle trials test whether the centred-mask result depends only on an unlikely mask location.

## Key results

**Occlusion erases the peak, whatever the defect size, provided the mask scales with it.** Reported maximum deviation from the design model, for a 100 mm bulge:

| Defect area (σ) | No occlusion | 1σ | 2σ | 3σ |
|---|---:|---:|---:|---:|
| 0.30% (81 mm) | 100.0 mm (LOA10, fail) | 59.7 mm (LOA10, fail) | **13.3 mm (LOA30, pass)** | 1.1 mm (LOA40, pass) |
| 1.23% (162 mm) | 100.0 mm (LOA10, fail) | 60.4 mm (LOA10, fail) | **13.5 mm (LOA30, pass)** | 1.1 mm (LOA40, pass) |
| 3.42% (270 mm) | 100.0 mm (LOA10, fail) | 60.6 mm (LOA10, fail) | **13.5 mm (LOA30, pass)** | 1.1 mm (LOA40, pass) |

Completion flattens the masked area, so the reported maximum is just the bulge height at the mask rim, `h(R) = A exp(−R²/2σ²)`. This drops below 15 mm once `R = σ√(2 ln(A/TOL))` — `1.95σ` for `A = 100 mm`, so a 2σ mask is enough to turn a 100 mm defect into a pass. Because `h(R)` depends on `R/σ` and `A` but not on defect area, the three rows collapse identically.

**Statistics have different reach.** With no occlusion at all, the defect area at which each statistic first exceeds 15 mm, and the σ at which that happens:

| Amplitude | max | p99 | p95 |
|---|---:|---:|---:|
| 25 mm | 0.01% at σ = 27 mm | 1.32% at σ = 324 mm | 5.51% at σ = 675 mm |
| 50 mm | 0.03% at σ = 27 mm | 1.40% at σ = 216 mm | 5.36% at σ = 432 mm |
| 100 mm | 0.04% at σ = 27 mm | 1.23% at σ = 162 mm | 6.30% at σ = 378 mm |

σ is swept from 27 mm to 1080 mm, where it is the only variable; amplitude `A` is a separate parameter. Because defect area is defined as the share of points above tolerance, `p95` cannot cross that tolerance unless more than 5% of points do — a bound set by the quantile itself, not by this dataset. The observed 5.4–6.3% follows from that bound together with discrete sampling.

**Mask position decides whether the check fires at all.** Holding the defect at 100 mm and σ = 162 mm, 48 random rectangular masks never covered the peak at 2–10% coverage, so `max` fired every time; at 20% coverage the peak was covered in 6 of 12 trials and `max` detection fell to 58%. `p95` missed the defect in all 48 trials.

## Figures

![Experiment A](results/blindspot.png)

**Experiment A — one output, two references.** For a 50 mm bulge under `3σ` occlusion, the completed surface is **0.55 mm from design** but **50 mm from truth**. A design-referenced accuracy label alone cannot identify the unverified region.

![Experiment B](results/detectability.png)

**Experiment B — statistic visibility.** Left: no occlusion. Right: the defect peak is hidden by a `2σ` mask and filled from design. The red line is the 15 mm tolerance; the grey region marks the `p95` blind zone, where fewer than 5% of evaluated points exceed tolerance.

## Interpretation and next step

Hu et al. evaluate against as-built ground truth and already recognise that completion becomes unreliable under significant deformation. This experiment complements that limitation by quantifying how design-referenced summaries can leave occluded defects unverified.

A complementary reporting layer could record **observed / model-filled / unverified** regions and detectability limits alongside GUID and capture time in IFC.

## Reproduce

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python blindspot.py       # Experiment A: CSV + four-panel figure
python detectability.py   # Experiment B: sweeps + random-mask control
```

Both scripts are deterministic and run in a few seconds. Set `FZK_IFC=/path/to/AC20-FZK-Haus.ifc` if the model is stored elsewhere. Generated tables and figures are in `results/`.

## Limitations and credits

- One IFC wall, Gaussian defects and simplified design-plane completion; no scanner noise, clutter, registration or non-rigid deformation. The experiment isolates a mechanism and does not estimate real-world failure rates.
- IFC data: FZK-Haus sample distributed with IfcOpenShell (KIT). The experimental design, implementation and analysis were developed for this repository.
- Research context: Hu et al. (2026), [*Geometric Fidelity Uncertainty in Cognitive Digital Twins*](https://doi.org/10.1115/1.4072155); Hu & Brilakis (2024), [*Automation in Construction*, 158, 105219](https://doi.org/10.1016/j.autcon.2023.105219).
