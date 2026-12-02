# Completion-Induced Blind Spots in Scan-vs-BIM

**Question:** When missing scan regions are filled with as-designed geometry, can distance-based accuracy summaries still reveal a local defect?

[GitHub repository](https://github.com/hdtopku/completion-blindspot)

This controlled synthetic study isolates **peak occlusion** and **statistic blind zones** in model-prior-assisted completion. It neither reimplements Hu et al.'s full pipeline nor estimates field accuracy.

**Headline result:** a 100 mm bulge hidden by a `2σ` circular mask is reported as only **13.3–13.5 mm** from the design after completion—below the **15 mm LOA30 tolerance**—although the true peak remains 100 mm.

## Experimental design

`IFC wall → synthetic defect → occlusion → model-prior-assisted completion → design vs true-surface evaluation`

- **Geometry:** the largest FZK-Haus wall, sampled at 2,500 points/m² (25.2 m², about 63,000 points).
- **Defect and occlusion:** a Gaussian bulge is added to the wall; circular masks of `0–3σ` are centred on its peak.
- **Completion and metrics:** masked points are replaced by the design plane. The completed cloud is compared with both the design and the known true surface using `max`, `p99` and `p95`, with a 15 mm tolerance.
- **Control:** 48 random-rectangle trials test whether the centred-mask result depends only on an unlikely mask location.

## Key results

| Test | Result | Interpretation |
|---|---|---|
| Occlusion sweep, 100 mm bulge | Reported `max`: **100.0 mm** without occlusion → 60.4 mm at `1σ` → **13.5 mm at `2σ`** → 1.1 mm at `3σ` | At `2σ`, the design-referenced check passes although the true defect is 100 mm. |
| Statistic sweep, no occlusion | Defect area needed to exceed 15 mm: `max` **0.01–0.04%**, `p99` **1.23–1.40%**, `p95` **5.36–6.30%** | `p95` cannot detect a defect unless more than 5% of evaluated points exceed the tolerance. |
| Random-mask control | `max` detection: **100%** at 2–10% coverage and **58%** at 20%; `p95` detection: **0/48** | Mask position affects `max`; the `p95` blind zone persists across all trials. |

For a Gaussian profile, the height remaining at mask radius `R` is `h(R) = A exp(−R²/2σ²)`. Thus `R = 2σ` leaves `100 exp(−2) = 13.5 mm`, explaining the observed collapse.

## Figures

![Experiment A](results/blindspot.png)

**Experiment A — one output, two references.** For a 50 mm bulge under `3σ` occlusion, the completed surface is **0.55 mm from design** but **50 mm from truth**. A design-referenced accuracy label alone cannot identify the unverified region.

![Experiment B](results/detectability.png)

**Experiment B — statistic visibility.** Left: no occlusion. Right: the defect peak is hidden by a `2σ` mask and filled from design. The red line is the 15 mm tolerance; the grey region marks the `p95` blind zone below 5% of element area.

## Interpretation and next step

Hu et al. evaluate against as-built ground truth and already recognise that completion becomes unreliable under significant deformation. This experiment complements that limitation by quantifying how design-referenced summaries can leave occluded defects unverified.

A complementary reporting layer could record **observed / model-filled / unverified** regions and detectability limits alongside GUID and capture time in IFC.

## Reproduce

```bash
pip install -r requirements.txt
python blindspot.py       # Experiment A: CSV + four-panel figure
python detectability.py   # Experiment B: sweeps + random-mask control
```

Both scripts are deterministic. Set `FZK_IFC=/path/to/AC20-FZK-Haus.ifc` if the model is stored elsewhere. Generated tables and figures are in `results/`.

## Limitations and credits

- One IFC wall, Gaussian defects and simplified design-plane completion; no scanner noise, clutter, registration or non-rigid deformation. The experiment isolates a mechanism and does not estimate real-world failure rates.
- IFC data: FZK-Haus sample distributed with IfcOpenShell (KIT). The experimental design, implementation and analysis were developed for this repository.
- Research context: Hu et al. (2026), [*Geometric Fidelity Uncertainty in Cognitive Digital Twins: Automated Point Cloud Completion, Tessellation, and IFC Recording for Maintenance*](https://doi.org/10.1115/1.4072155); Hu & Brilakis (2024), [*Automation in Construction*, 158, 105219](https://doi.org/10.1016/j.autcon.2023.105219).
