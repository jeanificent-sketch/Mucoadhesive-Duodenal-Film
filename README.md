# barrier-model

**Educational concept model. Not validated for clinical use.**

Python module simulating the reduction of dietary glucose absorption by a
mucoadhesive film acting as a passive permeability barrier on the first portion
of the duodenum. The film releases no drug.

---

## ODE System

State vector (all compartments in **mg**):

| Index | Symbol | Meaning |
|-------|--------|---------|
| 0 | M_in | Cumulative glucose input |
| 1 | M_lumen | Glucose in the covered segment lumen |
| 2 | M_abs_seg | Glucose absorbed through the segment wall |
| 3 | M_down | Glucose transited to the downstream region |
| 4 | M_abs_down | Glucose absorbed downstream |
| 5 | M_out | Glucose passed beyond the absorptive region |

```
dM_in/dt       = I(t)
dM_lumen/dt    = I(t) − k_transit · M_lumen − k_abs_seg(t) · M_lumen
dM_abs_seg/dt  = k_abs_seg(t) · M_lumen
dM_down/dt     = k_transit · M_lumen − k_abs_down · M_down − k_down_transit · M_down
dM_abs_down/dt = k_abs_down · M_down
dM_out/dt      = k_down_transit · M_down
```

Conservation identity (holds to solver tolerance at every output step):
```
M_lumen + M_abs_seg + M_down + M_abs_down + M_out = M_in
```

---

## Meal Profile

Normalized gamma-density scaled by total dose:

```
I(t) = D_total · (α/t_peak)^(α+1) · t^α · exp(−α·t/t_peak) / Γ(α+1)   [mg/s]
```

- Mode at t = t_peak (shape parameter α+1, scale t_peak/α).
- Integrates exactly to D_total over [0, ∞).
- Implemented in log-space via `scipy.special.gammaln` to prevent overflow (SciPy: Virtanen et al., 2020; NumPy: Harris et al., 2020).

---

## Film State

```
h(t)   = h0 · exp(−k_erosion · t)       [µm]   (film thickness)
phi(t) = phi0 · exp(−k_detach · t)      [–]    (coverage fraction, clamped to [0,1])
```

Erosion and detachment are modeled as independent first-order processes. The only analogy for erosion in the literature reviewed is the polydopamine coating of Li et al. (2020), whose signal in pigs fell 28% by 6 h and reached baseline by 24 h; it is a different material.

---

## Series Resistance (Permeability)

Let h_m = h(t) · 1×10⁻⁶ [m].

```
den   = D_eff · K_part + h_m · P_muc
P_cov = D_eff · K_part · P_muc / den   if den > 0
P_cov = P_muc                           if den ≤ 0  (film absent or fully impermeable)
```

Effective absorption rate constant for the covered segment:
```
k_abs_seg(t) = (A_seg / V_lumen) · [(1 − phi(t)) · P_muc + phi(t) · P_cov(t)]
```

---

## Assumptions Table

Every value below is a **placeholder** until filled from a verified reference.
Open each cited source before quoting it. Full references are listed at the end (APA 7th edition).
The structure of the model (first-order compartments, resistances in series, gamma-shaped meal) is a standard modeling choice, not taken from a single paper; assumptions are labeled explicitly following the practice recommended by Eddy et al. (2012).

**⚠ Area-basis warning:** `A_seg · P_muc` is the permeability-area product that
drives segment absorption. `A_seg` and `P_muc` must reference the **same area
basis**. If `A_seg` is the macroscopic (film-covered) area and `P_muc` is taken
from data that already fold in villous and microvillous amplification (~60–120×),
the product is overestimated by up to ~80×
(Helander & Fändriks, 2014).
Document the chosen basis explicitly in any publication.

| Symbol | Description | Unit | Placeholder | REF / note |
|--------|-------------|------|-------------|------------|
| D_total | Total glucose dose | mg | 75 000 | Convention: 75 g load, as in an oral glucose tolerance test |
| t_peak | Time of peak luminal input | s | 1 800 | Placeholder; to be fitted to a gastric-emptying curve |
| alpha | Gamma shape parameter | – | 2.0 | Placeholder; to be fitted to a gastric-emptying curve |
| h0 | Initial film thickness | µm | 200 | ⚠ No published value used; choose from your film design |
| phi0 | Initial coverage fraction | – | 0.8 | ⚠ No published value — sensitivity analysis |
| k_erosion | Film erosion rate | s⁻¹ | 1×10⁻⁵ | ⚠ No published value — sensitivity analysis required |
| k_detach | Film detachment rate | s⁻¹ | 1×10⁻⁵ | ⚠ No published value — sensitivity analysis required |
| D_eff | Effective diffusivity in film | m²/s | 1×10⁻¹³ | ⚠ No published value; analogue: Chen et al. (2021) |
| K_part | Film/lumen partition coefficient | – | 1.0 | ⚠ No published value — sensitivity analysis |
| P_muc | Mucosal apparent permeability | m/s | 1×10⁻⁶ | ⚠ No human duodenal value — sensitivity analysis required; see area-basis warning |
| A_seg | Macroscopic area of covered segment | m² | 3×10⁻³ | Order of magnitude from Helander & Fändriks (2014); the 5 cm segment length is not verified against a source |
| V_lumen | Luminal fluid volume in contact with segment | m³ | 2.5×10⁻⁶ | ⚠ No published value — exploratory; treat as swept parameter |
| k_transit | Lumen→downstream transit rate | s⁻¹ | 3.8×10⁻³ | Derived from Davis et al. (1986) (~3 h small-intestinal transit, treated as a half-time) × ~1.7 % of length (Helander & Fändriks, 2014); swept. If 3 h is a mean transit time instead, the value would be about 1.4 times larger |
| k_abs_down | Downstream absorption rate | s⁻¹ | 3×10⁻⁴ | ⚠ No published lumped value — sensitivity analysis required |
| k_down_transit | Downstream→exit transit rate | s⁻¹ | 6.5×10⁻⁵ | Derived from the Davis et al. (1986) transit estimate; swept |

---

## Prior work

| Work | Description | Reference |
|------|-------------|-----------|
| EndoBarrier | 60 cm impermeable sleeve anchored in duodenal bulb; GLP-1 and bypass effects | Ruban et al. (2018); Igi et al. (2024) |
| Thiolated chitosan | Mucoadhesive barrier that reduces nutrient absorption | Chen et al. (2021) |
| Synthetic GI coating (polydopamine) | Orally delivered coating; in pigs the signal returned to baseline by 24 h | Li et al. (2020) |
| AF-LuCI / sucralfate-type | Glucose-barrier coating patents; <60 % glucose permeation in Franz cell | USPTO 10973846 (patent; not peer-reviewed, so not cited as primary evidence) |

---

## Sensitivity analysis (required before scientific conclusions)

Six parameters have no published values and govern the output:
`P_muc`, `D_eff`, `K_part`, `k_erosion`, `k_detach`, `k_abs_down` (plus `V_lumen`, `k_transit`
and `k_down_transit`, which are order-of-magnitude placeholders).

`python sensitivity.py` (about 10 s) runs five exploratory sweeps and writes everything to
`sensitivity_results/` (the figures are copied to `figures/`):

1. **Rr × φ0** (main result). The film matters only through the resistance ratio
   `Rr = P_muc·h0 / (D_eff·K_part)`, so `Rr` is swept instead of three unknowns.
2. **Rr × film half-life.**
3. **V_lumen.**
4. **k_transit × k_abs_down.** The net (total) effect depends on these downstream constants.
5. **One-at-a-time tornado** around the placeholder defaults (same baseline for every bar).

Outputs: `fig_main_Rr_phi0.png`, `fig_curves_default.png`, `sweep_*.png`, `tornado_*.png`,
`sensitivity_results.csv` (every simulated point) and `sweep_summary.json` (numbers quoted in
`RESULTS.md`). All ranges are exploratory and are **not** literature values.

---

## Usage

```python
from model import simulate
import assumptions as a

result = simulate(a.T_END_DEFAULT, a.DT_DEFAULT)
print(result["summary"])
```

Override any parameter:
```python
result = simulate(7200, 60, overrides={"phi0": 0.9, "h0": 300.0})
```

---

## Lambda

Deploy `handler.py` as an AWS Lambda function behind API Gateway HTTP API.
POST to `/simulate` with optional JSON body `{"t_end": ..., "dt": ..., "overrides": {...}}`.

---

## Limitations

This model is **phenomenological and educational**. It is not validated against
clinical data and must not be used to make clinical or regulatory decisions.

Specific simplifications:

1. **Well-mixed lumen.** No spatial concentration gradients along the duodenal segment.
2. **Uniform film coverage.** `phi(t)` is a single scalar; no spatial heterogeneity.
3. **Independent erosion and detachment.** `k_erosion` and `k_detach` act independently; no mechanical coupling or synergistic detachment.
4. **No gastric-emptying model.** Glucose enters the segment lumen directly via `I(t)`; gastric emptying rate is subsumed into the meal-profile shape.
5. **Lumped downstream compartments.** `M_down` and `M_out` represent entire post-duodenal regions with single first-order rate constants; no spatial resolution along the jejunum or ileum.
6. **No saturable transporter kinetics.** Both `k_abs_seg` and `k_abs_down` are first-order. SGLT1 and GLUT2 saturation at high luminal glucose concentrations are not modeled.
7. **No mucus-layer or unstirred-water-layer dynamics.** Diffusion resistance outside the film is captured only by `P_muc`.
8. **No peristaltic mixing or motility-driven film displacement.** Film erosion and detachment are parameterized phenomenologically, not from peristaltic mechanics.
9. **No hormonal (incretin/GLP-1) effects.** The model tracks mass fluxes only; it does not predict GLP-1 secretion, insulin response, or systemic glucose levels.
10. **Total absorption is reported, not only segment absorption.** Downstream segments may compensate for reduced proximal absorption; the net glycaemic effect requires a pharmacokinetic model beyond this scope.

Added after the sensitivity analysis:

11. **Placeholder parameters.** Most parameter values are placeholders without a published source (see the REF column), so the outputs show how the model responds to its unknowns; they are not predictions.
12. **Downstream compensation is fixed by assumption.** Because downstream absorption is first-order and unsaturable, the share of the segment's lost absorption that is recovered downstream depends only on `k_abs_down` and `k_down_transit` (about 80 % at the placeholder values), not on the film. The small net reduction at the placeholder values is a consequence of this assumption, not a finding.
13. **Area basis.** `A_seg` and `P_muc` must refer to the same area basis (macroscopic mucosal area versus an area including folds, villi and microvilli); a mismatch can change `k_abs_seg` by more than an order of magnitude.
14. **Fixed observation window and geometry.** Metrics are evaluated at `t_end` (4 h by default), so glucose still in transit counts as not absorbed; the 5 cm length of the covered segment is not verified against a source.

---

## Tests

```
pytest tests/ -v
```

Requires: `numpy`, `scipy`, `pytest`, `hypothesis`.

The ODE system is integrated with the LSODA solver (Petzold, 1983) as implemented in SciPy (Virtanen et al., 2020).

---

## References

Chen, T.-C., Ho, Y.-Y., Tang, R.-C., Ke, Y.-C., Lin, J.-N., Yang, I.-H., & Lin, F.-H. (2021). Thiolated chitosan as an intestinal absorption carrier with hesperidin encapsulation for obesity treatment. *Nutrients*, *13*(12), Article 4405. https://doi.org/10.3390/nu13124405

Davis, S. S., Hardy, J. G., & Fara, J. W. (1986). Transit of pharmaceutical dosage forms through the small intestine. *Gut*, *27*(8), 886–892. https://doi.org/10.1136/gut.27.8.886

Eddy, D. M., Hollingworth, W., Caro, J. J., Tsevat, J., McDonald, K. M., & Wong, J. B. (2012). Model transparency and validation: A report of the ISPOR-SMDM Modeling Good Research Practices Task Force–7. *Medical Decision Making*, *32*(5), 733–743. https://doi.org/10.1177/0272989X12454579

Harris, C. R., Millman, K. J., van der Walt, S. J., Gommers, R., Virtanen, P., Cournapeau, D., Wieser, E., Taylor, J., Berg, S., Smith, N. J., Kern, R., Picus, M., Hoyer, S., van Kerkwijk, M. H., Brett, M., Haldane, A., del Río, J. F., Wiebe, M., Peterson, P., … Oliphant, T. E. (2020). Array programming with NumPy. *Nature*, *585*(7825), 357–362. https://doi.org/10.1038/s41586-020-2649-2

Helander, H. F., & Fändriks, L. (2014). Surface area of the digestive tract – revisited. *Scandinavian Journal of Gastroenterology*, *49*(6), 681–689. https://doi.org/10.3109/00365521.2014.898326

Igi, W. F., de Oliveira, V. L., Matar, A., & de Moura, D. T. H. (2024). Role of endoscopic duodenojejunal bypass liner in obesity management and glycemic control. *Clinical Endoscopy*, *57*(3), 309–316. https://doi.org/10.5946/ce.2023.217

Li, J., Wang, T., Kirtane, A. R., Shi, Y., Jones, A., Moussa, Z., Lopes, A., Collins, J., Tamang, S. M., Hess, K., Shakur, R., Karandikar, P., Lee, J. S., Huang, H.-W., Hayward, A., & Traverso, G. (2020). Gastrointestinal synthetic epithelial linings. *Science Translational Medicine*, *12*(558), Article eabc0441. https://doi.org/10.1126/scitranslmed.abc0441

Petzold, L. (1983). Automatic selection of methods for solving stiff and nonstiff systems of ordinary differential equations. *SIAM Journal on Scientific and Statistical Computing*, *4*(1), 136–148. https://doi.org/10.1137/0904010

Ruban, A., Ashrafian, H., & Teare, J. P. (2018). The EndoBarrier: Duodenal-jejunal bypass liner for diabetes and weight loss. *Gastroenterology Research and Practice*, *2018*, Article 7823182. https://doi.org/10.1155/2018/7823182

Virtanen, P., Gommers, R., Oliphant, T. E., Haberland, M., Reddy, T., Cournapeau, D., Burovski, E., Peterson, P., Weckesser, W., Bright, J., van der Walt, S. J., Brett, M., Wilson, J., Millman, K. J., Mayorov, N., Nelson, A. R. J., Jones, E., Kern, R., Larson, E., … SciPy 1.0 Contributors. (2020). SciPy 1.0: Fundamental algorithms for scientific computing in Python. *Nature Methods*, *17*(3), 261–272. https://doi.org/10.1038/s41592-019-0686-2
