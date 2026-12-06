## Update (December 6, 2026): Re-Verification Without Per-Step Norm Normalization and Erratum Audit of 33 Prior Papers Published

Because the triangle-loop product is homogeneous of degree 3, its iterations grow or decay on a 3^τ scale. In our previous numerical experiments, we therefore applied per-step Frobenius-norm division and IEEE 754 double precision (float64). Under that setup, however, numerical aliases—rounding errors, underflow, and code-level fallback values—could be misread as physical phenomena.

We have now abolished per-step norm division and re-verified the main experiments across the 33 prior papers using a unified multiprecision engine with unlimited integer exponents, power-of-two scaling, and independent 256-bit / 512-bit comparison. The erratum and baseline synthesis paper is now published on Zenodo.

### Erratum Synthesis Paper (English PDF)
https://zenodo.org/records/24886184/preview/triangle_loop_bigexp_v2_reverification_and_33paper_erratum_20261206_en.pdf

### Zenodo (bilingual papers, figures, engine source)
https://doi.org/10.5281/zenodo.24886183

### Classification of the 33 Prior Papers and Main Corrections
- **Valid (9 papers)**: Rapid Reports 3, 6, 7, Part 7, Rapid Reports B, C, F, G, and the December 2 follow-up paper below (DOI: 10.5281/zenodo.24734462). No changes are needed to the December 2 paper.
- **Needs Revision (19 papers)**: Once computational aliases are removed, the mathematical and numerical core remains intact (for example: in Rapid 1, the 448 real 1-cell zero defects of O₈ have 0 collapses to 8 cells and split 336:112; in Part 8, the κ=0.763 edge was a rounding floor; in Part 9, the full-64D 2.08x jump lies in a chaotic saturation regime; in Part 4, τ=40 is a monotonically decaying transient).
- **Cancelled / Retracted (5 papers)**: **Part 2, Part 3, Part 5, Part 6, and Rapid K** are retracted because their core arguments rely on invalid xyzt spacetime labeling or computational aliases (in Part 6, the horizon entanglement cutoff was caused by an I/4 fallback value—in multiprecision, S=2√2 and purity=1 persist; in Rapid K, Case 2 does not thaw through 20,000 steps and was triggered by float64 SVD roundoff leakage).

Note that this erratum synthesis does not analyze what physical or mathematical meaning may lie in the terms previously discarded by per-step norm normalization (such as the cumulative binary exponent and the internal structure of suppressed sectors). That investigation is left for a separate future paper.
