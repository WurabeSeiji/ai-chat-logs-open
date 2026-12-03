# Emergent Relational 3-Axis Frame, Two-Mode Desynchronization, Orthogonal-Channel Coexistence with New Fixed Points, and Three-Layer Emergence in the 3D Cubic Triangle-Loop Product (Rapid Report K)
## — Exact D1'–D4' Audits of the Unmodified $N = 64$ ($O_8 \otimes O_8$) Thawed Phase, Orthogonal 4-Slot Coexistence and Formal Wavepacket Synthesis, Three-Layer Reinterpretation of 18 Prior Papers, and Determination of the $N = 64$ Local Computational Limit —

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** December 3, 2026 (v1.0, Rapid Report K)
**Version DOI:** 10.5281/zenodo.24784350
**Concept DOI:** 10.5281/zenodo.24784349
**License:** CC BY 4.0
**Context:** Direct sequel to the Second Synthesis Paper [Syn] (`10.5281/zenodo.24667654`) and Rapid Report J [RJ] (`10.5281/zenodo.24766802`). This report presents strict numerical verification, machine-verdict auditing, theoretical reorganization, and determination of the local computational limit for "Objective D: objective readout of spacetime $(x, y, z, t)$," which was left suspended in the November 30 synthesis.
**Repository (all scripts, raw logs, and figures):** `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/`

---

## Abstract

Under the deterministic triangle-loop product $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$ on a 3D cubic array—assuming no background spacetime, no metric, no external operators, and zero randomness—the Second Synthesis Paper [Syn] established the algebraic backbone of Hurwitz selection, three generations, chirality, all five exceptional Lie groups, and $E_8$ spontaneous symmetry breaking, while suspending objective spacetime $(x, y, z, t)$ readout due to four fundamental difficulties.

To eliminate "God's-eye" confirmation bias, Rapid Report K first performs a 100% raw-index `(i, j, k)` inventory of all six exact snapshots (`S0`–`S5`: $\tau = 0, 100, 1000, 5000, 6541, 10000$) of the $N=64$ ($O_8 \otimes O_8$) Case 2 four-stage thawing transition, and then executes unmodified full $64^3$ iterations—with zero new seeds, zero subspace compression, and zero approximations—for Steps D1'–D4', a 256-step FFT harmonics search, and orthogonal $j$-channel copy-injection sweeps (60 steps and 1,000 steps). Five verified conclusions, strictly audited against raw logs and scripts (zero randomness, full code published), are established:

1. **Spontaneous Emergence of a Basis-Free Quaternionic 3-Axis Frame (Step D1') [Verified]:** In the thawed Layer 3 states `S2` and `S3`, a $G_2$-covariant relational frame that never touches any fixed basis $(e_1,\dots,e_7)$ captures **97.48%** of imaginary energy, and the octonionic cross product $e_3 = e_1 \times_{O_8} e_2$ of the top two eigenvectors aligns **100.00% with the third eigenvector $v_3$ ($|e_3 \cdot v_3|^2 = 1.0000$)** with frame drift `0.0000` over 40 unmodified steps (completely breaking away from the isotropic counting value $3/7 = 42.9\%$). In `S1` ($\tau_0 = 100$), the state spontaneously condenses from `48.3%` at step 0 to `97.5%` at step 40 (drift `0.0976`). In Layer 4 (`S4`, `S5`), quaternionic closure collapses (`|e_3 \cdot v_3|^2 = 0.0035`).
2. **Asynchronous Coexistence of a Minor Second Mode in `S3` (Step D2') [Verified]:** Unlike the frozen Layer 1 where all modes locked identically (`1.000000`), in thawed `S3` ($\tau_0 = 5000$) a minor spin-2 anisotropy mode `aniso` ($E_{\mathrm{ani}} \approx 5\times 10^{-6}\text{–}6\times 10^{-5}$, fluctuating) coexists behind the main rotational mode `rot` (all 196 surviving blocks synchronized), maintaining a mean per-step wrapped phase-difference ratio of **0.537** (coherence `0.949`) without locking. Simultaneously, the residual share $W^2 = 0.02317 \pm 2.2\times 10^{-9}$ in the global partition $t^2+x^2+W^2=1$ remains steady. The cumulative phase $\Theta_{\mathrm{rot}}$ advances at mean per-step rates of `S0: 1.587`, `S1: 1.604`, `S2: 1.513`, and `S3: 1.473 rad/step`—within 6% of $\pi/2 = 1.571$—and halts at 0 only on static fixed points.
3. **Absence of Harmonics in Unmodified Case 2, Orthogonal 4-Slot Coexistence, and New Quaternionic-Closure Fixed Points (Steps D3', D4', D1''–D4'') [Verified]:** Unmodified Case 2 contains no $1\text{–}N$ harmonic comb (256-step FFT yields a broadband flat spectrum with crest factor $\approx \sqrt{2}$) and produces no translational position trajectory. When phase-shifted copies of the background are placed into the three vacant orthogonal $j$-channels (`b ∈ {2,3}, {4,5}, {6,7}`), **all four slots in `S2` coexist at the same angular rate as the fundamental (clock ratio `[1.000, 1.000, 1.000]`) while preserving their energy ratios** (assigning formal indices $n=1\dots 4$ on the readout side yields the Dirichlet-kernel limit `FWHM = 0.228, P/avg = 4.00`). Strong injection into `S3` (`eps = 0.50, 1.00`) induces partial collapse of closure or slot ratios. In 1,000-step sweeps, all four injected cases freeze to static fixed points within 100–750 steps; notably, `S2_PatA_eps1.00` (`||P|| = 0.796`) and `S3_PatC_windowed` (`||P|| = 0.408`) land on **new static fixed points distinct from Layer 4 (`S4`/`S5`) that preserve quaternionic closure `1.0000` and $W^2 = 0.02317$**.
4. **Three-Layer Emergence Model Reinterpreting 18 Prior Papers and Implications for Standard Theory [Interpretation / Implication]:** Separating previously conflated concepts into **Layer 1 (particles as internal states: non-localized, no harmonics needed) $\to$ Layer 2 (spacetime container: quaternionic 3-axis frame and internal phase) $\to$ Layer 3 (localized particles with position $(x, y, z)$ via multi-frequency superposition)** resolves why 18 prior papers extracted particles, three generations, and chirality without reading out spatial position. This resonates with the Newton–Wigner theorem [E1] (no strict position operator for massless spin-$\ge 1$ particles such as photons) and Malament's no-localization theorem [E2], questioning the implicit "particle = point" assumption from a background-independent perspective.
5. **Local Unmodified Computational Limit ($N = 64$) and $N = 128$ Non-Thawing Control Record [Estimate / Limitation]:** Applying the exact $N=64$ ($O_8 \otimes O_8$) protocol to $N=128$ ($O_8 \otimes H_4 \otimes H_4$) yields a rigid period-2 crystal (`||P|| = 0.091251, d1 = 0.6614`) that does not thaw for 1,000 steps, failing as a control. The only exact algebraic control scale is $K=3$ ($N=512 = O_8^{\otimes 3}$), whose unmodified full $512^3$ iteration requires $\approx 1.4 \times 10^{14}$ FP64 FLOP/step (512 GB–1 TB full-array memory). Because subspace compression alters rounding order and diverts trajectories to different attractors, **$N = 64$ is estimated to be the practical upper limit for unmodified long-run sweeps on local CPU hardware**.

---

## Qualification Labels

Following the series discipline [Syn], every claim is strictly separated into four qualification tiers:

| Label | Meaning |
|---|---|
| **[Known]** | Established mathematical or physical theorem / primary literature fact (cited explicitly). |
| **[Verified]** | Numerical fact verified in double precision by published, zero-randomness, unmodified full-array scripts. |
| **[Interpretation / Implication]** | Theoretical organization, reinterpretation of prior papers, physical implication, or working hypothesis grounded in verified facts. |
| **[Estimate / Limitation]** | Unreached targets (NG / PARTIAL), computational cost estimates, and open verification tasks. |

---

## 1. Motivation: From the November 30 Suspension to Strict Auditing

By the Second Synthesis Paper [Syn] (and the preceding Rapid Report J [RJ]), the triangle-loop product
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r=0}^{N-1} T_{ipq}\, T_{qjr}\, T_{rpk}, \qquad U^{(\tau+1)} = \frac{\mathrm{Tri}(U^{(\tau)})}{\|\mathrm{Tri}(U^{(\tau)})\|_F} \tag{1}$$
had established Hurwitz algebra selection (strict period-2 crystals only for $\mathbb{H}, \mathbb{O}$ [S1]), the self-healing background $H = O_8 \otimes M_8$ with four-stage phase transitions [S2], and the octonionic / exceptional Lie algebraic backbone [E6, E7, Syn] completely independently of $(x, y, z, t)$ readout. Conversely, fixed-basis labels and 8-site spatial readings (such as Part III [P3]) were withdrawn as artifacts, leaving objective spacetime readout suspended [Syn] (reconstructing spacetime from causal/light-cone relations is itself an open inverse problem in general [E4, E5]).

Preliminary artificial-probe tests on the frozen Layer 1 background $H = O_8 \otimes M_8$ (Steps D1–D4) passed basis-free $G_2$-covariant relational axes (D1) and scalar-mass gravitational distortion via the quadratic cross term $H P^2$ (D3 Part 1, resolving P21), but failed on clock dilation (D2: exact `1.000000` phase locking across all modes), 3D manifold emergence (D3 Part 2: unthawed simplex), and desynchronization / local 3D readout (D4).

Rapid Report K therefore **adds no artificial probes**, instead performing a 100% raw `(i, j, k)` inventory of the exact saved thawed states (`S0`–`S5`) of $N=64$ Case 2 and executing unmodified full $64^3$ audits (D1'–D4', 256-step FFT, and 60/1,000-step orthogonal channel coexistence tests). Every discrepancy between automated script verdicts and physical re-evaluations is disclosed transparently in Section 2.3.

---

## 2. All-States Atlas and Unmodified D1'–D4' Audits in the Thawed Phase [Verified]

### 2.1 100% Raw `(i, j, k)` Inventory of All Six Case 2 Snapshots
We inventoried 100% of the six snapshots (`S0`: $\tau=0$, `S1`: $100$, `S2`: $1000$, `S3`: $5000$, `S4`: $6541$, `S5`: $10000$) in `results/tri_loop_n64_tau10000_case2_exact_states.npz` (0-diff verified reproduction of Case 2 from [S2]) via `tri_loop_case2_all_states_atlas_v0.py`:

- **Universal constraint across all 6 states:** Among the 512 inner channels, **100.000000% of the norm lies strictly within the 8 background channels `(a, c ∈ {4, 5}, b ∈ {0, 1})`**, with zero energy even at $10^{-12}$ in the remaining 504 channels. Across all 6 snapshots, the union of nonzero `(i, j, k)` entries comprises 3,015 unique coordinates (1.15% of $64^3$).
- **Internal dynamics (20 unmodified steps):** `S2` is a steady oscillation (`||P|| = 0.431` constant, all 22 surviving vertex energies static); `S3` differentiates vertices into 4 static, 10 oscillating, 7 rising, and 7 falling, forming a composite dynamical phase where the main rotational mode (`0.707 × 2`) coexists with a minor spin-2 anisotropy mode ($\sigma \approx 0.002$); `S4`/`S5` are terminal states approaching a static fixed point.

### 2.2 Quantitative Results of Steps D1'–D4' Across All Six Candidates

Figure 1 compares all six candidates across Steps D1'–D3', and Table 1 summarizes D1'–D4'.

![Fig. 1: Relational 3D frame, two-mode desynchronization, and MDS compression in unmodified Case 2 thawed states (S0–S5) (D1'–D3'). Panel (a) shows step 40; in panel (c), S0 plots the non-degenerate step-10 value.](results/fig_d_report1_spacetime_emergence_en.png)

| State | $\tau_0$ | D1': $x^2/\mathrm{im}$ (0$\to$40 steps) | D1': $\|e_3\cdot v_3\|^2$ / `drift` | D2': `ani/rot` (coh, $E_{\mathrm{ani}}$) | D2': $W^2$ share (mean $\pm$ std) | D3': IK `d_eff` (`top3`) | D4': 3-axis `rot_std` |
|---|---|---|---|---|---|---|---|
| **`S0`** | 0 | `0.000` (isotropic `3/7`) | `0.0000` / `nan` | `nan` (Note 4) | `0.87500 ± 7.2e-16` | `14.00` (step 10, Note 1) | `4.13e-02` |
| **`S1`** | 100 | `0.483 → 0.975` | **`1.0000`** / `0.0976` | Non-stationary | `0.191 ± 0.21` | `2.02 → 5.32` (`68.1%`) | `1.03e-01` (fixed after 40) |
| **`S2`** | 1000 | **`0.97483` const.** | **`1.0000` / `0.0000`** | `0.0013` (Note 2, $E\sim 10^{-23}$) | **`0.02317 ± 2.6e-17`** | **`5.43`** (`66.7%`) | `5.37e-16` (static) |
| **`S3`** | 5000 | **`0.97483` const.** | **`1.0000` / `0.0000`** | **`0.5367`** (`0.949`, $10^{-5}$) | **`0.02317 ± 2.2e-09`** | **`5.38`** (`66.9%`) | `5.76e-07` (static, Note 3) |
| **`S4`** | 6541 | `0.66765` | `0.0035` / `0.0000` | Clock halted | `0.33220 ± 1.3e-10` | `6.79` (`57.2%`, 1 neg.) | `1.01e-08` |
| **`S5`** | 10000 | `0.66765` | `0.0035` / `0.0000` | Fully static | `0.33220 ± 8.4e-16` | `6.79` (`57.2%`, 1 neg.) | `1.49e-15` |

- **Note 1 (D3' `S0`):** At `step = 0, 20, 40`, all distances vanish (all eigenvalues zero); only `step = 10` yields the non-degenerate 14-simplex (`d_eff = 14.00, top3 = 21.4%`).
- **Note 2 (D2' `S2`):** The logged `ani/rot = 0.0013` (`coh = 0.897`) in `S2` arises at $E_{\mathrm{ani}} \approx 10^{-23}$ (floating-point round-off noise), not a physical signal.
- **Note 3 (D4' `S3`):** The `rot` 3-axis share is effectively static (`std = 5.76e-07`). The logged `aniso` 3-axis normalized share shows `std = 6.67e+05`, caused by near-zero denominator division when the 3-axis projection sum of `H_aniso` passes near zero.
- **Note 4 (D2' `S0`):** The block angular-velocity standard deviation `1.1107 ≈ π/(2√2)` is consistent with $\pi$ sign flips, though direct block-level verification has not yet been performed.

1. **Step D1' (Basis-Free Quaternionic 3-Axis Frame: Conditional PASS):** From the outer 3-axis averaged Gram matrix $G_{\mathrm{out}}$ and the inner Pauli-decomposed $O_8$-contracted relational matrices $H_{\mathrm{rot}}, H_{\mathrm{aniso}}$ (eigenvalue invariance under $G_2$ rotations $\le 2.8\times 10^{-17}$), the quaternionic 3-space spanned by the top two eigenvectors $e_1, e_2$ and their octonionic cross product $e_3 = e_1 \times_{O_8} e_2$ captures **97.48% of imaginary energy** in `S2` and `S3` and aligns **100.00% with the third eigenvector $v_3$ (`|e_3·v_3|^2 = 1.0000`, 40-step drift `0.0000`)**. `S1` condenses from `48.3%` to `97.5%` over 40 steps (drift `0.0976`), whereas closure collapses in `S4`/`S5` (`0.0035`). (See Section 2.3 for the `FAIL_G2_LEAK` caveat.)
2. **Step D2' (Asynchronous Coexistence of a Minor Second Mode in `S3`: Conditional PASS):** While all 196 surviving blocks of `rot` remain strictly synchronized (`0.00000 rad/step` spread) in `S2` and `S3`, the minor `aniso` mode in `S3` ($E_{\mathrm{ani}} \approx 5\times 10^{-6}\text{–}6\times 10^{-5}$, fluctuating) maintains coherence `0.949` with a **mean per-step wrapped phase-difference ratio of `0.5367`**, remaining asynchronous (a prime candidate for the "close but non-locking" competition discussed in the Fourteenth Thought Experiment [T14]). Simultaneously, the residual partition $W^2 = 0.02317 \pm 2.2\times 10^{-9}$ in $t^2+x^2+W^2=1$ stays steady.
   - **Important caveat on cumulative phase $\Theta_{\mathrm{rot}}$:** $\Theta_{\mathrm{rot}} = \sum |\arg\langle z(\tau+1), z(\tau)\rangle|$ reaches `95.1` at 60 steps, `147–160` at 100 steps, and `1528.9 / 1610.1` at 1,000 steps. From the saved trajectories (7 checkpoints spaced every 10–20 steps), the mean per-step advance is `S0: 1.587`, `S1: 1.604`, `S2: 1.513`, `S3: 1.473 rad/step`—within 6% of $\pi/2 = 1.571$ (the per-step phase-difference distribution itself has not been verified). Thus $\Theta_{\mathrm{rot}}$ currently functions as an internal phase-based rescaling of iteration count (differing from external $\tau$ by halting at 0 on static Layer 4 fixed points), rather than an independent continuous physical time.
3. **Step D3' (MDS Gram Matrix: PARTIAL / NG):** Applying Schoenberg's doubly centered MDS Gram matrix $B = -\frac{1}{2} J D^2 J$ [E8] to the log-geodesic distance $D_{ij} = -\ln(W_{ij}/W_{\max})$ compresses `d_eff` from `14.0` (`S0` step 10) to `5.38–5.43` (`top3 ≈ 67%`) in `S2`/`S3`, with 1 dominant negative eigenvalue among 10–24 positive eigenvalues (strictly 1 negative in `S4`/`S5`; 99.98% negative-eigenvalue dominance across all `S3` vertices), yet all 14 state vertices remain a complete graph (`miss = 0.0%`) and do not form a 3D manifold.
4. **Step D4' (Integrated Trajectory Readout: NG):** The triple $(\sqrt{E_1}, \sqrt{E_2}, \sqrt{E_3})$ plotted in Fig. 2(a)(b) is the **square root of the global 3-axis energy share of $G_{\mathrm{out}}$ (one point for the entire state)**, not the spatial position of a particle (the Oct 23 $u = q_1^{-1} q_2$ readout is unused). `S1` condenses over $\Theta_{\mathrm{rot}} \approx 0 \to 62\text{ rad}$ and freezes, `S2`/`S3` sit statically at $(E_1, E_2, E_3) = (0.3217, 0.3217, 0.2539)$, and the windowed rate ratio in `S3` fluctuates across `0.25–0.96`, failing to match a steady Lorentz factor $1/\cosh\phi$.

### 2.3 Full Script Audit Table: Machine Verdicts vs. Re-evaluations
For full transparency, every script—including the frozen-layer preliminary tests (D1–D4) and the $N=512$ truncated-engine run—is audited below. (An independent condition-search helper script from a separate session, `tri_loop_case2_D1_condition_search_claude_v0.py`, is excluded from the primary results.)

| Script | Target / Steps | Automated Machine Verdict | Re-evaluation / Notes |
|---|---|---|---|
| `tri_loop_D{1..4}_*.py` (frozen prelim.) | $H=O_8\otimes M_8$ artificial probes | D1, D3(Part 1): PASS / D2, D3(Part 2), D4: **FAIL** | Exact `1.000000` phase locking and unthawed simplex in frozen layer |
| `tri_loop_case2_all_states_atlas_v0.py` | `S0`–`S5` (static + 20 steps) | Norm check `1.000000` | 100% of all 6 states lie strictly in the 8 background channels |
| `tri_loop_D1_case2_thawed_relational_axes_v0.py` | `S0`–`S5` (0–40 steps) | `S0`: **`FAIL_ISOTROPIC_OR_DEGENERATE`** / `S2,S5`: PASS / `S1,S3,S4`: **`FAIL_G2_LEAK`** | Eigenvalue diffs of `H_rot, H_aniso` are $\le 2.8\times 10^{-17}$ for all 6 states. `FAIL_G2_LEAK` (`3.5e-9..2.0e-8`) drops back to `1e-13` after 5 steps in `S1,S4`, but persists at `2.5e-9` in `S3`. Log-floor amplification remains a hypothesis; `S3` may involve the minor 2nd mode (Conditional PASS) |
| `tri_loop_D2_case2_thawed_clocks_and_W_v0.py` | `S0`–`S5` (60 steps) | `S0..S3`: PASS / `S4,S5`: STATIC | `S0` has `blk_std=1.1107 ≈ π/(2√2)` (consistent with $\pi$ flip, unverified directly); `S1` is transitional; `S2` is $E_{\mathrm{ani}}\sim 10^{-23}$ round-off. Only **`S3`** shows significant asynchronous coexistence |
| `tri_loop_D3_case2_thawed_mds_gram_v0.py` | `S0`–`S5` (0–40 steps) | All 6 `NON_3D` / `FAIL` | 3D manifold emergence NG (`14→5.4` compression and 1 negative among 10–24 positive eigenvalues only) |
| `tri_loop_D4_case2_integrated_xyzt_readout_v0.py` | `S0`–`S5` (0–100 steps) | `PARTIAL` / `FAIL` | Both spatial translation and Lorentz factor match NG |
| `tri_loop_case2_harmonics_search_v0.py` | `S0`–`S5` (256-step FFT) | `S0..S3`: `HARMONICS(N=16)` | False positive on broadband flat spectrum; true state has **no harmonic comb** (crest factor $\approx \sqrt{2}$) |
| `tri_loop_case2_harmonic_channel_injection_v0.py` | `S2,S3` $\times$ 8 cases (60 steps) | `S2_PatA(eps≥0.20), S2_PatB1`, 5 `S3` cases: **`BROKEN_PHASE_COLLAPSE`** | In `S2`, only `||P||` drops while 3D frame (`0.9748/1.0000`) and slot ratios survive intact. In **`S3`, genuine structural collapse occurs** (`S3_PatA_eps0.50`: `x²/im=0.9336, e3·v3²=0.8652, ||P||=0.794`; `S3_PatA_eps1.00`: slot ratios collapse to `[0.28,0.01,0.12,0.59]`) |
| `tri_loop_D1_to_D4_harmonic_injected_v0.py` | 6 cases (1,000 steps) | All 4 injected cases halt in 100–750 steps | `S2_PatC,B1` hasten transition to Layer 4; `S2_PatA, S3_PatC` discover **new quaternionic-closure static fixed points** |
| `tri_loop_n128_case2_{init,sweep}_save_v0.py` | $N=128$ (200 + 1,000 steps) | Zero thawing over 1,000 steps | Rigid period-2 lock `||P||=0.0913, d1=0.6614` (invalid control for $O_8^{\otimes 2}$) |
| `tri_loop_n512_thaw_long_run_v0.py` | $N=512$ ($O_8\otimes O_8\otimes M_8$, $128^3$ truncated, $\tau=400$) | Collapses to 32 nonzero entries near $\tau\approx 190$ | Not a full $512^3$ run, but a $128^3$ truncated compression engine. Its $N=64$ control also deviates (`||P||=0.3775` vs exact `0.4310` at $\tau=1000$), providing **primary evidence that compression diverts trajectories to another attractor** (full $512^3$ has never been executed) |

---

## 3. Harmonics Search, Orthogonal 4-Slot Coexistence, and 1,000-Step Long-Run Audit [Verified]

### 3.1 256-Step FFT of Unmodified Case 2: Proof of Harmonic Absence
Real FFT over 256 unmodified steps of all nonzero raw `(i, j, k)` components shows that `S0`–`S3` spread flatly across all frequency bins (1.5–4.0% per bin) with crest factors `S2: 1.368`, `S1: 1.509`, `S3: 1.556` comparable to a single sinusoid ($\sqrt{2} = 1.414$), while `S4`/`S5` are 100% DC static. Unmodified Case 2 therefore carries no $1\text{–}N$ harmonic comb capable of wavepacket localization.

### 3.2 Orthogonal $j$-Channel Copy Injection and 1,000-Step Long-Run Sweeps
Because Case 2 occupies only `b ∈ {0, 1}` on the inner $j$-axis, three orthogonal pairs (`b ∈ {2,3}`, `{4,5}`, `{6,7}`) remain vacant. Following the orthogonal coexistence rule of [S2] §3, we placed copies of the Slot 1 background phase-shifted in the inner `{4,5}` plane into Slots 2–4 and tracked full unmodified $64^3$ evolution over 60 steps (16 cases) and 1,000 steps (6 cases).

![Fig. 2: (a) Global relational 3-axis energy share (√E1, √E2, √E3), (b) evolution vs cumulative phase Θ_rot, (c) 1,000-step ||P|| evolution and freeze targets, (d) formal Fourier synthesis intensity |Ψ(θ)|^2 of 4 orthogonal slots.](results/fig_d_report2_xyzt_coords_and_lifetime_en.png)

![Fig. 3: Formal 2D waveform comparison of the 7 imaginary octonion axes (1–7) in polar form o = A(cosθ + n sinθ) (1-slot S2_ctrl vs windowed 4-slot S2_PatC vs uniform 4-slot S2_PatA). The phase θ is a readout-side synthesis parameter.](results/fig_d_report3_octonion_waveforms_harmonics_en.png)

1. **Direct numerical facts established by the dynamics (intact `S2` coexistence vs. `S3` strong-injection collapse):**
   - **`S2` cases:** Under uniform injection (`S2_PatA_eps1.00`), all four slots coexist at `[0.2500, 0.2500, 0.2500, 0.2500]` after 60 steps while preserving the quaternionic 3-axis frame (`x²/im = 0.9748, e3·v3² = 1.0000`); windowed injection (`S2_PatC_windowed`) preserves its initial ratio `[0.8205, 0.1154, 0.0513, 0.0128]` to 4 digits. Outer $i \leftrightarrow k$ transposition (`PatB2`) dies out completely by step 60.
   - **`S3` cases:** Weak injections (`eps = 0.05`, `PatC`) coexist with closure `1.0000`, whereas strong injections break structure: `S3_PatA_eps0.50` degrades to `x²/im = 0.9336, e3·v3² = 0.8652, ||P|| = 0.794`, and `S3_PatA_eps1.00` collapses slot ratios to `[0.2839, 0.0103, 0.1199, 0.5859]` (`||P|| = 0.848`). Clock ratios in `S3` fluctuate over `0.955–1.037` (and `0.503` in decaying `S3_PatB2`).
   - **Strict definitional caveat:** The 60-step logged clock ratios `[2/1, 3/1, 4/1]` are **`[1.000, 1.000, 1.000]`** across all `S2` cases (`0.955–1.037` in `S3`); slots $n = 2, 3, 4$ do **not** rotate at $2\times, 3\times, 4\times$ the fundamental frequency. In Fig. 2(d) and Fig. 3, the harmonic index $n$ and phase $\theta$ in $\Psi(\theta) = \sum_{n=1}^{4} \sqrt{E_n}\, e^{i(n\theta + \phi_n)}$ are a **formal readout-side Fourier synthesis** assigned to slot numbers, so `FWHM = 0.228, P/avg = 4.00` follows mathematically from the 4-term Dirichlet kernel (and the 7 imaginary axes in Fig. 3 share identical envelopes because they multiply the same outer skeleton). **Whether a genuine dynamical harmonic state—where slot $n$ advances $n$ revolutions per fundamental cycle (clock ratios $2, 3, 4$)—can be constructed in $\mathrm{Tri}(T)$ remains a key open problem.**
2. **Freezing and new quaternionic-closure fixed points in 1,000-step sweeps (Fig. 2(c)):**
   - Whereas controls `S2_ctrl` and `S3_ctrl` rotate continuously through step 1,000 ($\Theta_1 = 1528.9, 1610.1\text{ rad}$), all four injected cases halt phase rotation within 100–750 steps and land on static fixed points:
     - **Accelerated transition to existing Layer 4:** `S2_PatC_windowed` (halts at 500–750) and `S2_PatB1_outer_mod` (halts at 250–500) converge to `||P|| = 0.8658, x²/im ≈ 0.656, e3·v3² ≈ 0.001`, essentially matching the existing non-Fano Layer 4 attractor (`S4`/`S5`: `0.8655 / 0.668 / 0.0035`) reached around $\tau \approx 6400$ without injection.
     - **Discovery of new quaternionic-closure static fixed points:** By contrast, `S2_PatA_eps1.00` (halts at 100–250, `||P|| = 0.796`) and `S3_PatC_windowed` (halts before step 100, low norm `||P|| = 0.408`) do **not** collapse to `S4`/`S5`; they land on **new static fixed points that preserve quaternionic closure `e3·v3² = 1.0000`, `x²/im = 0.9749`, $W^2 = 0.02317$, and 4-slot coexistence ratios** stably through step 1,000.
   - In D3'', surviving vertices sparsify to `N = 53–64` with `54–61%` missing edges and strictly 1 negative eigenvalue (`[51,1,1]`, `[62,1,1]`), but `d_eff = 14.4–31.5` remains high-dimensional rather than 3D.

---

## 4. Three-Layer Emergence Model: Reinterpreting Prior Papers and Implications for Standard Theory [Interpretation / Implication]

Organizing all verified outcomes separates previously conflated concepts into **three distinct layers**:

| Layer | Physical Entity | Multi-Frequency Localization | Current Status in $\mathrm{Tri}(T)$ |
|---|---|---|---|
| **Layer 1: Particles as Internal States** | Spin, chirality, 3 generations, gauge symmetry, invariant $W$ | **Not required** (exists and is readable even for non-localized monochromatic waves) | Established via probe selection [S2], 3 generations & $E_8$ SSB [Syn], and `S3` `rot`/`aniso` coexistence |
| **Layer 2: Spacetime Container** | Basis-free quaternionic 3-axis frame, internal phase, metric foundation | **Not required** (emerges earlier as field structure) | Verified in D1' (97.48% closure) & D2' (`S3` asynchronous coexistence). *Note:* D3' yields 1 negative among 10–24 positive eigenvalues; 3D manifold / 3+1 Lorentzian geometry unreached |
| **Layer 3: Localized Particles at $(x, y, z)$** | Wavepackets formed by superposing multiple frequencies of Layer 1 inside Layer 2 | **Required** (position is undefined for a single frequency $N=1$) | Orthogonal 4-slot coexistence & formal synthesis verified; dynamical harmonics (clock ratios $2,3,4$) and translation unreached |

1. **Reinterpretation of 18 prior papers:** Probe selection (P4 $\delta_{000}$, etc.) in [S2] §3 and the algebraic skeleton of Parts III–XI [Syn] operated purely within **Layer 1 (internal state space)** prior to spacetime or spatial localization. Reading out particles without reading out spatial translation is not a contradiction, but reflects a hierarchical emergence order **Layer 1 $\to$ Layer 2 $\to$ Layer 3**.
2. **Implications for standard relativistic quantum theory:** In relativistic quantum mechanics, Newton and Wigner [E1] constructed a position operator for massive particles while proving that **massless spin-$\ge 1$ particles (such as photons) admit no strictly localized states or position operator**, and Malament's theorem [E2] proved that no relativistic quantum theory of strictly localizable particles can exist under causality and translation symmetry (localization is only approximate via multi-frequency wavepackets [E3]). Although quantum field theory handles wavepackets, placing local fields on a pre-existing background $(x, y, z, t)$ obscures the separation among Layer 1 (internal state), Layer 2 (spacetime container), and Layer 3 (wavepacket localization). Just as a monochromatic photon possesses spin without a well-defined position, **viewing a particle's primary reality as a self-consistent structure in internal state space (Layer 1)—with spatial localization (Layer 3) as secondary—offers a concrete perspective for background-independent quantum gravity**.
3. **Lifetime of dynamical phases in finite systems (working hypothesis):** Even without injection, $N=64$ Case 2 freezes around $\tau \approx 6400$, while orthogonal-slot injection triggers freezing within 100–750 steps (either accelerating Layer 4 transition or landing on new fixed points). Because these four runs mix `S2`/`S3` and distinct injection patterns at a single system size $N=64$, the idea that system size $N$ or channel density governs a dynamical phase lifetime $\tau_{\mathrm{life}}$ is kept strictly as a **working hypothesis** pending controlled scaling tests.

---

## 5. $N = 128$ Non-Thawing Control Record and Determination of the $N = 64$ Local Limit [Estimate / Limitation]

To test system-size scaling, we applied the identical $N=64$ ($O_8 \otimes O_8$) protocol (`U[0,1,0] += 1e-4` $\to$ 200 steps $\to$ SVD reconstruction $\to$ 1,000 unmodified steps) to **$N=128$ ($O_8 \otimes H_4 \otimes H_4$)** (`tri_loop_n128_case2_init_save_v0.py`, `tri_loop_n128_case2_sweep_save_v0.py`; total runtime 17.6 min).

- **Result [Verified]:** A 512-cell crystal precipitated in 200 steps, but locked rigidly at `||P|| = 0.091251`, `d1 = 0.6614` (strict period-2 lock), rejecting the SVD round-off seed (`~1e-16`) and **remaining completely isotropic (`12.50% × 8`) without thawing for 1,000 steps** (the difference between inner $O_8$ and $H_4 \otimes H_4$ may be involved, though the exact cause has not been isolated).
- **Computational limit estimate [Estimate / Limitation]:** Because sedenions $O_{16}$ self-destruct [S1], the only exact algebraic control for $K=2$ ($N=64 = O_8^{\otimes 2}$) is **$K=3$ ($N=512 = O_8^{\otimes 3}$)**. However, unmodified full $512^3$ iteration requires **$4 N^5 \approx 1.4 \times 10^{14}$ FP64 FLOP/step** and 512 GB–1 TB of memory for monolithic expansion (several GB VRAM plus $1.4 \times 10^{14}$ FLOP/step even when index-sliced); full $512^3$ execution itself has not been performed. Conversely, subspace compression or truncation for speed alters rounding order and weak leaks, diverting trajectories to different attractors—as directly demonstrated by `tri_loop_n512_thaw_long_run_v0.py` (a $128^3$-truncated compression engine on $O_8 \otimes O_8 \otimes M_8$, which collapsed to 32 nonzero components near $\tau \approx 190$ and deviated even on its $N=64$ control: `||P|| = 0.3775` vs. exact `0.4310` at $\tau=1000$). Consequently, **$N = 64$ ($K=2$) is estimated to be the practical upper limit for unmodified long-run sweeps on local CPU hardware**; unmodified $K=3$ ($N=512$) sweeps require datacenter-class FP64 GPUs.

---

## 6. Reproducibility Protocol (All Scripts, Raw Data, and Figures; Zero Randomness)

In `次元の生成構造/三次元正方配列の積と自己無撞着_20261127/` using Python 3 (NumPy, SciPy, Matplotlib), running the following reproduces every number and all 12 figures (JA/EN PNG & SVG):

1. `tri_loop_n64_tau10000_sweep_save_v0.py --case 2 --max-tau 10000` (exact Case 2 `.npz`, 0-diff verified)
2. `tri_loop_case2_all_states_atlas_v0.py` (raw `(i,j,k)` atlas, `6.4s`)
3. `tri_loop_D1_case2_thawed_relational_axes_v0.py` (Step D1' quaternionic 3-axis frame & $G_2$ invariance, `12.1s`)
4. `tri_loop_D2_case2_thawed_clocks_and_W_v0.py` (Step D2' two-mode desynchronization & $W^2$, `12.4s`)
5. `tri_loop_D3_case2_thawed_mds_gram_v0.py` (Step D3' log-distance MDS Gram, `7.6s`)
6. `tri_loop_D4_case2_integrated_xyzt_readout_v0.py` (Step D4' integrated readout audit, `20.9s`)
7. `tri_loop_case2_harmonics_search_v0.py` (256-step FFT harmonics search, `49.9s`)
8. `tri_loop_case2_harmonic_channel_injection_v0.py` (60-step orthogonal $j$-channel coexistence test, `31.1s`)
9. `tri_loop_D1_to_D4_harmonic_injected_v0.py` (1,000-step injected D1''–D4'' sweep, `199.4s`)
10. `tri_loop_n128_case2_init_save_v0.py` & `tri_loop_n128_case2_sweep_save_v0.py --max-tau 1000` ($N=128$ non-thawing control record, `17.6 min`)
11. `plot_D_xyzt_and_harmonics_figures_v0.py` (generates all 12 JA/EN PNG/SVG figures, `4s`)

---

## References

### A. Self-Citations
- **[T14]** N. Kihara, *The Fourteenth Thought Experiment: Why Can Different Symmetries Never Be Fully Reconciled? - Non-commensurability, Pull-in and Metastability of Integer-Selecting Symmetries, and Readout along the Direction of Evolution*, Zenodo (2026-10-12), Concept DOI: `10.5281/zenodo.23315557` / Version DOI: `10.5281/zenodo.23315558`.
- **[S1]** N. Kihara, *Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24614040` / Version DOI: `10.5281/zenodo.24614041`.
- **[S2]** N. Kihara, *Supercooled Time-Crystal Background, Probe Selection, and Four-Stage Doubling Entanglement Phase Transitions in the 3D Triangle-Loop Product*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24618399` / Version DOI: `10.5281/zenodo.24618400`.
- **[P3]** N. Kihara, *Spacetime and Internal-Space Readout Connection Hypothesis in the 3D Triangle-Loop Product (Part III)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24625962` / Version DOI: `10.5281/zenodo.24625963`.
- **[Syn]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[RJ]** N. Kihara, *General Casimir Representation Selection Theorem, Exact 114D/122D Rational Closures, Non-Existence of Single-Sector Spontaneous Stopping, and Inter-Representation Competition & SM-Breaking Freezing in the Triangle-Loop Product (Rapid Report J)*, Zenodo (2026-12-03), Concept DOI: `10.5281/zenodo.24766801` / Version DOI: `10.5281/zenodo.24766802`.

### B. External Primary Literature
- **[E1]** T. D. Newton and E. P. Wigner, *Localized States for Elementary Systems*, Rev. Mod. Phys. **21**, 400–406 (1949).
- **[E2]** D. B. Malament, *In Defense of Dogma: Why There Cannot Be a Relativistic Quantum Mechanics of (Localizable) Particles*, in *Perspectives on Quantum Reality*, ed. R. Clifton, Kluwer Academic Publishers, pp. 1–10 (1996).
- **[E3]** I. Białynicki-Birula, *Exponential Localization of Photons*, Phys. Rev. Lett. **80**, 5247–5250 (1998).
- **[E4]** S. W. Hawking, A. R. King, and P. J. McCarthy, *A new topology for curved space-time which incorporates the causal, differential, and conformal structures*, J. Math. Phys. **17**, 174–181 (1976); D. B. Malament, *The class of continuous timelike curves determines the topology of spacetime*, J. Math. Phys. **18**, 1399–1404 (1977).
- **[E5]** L. Bombelli, J. Lee, D. Meyer, and R. D. Sorkin, *Space-Time as a Causal Set*, Phys. Rev. Lett. **59**, 521–524 (1987); O. C. Stoica, *Spacetime Causal Structure and Dimension from Horismotic Relation*, Adv. Math. Phys. **2016**, 6151726 (2016).
- **[E6]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**(2), 145–205 (2002), arXiv:math/0105155.
- **[E7]** C. Furey, *$SU(3)_C \times SU(2)_L \times U(1)_Y (\times U(1)_X)$ as a symmetry of division algebraic ladder operators*, Eur. Phys. J. C **78**, 375 (2018), arXiv:1806.00612.
- **[E8]** I. J. Schoenberg, *Remarks to Maurice Fréchet's article "Sur la définition axiomatique d'une classe d'espace distanciés vectoriellement applicable sur l'espace de Hilbert"*, Ann. of Math. **36**(3), 724–732 (1935).
