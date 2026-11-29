# Exact Gauge Structure-Constant Crystallinity, Emergent Arnold Tongues ($m/n$ Locking Windows), and Interim RG-Running Audit in the 3D Triangle-Loop Product (Part IX)
## ― Parameter-Free $3:2:0$ Anti-Screening via $\mathrm{Tri}(f) = -\frac{1}{2}C_2(\mathrm{adj}) f$, Farey Devil's Staircase in 10D Exact Closure, Full 64D Sharp Resonance Window & Discrete Integer Ladder, and the Double-Constraint Boundary ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** November 29, 2026
**Version DOI:** 10.5281/zenodo.24639627
**Concept DOI:** 10.5281/zenodo.24639626
**Positioning:** Interim discovery paper (**Part IX**) of the 3D triangle-loop product series, following Parts I–VIII (Concept DOIs: `24622200`, `24622565`, `24625962`, `24626592`, `24627519`, `24628297`, `24628776`, `24638935`). Building on the parameter-free bare unification ($\alpha_3:\alpha_2:\alpha_1 = 1:1:1,\; \sin^2\theta_W = 3/8$) of Part VII and the two-action coupling $\kappa$ + site-wise local fiber lock (`SITE`) of Part VIII, we deterministically investigate renormalization-group (RG) running and rational $m/n$ locking windows without random numbers. We report four concrete interim discoveries (`Tri(f)` exact crystal theorem, dynamic Abelian vs. non-Abelian separation under $\kappa$, first discovery of a Farey Arnold-tongue staircase inside pure $\mathrm{Tri}(T)+\kappa$, and full 64D sharp resonance window + discrete integer ladder quantization) while explicitly delineating the remaining open boundary requiring double-constraint locking with 3-generation $J_3(\mathbb{O})$ / $E_8$ sectors.

---

## Abstract

In this background-free, algebraic-state approach based on the 3D triangle-loop product $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$, Part VIII introduced a single two-action coupling constant $\kappa$ and site-wise local fiber normalization (`SITE` lock). Here in Part IX, we extend that framework to Standard Model gauge running ($SU(3)_C \times SU(2)_L \times U(1)_Y$) and fine-grained $m/n$ locking-window sweeps, establishing four interim results and one explicit open boundary:

1. **Exact eigen-crystal theorem for Standard Model gauge structure constants [RG-4]**: Acting directly with $\mathrm{Tri}(f)$ on the Lie-algebra structure-constant tensors $f_{abc}$ extracted from $O_8^{\mathrm{ext}}\otimes O_8^{\mathrm{int}}$ yields **$\mathrm{Tri}(f_{SU(3)_C}) = -\frac{3}{2} f_{SU(3)_C}$** (rel. error `3.77e-16`), **$\mathrm{Tri}(f_{SU(2)_L}) = -1 f_{SU(2)_L}$** (error `0.00e+00`), and **$\mathrm{Tri}(f_{U(1)_Y}) = 0$**, proving that $\mathrm{Tri}(f)$ directly extracts the Yang–Mills 1-loop anti-screening ratio $3:2:0$.
2. **Dynamic Abelian vs. non-Abelian separation under $\kappa$ [RG-1]**: On the stationary vacuum $O_8^*(\kappa)$, Abelian $U(1)_{\mathrm{int}}, U(1)_{\mathrm{ext}}$ probes remain strictly marginal ($\mu_1 = 1.00000$) throughout the stationary phase ($\kappa < 5/6$), whereas non-Abelian $SU(3)_C$ and $SU(2)_L$ split for $\kappa \in [0.40, 0.75]$ and jump to $\mu_{3,2} = 1.32000 > 1$ (IR growth) inside the critical window $\kappa \in [0.763, 5/6)$.
3. **First discovery of emergent Arnold tongues (Farey devil's staircase) inside pure $\mathrm{Tri}(T)+\kappa$ [SWEEP-2, 3]**: Without importing any external Kuramoto model, a fine vectorized sweep of the zero-truncation 10D closure (`8_gluon_T3` and `SU(2)_L`) across $\kappa \in [0.6000, 0.9000]$ ($\Delta\kappa=0.0005$, 601 points × $\tau=2{,}000$) reveals a vast quasi-periodic sea (510/601 points) punctuated by **rational $m/n$ locking windows with exact Farey mediants: $p = 23 \to 24\;(\kappa=5/8) \to 49 \to 25 \to 51 \to 26\;(52) \to 27 \to 28 \to 29 \to 31$**, followed by a period-2 color-lock transition at $\kappa \in [0.760, 0.770]$.
4. **Full 64D sharp resonance window, discrete integer ladder quantization, and open boundary [64D-1–3, SWEEP-1]**: Testing the `p=25` window ($\kappa=0.6395$) on the full 64D dense array (`SITE` lock, $\tau=800$) confirms a **2.08× resonance jump** in $\|\mathrm{Tri}\|$ (`0.0395 → 0.0824`) relative to outside points (`0.6340`, `0.6440`), locking onto the discrete integer ladder **$n = \alpha_3/\alpha_2 \in \{2, 3, 6\}$** ($\sin^2\theta_W = \frac{3n}{6n+2} \in \{3/7, 9/20, 9/19\}$) and rational Casimirs $\langle C_2\rangle \in \{2/3, 1, 8/3\}$. While nonlinear $\mathrm{Tri}(f)$ self-feedback RG reaches the $M_Z$ values ($B=0.716$, $\sin^2\theta_W=0.2312$, $\alpha_{\mathrm{em}}/\alpha_s=0.0663$) after $\tau \approx 1{,}150\text{–}1{,}700$, one-generation 64D alone locks upward in $\sin^2\theta_W$, demonstrating that unique selection requires **double-constraint locking with 3-generation $J_3(\mathbb{O})$ / $E_8$ sectors** **[Hypothesis / Unverified]**.

---

## 1. Introduction: Scope of This Interim Discovery Report

Part VII [P7] derived bare gauge unification ($\alpha_3:\alpha_2:\alpha_1 = 1:1:1,\; \sin^2\theta_W = 3/8$) on 64D $O_8^{\mathrm{ext}}\otimes O_8^{\mathrm{int}}$, and Part VIII [P8] identified the minimal locking mechanism (two-action coupling $\kappa$ + site-wise local fiber normalization `SITE`). Here we report our interim verification of RG running and fine-grained $m/n$ locking windows, tagging every claim as **[Known]**, **[Part I–VIII Established]**, **[Part IX Verified]**, or **[Hypothesis / Unverified]**. The iteration step is denoted $\tau$ throughout.

---

## 2. Exact $\mathrm{Tri}(f)$ Crystal Theorem and Abelian/Non-Abelian Separation [Part IX Verified RG-0, 1, 4]

### 2.1 Exact Eigen-Crystal Theorem for SM Gauge Structure Constants (RG-4)
From the orthonormalized 64D Standard Model generators ($\mathrm{Tr}(G_a^T G_b) = \delta_{ab}$) of Part IV [P4], applying $\mathrm{Tri}(f)$ directly to $f_{abc} = \mathrm{Tr}([G_a, G_b]G_c^T)$ yields Table 1:

| Gauge group | Generators $d$ | Adjoint Casimir $\|f\|_F^2/d$ | Eigenvalue $\lambda_{\mathrm{Tri}}$ ($\mathrm{Tri}(f)=\lambda f$) | Rel. eigen-error | $\|\mathrm{Tri}(\hat{f})\|_F$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$SU(3)_C$** | 8 | `3.000000` | **`-1.500000` ($-3/2$)** | **`3.77e-16`** | `0.062500` ($1/16$) |
| **$SU(2)_L$** | 3 | `2.000000` | **`-1.000000` ($-1$)** | **`0.00e+00`** | `0.166667` ($1/6$) |
| **$U(1)_Y$** | 1 | `0.000000` | **`0.000000` ($0$)** | — | `0.000000` |

By the Jacobi identity, $\mathrm{Tri}(f) = -\frac{1}{2}C_2(\mathrm{adj})\, f$ holds identically, showing that $\mathrm{Tri}(f)$ directly extracts the Yang–Mills 1-loop anti-screening ratio $3:2:0$ [E1].

### 2.2 Dynamic Abelian vs. Non-Abelian Separation under $\kappa$ (RG-1)
Measuring 1-step growth rates $\mu_i(\kappa)$ of gauge-boson probes on pure $O_8^*(\kappa)$ (`tri_loop_part9_rg_running_v0.py`):
- **Abelian $U(1)_{\mathrm{int}}, U(1)_{\mathrm{ext}}$**: strictly marginal **$\mu_1 = 1.00000$** across $\kappa < 5/6$ (zero self-coupling).
- **Non-Abelian $SU(3)_C, SU(2)_L$**: unified at $\mu = 1 - \frac{8}{5}\kappa$ for $\kappa \le 0.30$, split for $\kappa \in [0.40, 0.75]$ ($\mu_3=0.5516, \mu_2=0.7770, \mu_1=1.0000$ at $\kappa=0.75$), and jump to **$\mu_{3,2} = 1.32000 > 1$ (IR growth)** at $\kappa = 0.80$.

---

## 3. Emergent Arnold Tongues in Pure $\mathrm{Tri}(T)+\kappa$ and Nonlinear RG [Part IX Verified SWEEP-1–3]

### 3.1 Farey Devil's Staircase in the 10D Exact Closure (SWEEP-2, 3)
A vectorized sweep of the zero-truncation 10D closure (`8_gluon_T3` and `SU(2)_L`) across $\kappa \in [0.6000, 0.9000]$ ($\Delta\kappa=0.0005$, 601 points × $\tau=2{,}000$; `tri_loop_part9_lock_window_sweep_v0.py`, 2.77 s) uncovers rational $m/n$ Arnold tongues [E3] with exact Farey mediants embedded in a 510/601-point quasi-periodic sea, without importing any external Kuramoto model [E4] (Table 2, Fig. 1(a)):

| $\kappa$ locking window | Points (width) | Exact period $p$ | Farey structure | Mean $\|\mathrm{Tri}\|$ | Mean $\langle C_2\rangle$ |
| :--- | :---: | :---: | :--- | :---: | :---: |
| `[0.6030, 0.6045]` | 4 | **$p = 23$** | $1/23$ lock | `0.077165` | `0.1310` |
| `[0.6220, 0.6250]` | 7 | **$p = 24$** | $1/24$ lock ($\kappa = 5/8$) | `0.078067` | `0.0331` |
| `[0.6315, 0.6320]` | 2 | **$p = 49$** | Farey mediant $24 + 25$ | `0.078269` | `0.8364` |
| `[0.6370, 0.6415]` | 10 | **$p = 25$** | $1/25$ lock (64D target) | `0.078155` | `0.0028` |
| `[0.6450, 0.6465]` | 2 | **$p = 51$** | Farey mediant $25 + 26$ | `0.078585` | `0.1427` |
| `[0.6490, 0.6555]` | 11 | **$p = 26$** | $1/26$ (doubling $p=52$) | `0.078590` | `0.0037` |
| `[0.6585, 0.7040]` | multiple | **$27 \to 28 \to 29 \to 31$** | Continuing staircase | `0.079–0.080` | — |
| `[0.7600, 0.7700]` | 5 | **$p = 2$** | Period-2 color transition | **`0.1199`** | **`1.9691`** |

### 3.2 Linear 1-Loop Boundary ($B=1/2$) vs. Nonlinear $\mathrm{Tri}(f)$ Self-Feedback RG (SWEEP-1)
Running the two-action RG map $x_i(\tau+1) = x_i(\tau) + \delta(1 - R|\lambda_i| - \kappa_{\mathrm{nl}}(2|\lambda_i|)^2/x_i(\tau))$ ($x_i=\alpha_i^{-1}$, $x_i(0)=40$, $|\lambda|=(3/2, 1, 0)$) for $\tau = 5{,}000$ across 1,001 points (Fig. 1(b)):
- **Linear 1-loop ($\kappa_{\mathrm{nl}}=0$)**: locks the inverse-coupling difference ratio rigidly to $B = \frac{x_3-x_2}{x_2-x_1} = \mathbf{1/2}$ independent of $R$, giving $\alpha_{\mathrm{em}}/\alpha_s = 0.1162$ at $\sin^2\theta_W=0.2312$ (matching the known non-SUSY SM 1-loop non-unification wall [E2]).
- **Nonlinear $\mathrm{Tri}(f)$ self-feedback**: at $R = \kappa_{\mathrm{nl}} = 3/2$ ($\tau=1{,}694$), the trajectory reaches **$B=0.7158$ (exp. `0.718`), $\sin^2\theta_W=0.23123$, $\alpha_{\mathrm{em}}/\alpha_s=0.06657$ (exp. `0.0663`), $\alpha_3:\alpha_2:\alpha_1 = 6.93:1.99:1.00$ (exp. `6.95:1.99:1.00`)** ($\kappa_{\mathrm{nl}}$ remains an external parameter **[Hypothesis / Unverified]**).

![Part IX Interim Verification (1): (a) Emergent Arnold tongues (Farey staircase $p=23 \to 24 \to 49 \to 25 \to 51 \to 26 \to \dots \to 31$ and period-2 transition at $\kappa\in[0.760,0.770]$) in the 10D exact closure; (b) $\mathrm{Tri}(f)$ anti-screening ($3:2:0$) vs. matter screening RG trajectory contrasting linear 1-loop ($B=1/2$) with nonlinear self-feedback reaching $M_Z$.](results/fig_p9_arnold_tongues_and_trif_rg_en.png)

---

## 4. Full 64D Sharp Resonance Window and Discrete Integer Ladder [Part IX Verified 64D-1–3, RG-2, 3]

Targeted long-horizon verification on the full 64D dense array (`SITE` lock, $\tau=800$; `tri_loop_part9_64d_lock_verify_v0.py`, Table 3, Fig. 2(a)) confirms both the sharp `p=25` resonance window and exact quantization onto the discrete integer ladder $n = \alpha_3/\alpha_2 \in \{2, 3, 6\}$, $\sin^2\theta_W = \frac{3n}{6n+2}$ derived in `[RG-3]`:

| Setup | $\kappa$ (position) | Mean $\|\mathrm{Tri}\|$ | $\langle C_2\rangle$ | $\sin^2\theta_W$ | $\alpha_3:\alpha_2:\alpha_1$ | Ladder $n$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `[64D-1]` Deloc | `0.6340` ($p=25$ left out) | `3.953e-02` | `1.1980` | `0.4169` | `1.40 : 0.84 : 1.00` | — |
| **`[64D-1]` Deloc** | **`0.6395` ($p=25$ IN)** | **`8.240e-02` (2.08×)** | **`0.3771`** | **`0.4737` ($9/19$)** | **`4.00 : 0.67 : 1.00`** | **$n = 6$** |
| `[64D-1]` Deloc | `0.6440` ($p=25$ right out) | `4.387e-02` | `0.6249` | `0.4500` ($9/20$) | `2.20 : 0.73 : 1.00` | $n = 3$ |
| `[64D-2]` Local | `0.6240` ($p=24$ cand.) | `6.235e-02` | **`1.0000` ($1$)** | **`0.4286` ($3/7$)** | **`1.60 : 0.80 : 1.00`** | **$n = 2$** |
| `[64D-2]` Local | `0.6395, 0.8000` | `7.63e-02` | **`0.6667` ($2/3$)** | **`0.4500` ($9/20$)** | **`2.20 : 0.73 : 1.00`** | **$n = 3$** |
| `[64D-2]` Local | `0.7605` ($p=2$ cand.) | `6.206e-02` | **`2.6667` ($8/3$)** | **`0.4091` ($9/22$)** | `1.30 : 0.87 : 1.00` | — |

Crystallization flows (`[64D-3]`) similarly lock onto exact crystals $\|\mathrm{Tri}\| = \frac{1}{16\sqrt{2}}$ (`0.0441942`) and $\frac{1}{16}$ (`0.0625001`).

![Part IX Interim Verification (2): (a) Sharp `p=25` resonance window cross-section in full 64D (`SITE` lock, $\tau=800$, 2.08× jump at $\kappa=0.6395$); (b) Full 64D discrete integer ladder quantization ($n=2,3,6$) contrasted with the downward $M_Z$ boundary ($0.2312$).](results/fig_p9_64d_resonance_and_ladder_en.png)

---

## 5. Honest Open Boundary, Double-Constraint Hypothesis, and Reproducibility

- **Explicit falsification boundary**: While full 64D `SITE`-locked states quantize cleanly onto $n \in \{2,3,6\}$, their single-index effective $\sin^2\theta_W = \frac{3n}{6n+2}$ runs upward above $3/8$ rather than downward to $0.2312$, and the 10D Farey staircase presents many candidate $m/n$ windows without unique selection.
- **Double-constraint hypothesis (Part X+)**: Achieving unique window selection (including downward $\sin^2\theta_W$ running and ultimately $\alpha \approx 1/137.036$) requires **double-constraint intersection** between the gauge-sector locking windows established here and a second coupled locking sector—specifically (i) 3-generation $J_3(\mathbb{O})\otimes O_8^{\mathrm{ext}}$ coupling (CKM/PMNS mixing and CP phase) and (ii) unified $E_8$ (248D) structure-constant dynamics combining gauge $\mathrm{Tri}(f)$ and matter sectors **[Hypothesis / Unverified]**.
- **Reproducibility (no random numbers, `/usr/bin/python3`)**:
  1. `tri_loop_part9_rg_running_v0.py` (`[RG-0]`–`[RG-3]`, log: `results/tri_loop_part9_rg_running_v0.txt`)
  2. `tri_loop_part9_lock_window_sweep_v0.py` (`[SWEEP-1]`–`[SWEEP-3]`, log: `results/tri_loop_part9_lock_window_sweep_v0.txt`)
  3. `tri_loop_part9_64d_lock_verify_v0.py` (`[64D-1]`–`[64D-3]`, log: `results/tri_loop_part9_64d_lock_verify_v0.txt`)
  4. `plot_part9_figures_v0.py` (4 ja/en figures: `results/fig_p9_*_{ja,en}.png`)

---

## References

### A. Self-Citations
- **[P1]** N. Kihara, *Spontaneous Emergence of Quantum, Gauge, Gravitational, and Fermionic Structures from the 3D Triangle-Loop Product (Integrated Paper Part I)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24622200`.
- **[P2]** N. Kihara, *Unified Connection Hypothesis for Gravity, Electromagnetism, QCD, and Dirac Sectors in the 3D Triangle-Loop Product (Part II)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24622565`.
- **[P3]** N. Kihara, *Spacetime and Internal-Space Readout Connection Hypothesis in the 3D Triangle-Loop Product (Part III)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24625962`.
- **[P4]** N. Kihara, *Electroweak Symmetry Breaking and Maximal Parity Violation in the 3D Triangle-Loop Product (Part IV)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24626592`.
- **[P5]** N. Kihara, *Multi-Shell Large-Lattice Gravity, Causal Propagation, and Spin-2 Unlocking of $g_{00}(d)$ in the 3D Triangle-Loop Product (Part V)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24627519`.
- **[P6]** N. Kihara, *Two-Particle Dynamical Scattering, Gauge-Mediated Separation, and Dynamical CHSH Bell-Inequality Violation in the 3D Triangle-Loop Product (Part VI)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24628297`.
- **[P7]** N. Kihara, *Exceptional Jordan Algebra $J_3(\mathbb{O})$ Crystal, Three-Generation Triality, and Bare Gauge Unification in the 3D Triangle-Loop Product (Part VII)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24628776`.
- **[P8]** N. Kihara, *Pure $SU(3)_C$ Multi-Shell Color Confinement, Two-Action Coupling $\kappa$ Phase Diagram, and Local-Fiber-Lock $q\bar{q}$ Attraction–Repulsion Reversal in the 3D Triangle-Loop Product (Part VIII)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24638935`.

### B. External Primary Literature
- **[E1]** D. J. Gross and F. Wilczek, *Ultraviolet Behavior of Non-Abelian Gauge Theories*, Phys. Rev. Lett. **30**, 1343–1346 (1973); H. D. Politzer, *Reliable Perturbative Results for Strong Interactions?*, Phys. Rev. Lett. **30**, 1346–1349 (1973).
- **[E2]** H. Georgi, H. R. Quinn, and S. Weinberg, *Hierarchy of Interactions in Unified Gauge Theories*, Phys. Rev. Lett. **33**, 451–454 (1974).
- **[E3]** V. I. Arnold, *Small Denominators I: Mapping the Circle onto Itself*, Izv. Akad. Nauk SSSR Ser. Mat. **25**, 21–86 (1961).
- **[E4]** Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence*, Springer-Verlag (1984).
