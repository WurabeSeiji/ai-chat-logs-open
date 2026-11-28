# Pure $SU(3)_C$ Multi-Shell Color Confinement, Two-Action Coupling $\kappa$ Phase Diagram, and Local-Fiber-Lock $q\bar{q}$ Attraction–Repulsion Reversal in the 3D Triangle-Loop Product (Part VIII)
## ― Explicit Falsification Boundaries of the Single Homogeneous Action ($\kappa=1$), Exact Rational Phase Laws ($1-\frac{4}{5}\kappa$ vs. $1-\frac{8}{5}\kappa$, $\kappa_{c,2}=5/6$), and Emergent Singlet Attraction vs. Octet Repulsion ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** November 29, 2026
**Version DOI:** (Pending Zenodo registration)
**Concept DOI:** (Pending Zenodo registration)
**Positioning:** First paper of Phase 2 (**Part VIII**) of the 3D triangle-loop product series, following Phase 1 Parts I–VII (Concept DOIs: `24622200`, `24622565`, `24625962`, `24626592`, `24627519`, `24628297`, `24628776`). On the Higgs-free, pure $G_2 \supset SU(3)_C$-invariant multi-shell vacuum $O_8^{\otimes K}\otimes O_8^{\mathrm{int}}$ ($K=1,2,3$, up to $N=4{,}096$), we perform zero-truncation exact-closure verification of color-singlet, triplet, and octet dynamics without random numbers (`tri_loop_part8_su3_confinement_v0.py`, `tri_loop_part8_kappa_lock_test_v0.py`, `tri_loop_part8_kappa_phase_sweep_v0.py`). We (1) establish exact rational Jacobian selection and $K=3$ exponential core trapping ($\sim 10^{-3d}$) at $\kappa=1$ while explicitly identifying the **falsification boundary** (absence of static linear confinement $V(r)=\sigma r$ and simple Casimir scaling), (2) diagnose its root cause as the lack of a competing locking mechanism in a single homogeneous action, and (3) show that introducing **one two-action coupling constant $\kappa$ and site-wise local fiber normalization (`SITE` lock)** immediately unlocks an exact rational phase diagram, a gluon-only unstable window, full-shell color flux expansion, and **exact sign reversal of the $q\bar{q}$ potential into singlet attraction (2.79×) vs. octet repulsion (2.43×)**.

---

## Abstract

Phase 1 (Parts I–VII) derived the Standard Model gauge group, maximal parity violation, multi-shell gravity, CHSH Bell violation, and the three-generation $J_3(\mathbb{O})$ structure from the single parameter-free, degree-3 homogeneous map $\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}$ with global normalization. In Part VIII, we test **pure $SU(3)_C$ multi-shell color confinement without Higgs condensation** to machine precision and establish four results:

1. **Pure $SU(3)_C$-invariant vacuum and zero-truncation Casimir closures [QCD-0]**: The pure octonion vacuum $O_8^{\mathrm{int}}$ is strictly $G_2 \supset SU(3)_C$-invariant ($\max\|SU(3)_C(O_8)\| = 1.348 \times 10^{-16}$). Color singlets (`1_lep`: 5D, `1_meson`: 7D), triplet (`3_quark`: 22D), and octets (`8_gluon_T3`: 10D, `8_sym_T3`/`T8`: 13D) are exact eigenstates of the quadratic Casimir $C_2 \in \{0, 4/3, 3\}$ (error $\le 7.6 \times 10^{-16}$) with zero-truncation finite closures matching the $K=1$ ($64^3$) dense array to `1e-16` (`1.25e-12` for 22D).
2. **Pure single-action ($\kappa=1$) selection and explicit falsification boundaries [QCD-1–QCD-4]**: Under the 2-step linearized Jacobian $L_2$ on pure $O_8$ ($K=0$), color singlets and symmetric octets are stable ($\sqrt{\|L_2\|} < 1$; exact overlaps $\langle P, L_2(P)\rangle = 19/27, 7/9$), whereas **only isolated quarks (`3_quark`: $5/6$, $\sqrt{\|L_2\|}=1.089$) and antisymmetric gluons (`8_gluon_T3`: $5/9$, $\sqrt{\|L_2\|}=1.067$) are linearly unstable**. In the $K=3$ ($N=4{,}096$) nonlinear phase, `8_gluon_T3` undergoes exponential core trapping $\langle C_2\rangle(d) = [2.891,\; 1.96\times 10^{-4},\; 2.56\times 10^{-7},\; 1.85\times 10^{-10}] \sim 10^{-3d}$. However, because pure $O_8^{\otimes K}\otimes O_8^{\mathrm{int}}$ is itself linearly unstable ($\lambda_R > 1$) and global normalization collapses distant shell amplitudes to zero, **neither a static linear confining potential $V(r)=\sigma r$ nor simple Casimir scaling $C_2(\mathbf{8})/C_2(\mathbf{3})=9/4$ emerges at $\kappa=1$**.
3. **Exact rational phase diagram of the two-action coupling $\kappa$ and gluon-only unstable window [LOCK-0]**: Coupling Action 1 (linear self-retention $T$) and Action 2 (cubic loop product $\widehat{\mathrm{Tri}}(T)$) via one dimensionless coupling constant $\kappa$ in $T(\tau+1)=\mathrm{Norm}((1-\kappa)T + \kappa\widehat{\mathrm{Tri}}(T))$ locks pure $O_8$ into an exact stationary fixed point $O_8^*(\kappa)$ (residual `0.000e+00`) for $\kappa < 5/6$. Its decay rates obey exact rational linear laws without tuning: for $\kappa \le 5/8$, **`1_lep`/`1_meson`/`8_sym` follow $\mu = 1 - \frac{4}{5}\kappa$ while `8_gluon_T3` follows $\mu = 1 - \frac{8}{5}\kappa$ (exact $2:1$ gap ratio)**; for $5/8 \le \kappa < 5/6$, $\mu = \frac{12}{5}\kappa - 1$, bifurcating at $\kappa_{c,2}=5/6$. In the window $\kappa \in [0.763, 5/6)$, **only `8_gluon_T3` destabilizes ($\mu \approx 1.32 > 1$) while all color singlets remain stable**.
4. **Local-fiber-lock $q\bar{q}$ attraction–repulsion reversal and multi-shell flux expansion [LOCK-1–LOCK-3]**: Replacing global normalization with parameter-free site-wise local fiber normalization (`SITE` lock) at $\kappa=0.20$ reverses the $q\bar{q}$ separation ($d=0 \leftrightarrow 1$) sign completely: **color singlets drop by 2.79× upon separation (attractive)**, whereas **color octets rise by 2.43× upon separation (repulsive)**. At $K=2$ ($N=512$, $\kappa=0.50$), `8_gluon_T3` avoids point collapse and spreads its color Casimir across all shells as $\langle C_2\rangle(d) = [0.734,\; 0.510,\; 0.511]$.

---

## 1. Introduction: Pure $SU(3)_C$ Multi-Shell Dynamics and Falsification Boundaries

Parts I–VII [P1–P7] established that the single degree-3 homogeneous map $\mathrm{Tri}(T)$ selects the algebraic backbone of the Standard Model and three generations ($J_3(\mathbb{O})$) without free parameters. Yet Part VII [P7] showed that the Koide ratio $Q$ does not lock universally under pure $\mathrm{Tri}(T)$. Here we test pure $SU(3)_C$ color confinement on the Higgs-free multi-shell vacuum $O_8^{\otimes K}\otimes O_8^{\mathrm{int}}$ to determine what pure $\mathrm{Tri}(T)$ can and cannot lock, tagging every claim as **[Known]**, **[Part I–VII Established]**, **[Part VIII Verified]**, or **[Hypothesis / Unverified]**. The iteration step is denoted $\tau$ throughout.

---

## 2. Pure $SU(3)_C$-Invariant Vacuum and Exact Casimir Closures [Part VIII Verified QCD-0]

From the 14D derivation algebra $\mathfrak{g}_2 = \mathrm{Der}(O_8)$, the stabilizer of $e_7$ yields $SU(3)_C$ (8D, normalized $\mathrm{Tr}(T_a^T T_a) = 1$), decomposing $\{e_1,\dots,e_6\}$ into three complex color pairs `[(1,6,-1), (2,5,+1), (3,4,+1)]`. The normalized octonion table $O_{8n} = O_8/\|O_8\|_F$ satisfies:
$$\max_{G \in \mathfrak{g}_2} \|G(O_{8n})\|_F = 2.482 \times 10^{-16}, \qquad \max_{T \in \mathfrak{su}(3)_C} \|T(O_{8n})\|_F = 1.348 \times 10^{-16}.$$

Constructing seven exact eigenstates of the quadratic Casimir $C_2 = -\sum_{a=1}^8 \mathcal{D}_{T_a}^2$ on $O_{8n}$ and cross-checking their exact closures (`build_closure([O8n, P])`) against the $K=1$ ($64^3$) dense array ($\varepsilon=0.10, \tau=20$) gives Table 1 (`tri_loop_part8_su3_confinement_v0.py`):

| Representation | Structure ($b$-slice & color-pair basis) | $C_2$ eigenvalue | Eigen-error | Inner closure | $K=1$ dense error |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `1_lep` | Lepton singlet $\delta_{000}$ | `0.000000` | `0.00e+00` | **5D** | `6.661e-16` |
| `1_meson` | Meson singlet $\frac{1}{\sqrt{6}}(P_1+P_2+P_3)$ at $b=0$ | `0.000000` | `6.21e-17` | **7D** | `2.498e-16` |
| `8_gluon_T3` | Antisymmetric gluon $\frac{1}{2}(J_1-J_2)$ at $b=0$ | `3.000000` | `5.04e-16` | **10D** | `1.527e-16` |
| `8_sym_T3` | Symmetric octet $\frac{1}{2}(P_1-P_2)$ at $b=0$ | `3.000000` | `6.53e-16` | **13D** | `1.110e-16` |
| `8_sym_T8` | Symmetric octet $\frac{1}{\sqrt{12}}(P_1+P_2-2P_3)$ at $b=0$ | `3.000000` | `7.01e-16` | **13D** | `8.327e-16` |
| `8_gluon_T8_7` | Antisymmetric octet $\frac{1}{\sqrt{12}}(J_1+J_2-2J_3)$ at $b=7$ | `3.000000` | `7.60e-16` | **13D** | `1.110e-16` |
| `3_quark` | Isolated quark triplet $\delta_{100}$ | `1.333333` ($4/3$) | `9.57e-17` | **22D** | `1.253e-12` |

Together with the 5D outer closure $\{O_{8n}, \delta_{000}\}$, these finite bases enable exact zero-truncation evolution up to $K=3$ ($N=4{,}096$, equivalent to $6.87\times 10^{10}$ dense entries).

---

## 3. Pure Single-Action ($\kappa=1$) Results and Explicit Falsification Boundaries [Part VIII Verified QCD-1–4]

### 3.1 Exact Rational Jacobian Spectrum and Isolated-Color Instability (QCD-1, QCD-4)
Under $\mathrm{Tri}(T)$, pure $O_{8n}$ forms a period-2 $G_2$-invariant crystal ($\|\mathrm{Tri}(O_{8n})\| = 3/32$). Table 2 summarizes the 2-step linearized Jacobian $L_2$ at $K=0$ (Fig. 1(b)) and multi-shell growth rates $\lambda_R$ at $K=1,2,3$:

| Representation | $C_2$ | $\langle P, L_2(P)\rangle$ (exact rational) | $K=0$ stability $\sqrt{\|L_2\|}$ | $K=1$ $d_1/d_0$ | $K=1$ $\lambda_R$ | $K=2$ $\lambda_R$ | $K=3$ $\lambda_R$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1_meson` | $0$ | `0.295019` | **`0.6823 < 1` (stable)** | `0.5057` | `1.2203` | `1.2200` | `1.1453` |
| `1_lep` | $0$ | **`19/27`** (`0.703704`) | **`0.9050 < 1` (stable)** | `0.3882` | `1.2208` | `1.2194` | `1.1353` |
| `8_sym_T3 / T8` | $3$ | **`7/9`** (`0.777778`) | **`0.9316 < 1` (stable)** | `0.3600` | `1.2209` | `1.2186` | — |
| **`8_gluon_T3`** | $3$ | **`5/9`** (`0.555556`) | **`1.0670 > 1` (unstable)** | `0.3514` | **`1.6657`** | **`1.6619`** | **`1.4463`** |
| **`3_quark`** | $4/3$ | **`5/6`** (`0.833333`) | **`1.0892 > 1` (most unstable)** | `0.3909` | **`1.6606`** | — | — |

Only isolated quarks (`3_quark`) and antisymmetric gluons (`8_gluon_T3`) are linearly unstable at $K=0$, driving the fastest multi-shell vacuum reorganization ($\lambda_R \approx 1.66$ vs. $1.22$). Nonlinear attractor norms $\|\mathrm{Tri}\|$ also separate into exact rationals (`1_meson` $=1/6$, `8_gluon_T3` $=1/4$, `8_sym_T3` $=1/2$).

### 3.2 $K=3$ Exponential Core Trapping and $q\bar{q}$ Splitting (QCD-2, QCD-3)
- At $K=3$ ($N=4{,}096$, $\varepsilon=0.05$, $\tau=10$), the local Casimir density of `8_gluon_T3` decays by $\sim 10^{-3}$ per shell: $\langle C_2\rangle(d) = \mathbf{[2.891,\; 1.962\times 10^{-4},\; 2.561\times 10^{-7},\; 1.847\times 10^{-10}]}$ (Fig. 2(a), red curve).
- In the $K=1$ dense $q\bar{q}$ pair test, separating $d=0 \to 1$ reduces singlet $\|\mathrm{Tri}\|(\tau=30)$ by 2.0× (`0.1666 → 0.0849`) vs. **22.6×** for the octet (`0.4997 → 0.0221`), and two-site localized same-color (`0.01289`) vs. different-color (`0.38320`) pairs differ by 30×.

### 3.3 Explicit Falsification Boundaries at $\kappa=1$
Two clear boundaries separate pure $\mathrm{Tri}(T)$ ($\kappa=1$) from standard lattice QCD [E1]:
1. **No static linear confining potential $V(r)=\sigma r$**: Pure $O_8^{\otimes K}\otimes O_8^{\mathrm{int}}$ is itself linearly unstable ($\lambda_R > 1$) toward $M_8$ crystallization, and global normalization $T/\|T\|_F$ collapses distant shell amplitudes as $10^{-3d}$, preventing an extended flux tube.
2. **No simple Casimir scaling $C_2(\mathbf{8})/C_2(\mathbf{3}) = 9/4$**: Symmetric (`7/9`, stable) and antisymmetric (`5/9`, unstable) octets carry identical $C_2=3$ yet opposite stability because $\mathrm{Tri}(T)$ distinguishes commutator-like (antisymmetric) from Jordan-like (symmetric) channels.

---

## 4. Two-Action Coupling $\kappa$ Phase Diagram and Exact Rational Laws [Part VIII Verified LOCK-0]

Because a single homogeneous action lacks any competing scale, we couple Action 1 (linear self-retention $T$) and Action 2 (cubic loop product $\widehat{\mathrm{Tri}}(T) = \mathrm{Tri}(T)/\|\mathrm{Tri}(T)\|_F$) via one dimensionless coupling constant $\kappa \in (0, 1]$:
$$T(\tau + 1) = \mathrm{Norm}\!\Big((1 - \kappa)\, T(\tau) \;+\; \kappa\, \widehat{\mathrm{Tri}}(T(\tau))\Big).$$

Sweeping $\kappa \in [0.02, 1.00]$ on pure $O_8$ ($K=0$) (`tri_loop_part8_kappa_lock_test_v0.py`, `tri_loop_part8_kappa_phase_sweep_v0.py`, Fig. 1(a)) uncovers exact rational phase laws:

1. **Stationary fixed-point phase ($0 < \kappa < \kappa_{c,1}$)**: Pure $O_8$ locks to a strictly stationary $SU(3)_C$-invariant fixed point $O_8^*(\kappa)$ (residual `0.000e+00`, $\max\|SU(3)_C(O_8^*)\| = 1.481\times 10^{-16}$) with exact linear decay rates:
   $$\mu_{\text{1\_lep, 1\_meson, 8\_sym}}(\kappa) = \begin{cases} 1 - \dfrac{4}{5}\kappa & \left(0 < \kappa \le \dfrac{5}{8}\right), \\[6pt] \dfrac{12}{5}\kappa - 1 & \left(\dfrac{5}{8} \le \kappa < \dfrac{5}{6}\right), \end{cases} \qquad \mu_{\text{8\_gluon\_T3}}(\kappa) = 1 - \dfrac{8}{5}\kappa \quad (\kappa \le 0.30).$$
   The gluon gap is **strictly $2:1$** relative to singlets; the turnaround occurs at $\kappa = 5/8 = 0.625$ ($\mu_{\min}=1/2$); the period-2 vacuum bifurcation occurs at $\frac{12}{5}\kappa_{c,2}-1=1 \iff \mathbf{\kappa_{c,2}=5/6=0.8333\dots}$ (finite-time bisection `0.828347`); and `3_quark` remains strictly marginal ($\mu = 1.00000$).
2. **Gluon-only unstable window ($\kappa_{c,1} \approx 0.763 < \kappa < 5/6$)**: While all color singlets and `8_sym_T3` remain stable ($\mu < 1$) and `3_quark` stays marginal ($1.000$), **only `8_gluon_T3` jumps to an unstable branch ($\mu \approx 1.320 > 1$)**.
3. **Strong-coupling period-2 phase ($\kappa > 5/6$)**: The vacuum bifurcates to period-2 and both `3_quark` and `8_gluon_T3` grow unstably.

![Part VIII Verification (1): (a) Exact $\kappa$ phase diagram on pure $O_8$ ($K=0$) showing $1-\frac{4}{5}\kappa$ vs. $1-\frac{8}{5}\kappa$, the gluon-only unstable window $\kappa \in [0.763, 5/6)$, and the period-2 bifurcation $\kappa_{c,2}=5/6$; (b) Exact rational Jacobian spectrum and isolated-color instability at $\kappa=1$.](results/fig_p8_kappa_phase_and_rational_gaps_en.png)

---

## 5. Local-Fiber-Lock $q\bar{q}$ Attraction–Repulsion Reversal and Multi-Shell Flux Expansion [Part VIII Verified LOCK-1–3]

To prevent global normalization from collapsing outer shell amplitudes, we enforce parameter-free **site-wise local fiber normalization (`SITE` lock)**: $\|T_A\|_F = 1/\sqrt{8}$ for each outer site $A=0,\dots,7$ (the analogue of compact link normalization $U_\mu(x) \in SU(3)$ in lattice gauge theory and $|z_i|=1$ in Kuramoto oscillators; pure vacuum is invariant).

### 5.1 Exact Singlet-Attraction vs. Octet-Repulsion Sign Reversal in $K=1$ $q\bar{q}$ Separation (LOCK-2)
Table 3 and Fig. 2(b) compare same-site ($d=0$) and separated ($d=1$) $q\bar{q}$ pairs at $\kappa=0.20, \varepsilon=0.10, \tau=40$:

| Normalization | $q\bar{q}$ configuration | $\|\mathrm{Tri}\|(\tau=40)$ | Ratio $d=1 / d=0$ | $\langle C_2\rangle(40)$ | Interaction sign |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `GLOBAL` | $d=0$ Color Singlet ($\mathbf{1}$) | `1.66577e-01` | — | `2.77e-23` | — |
| `GLOBAL` | $d=1$ Color Singlet ($\mathbf{1}$) | `1.17529e-02` | `0.071×` (drop) | `1.67e-27` | Attractive |
| `GLOBAL` | $d=0$ Color Octet ($\mathbf{8}$) | `4.99711e-01` | — | `1.9994` | — |
| `GLOBAL` | $d=1$ Color Octet ($\mathbf{8}$) | `3.45346e-01` | `0.691×` (drop) | `1.9989` | (No reversal) |
| **`SITE` Lock** | $d=0$ Color Singlet ($\mathbf{1}$) | **`5.84033e-02`** | — | `9.66e-27` | — |
| **`SITE` Lock** | $d=1$ Color Singlet ($\mathbf{1}$) | **`2.09255e-02`** | **`0.358×` (2.79× drop)** | `8.31e-28` | **Attractive (bound)** |
| **`SITE` Lock** | $d=0$ Color Octet ($\mathbf{8}$) | **`2.32403e-02`** | — | `1.9476` | — |
| **`SITE` Lock** | $d=1$ Color Octet ($\mathbf{8}$) | **`5.65558e-02`** | **`2.434×` (2.43× rise)** | `1.6329` | **Repulsive** |

Under `SITE` lock + $\kappa=0.20$, the canonical QCD sign structure ($V_{\mathbf{1}}<0$ attractive vs. $V_{\mathbf{8}}>0$ repulsive) [E1, E2] emerges directly without importing QCD equations. Under `LINK` lock (`[LOCK-1]`), `1_meson` stays close to vacuum ($d(40) \approx 0.23\text{–}0.34$), while `3_quark` and `8_gluon_T3` strongly deform the vacuum and amplify $\langle C_2\rangle$ by $\sim 10^3$.

### 5.2 Avoidance of Point Collapse and Full-Shell Color Flux Expansion at $K=2$ (LOCK-3)
At $K=2$ ($N=512$, $\kappa=0.50$, $\varepsilon=0.05$, $\tau=30$; Fig. 2(a), blue curve), `1_meson` collapses to $d=0$ ($\delta E = [+818.2, -1.000, -1.000]$), whereas **`8_gluon_T3` avoids point collapse entirely and expands its color Casimir across all shells**: $\delta E = [-0.815, +16.82, +4.960]$ and $\langle C_2\rangle(d) = \mathbf{[0.734,\; 0.510,\; 0.511]}$.

![Part VIII Verification (2): (a) Local color Casimir density $\langle C_2\rangle(d)$ for `8_gluon_T3` contrasting $\kappa=1$ exponential core trapping ($\sim 10^{-3d}$) vs. $\kappa=0.5$ full-shell flux expansion; (b) $q\bar{q}$ separation ($d=0 \leftrightarrow 1$, $\kappa=0.20$) showing exact singlet-attraction (2.79×) vs. octet-repulsion (2.43×) reversal under `SITE` local fiber lock.](results/fig_p8_confinement_and_qqbar_reversal_en.png)

---

## 6. Discussion, Phase 2 Roadmap, and Reproducibility

### 6.1 Structural Limit of a Single Homogeneous Action and the Role of One Coupling $\kappa$
Through explicit falsification at $\kappa=1$, Part VIII demonstrates that a single degree-3 homogeneous action cannot self-lock finite confinement scales or RG running because it has no competing scale. Introducing **one dimensionless two-action coupling $\kappa$ plus local fiber normalization** (alongside the finite shell count $K$ acting as the minimum resolution gauge) immediately yields simple rational laws ($19/27, 7/9, 5/9, 5/6$, $1-\frac{4}{5}\kappa$ vs. $1-\frac{8}{5}\kappa$, $\kappa = 5/8, 5/6$), a gluon-only unstable window, $q\bar{q}$ singlet-attraction vs. octet-repulsion reversal, and multi-shell color flux expansion. The emergence of simple rational fractions rather than arbitrary decimals suggests that $\kappa$ itself may ultimately be selected by higher symmetry ($E_8$) or Kuramoto-type phase entrainment [E4] **[Hypothesis / Unverified]**.

### 6.2 Open Boundaries and Transition to Part IX
- **Open boundaries**: Direct measurement of multi-shell ($K \ge 2$) $q\bar{q}$ distance curves ($d=0,1,2,3$) under `SITE` lock, and the scale dependence $\kappa(K)$.
- **Next step (Part IX)**: Apply this two-action $\kappa$ + local-fiber-lock framework to resolution-gauge renormalization-group (RG) running from the bare unification ratios ($\alpha_3:\alpha_2:\alpha_1 = 1:1:1,\; \sin^2\theta_W = 3/8$).

### 6.3 Reproducibility
All results are deterministically reproduced without random numbers via `/usr/bin/python3`:
1. `tri_loop_part8_su3_confinement_v0.py` (`[QCD-0]`–`[QCD-4]`, log: `results/tri_loop_part8_su3_confinement_v0.txt`)
2. `tri_loop_part8_kappa_lock_test_v0.py` (`[LOCK-0]`–`[LOCK-3]`, log: `results/tri_loop_part8_kappa_lock_test_v0.txt`)
3. `tri_loop_part8_kappa_phase_sweep_v0.py` (fine $\kappa$ sweep, output: `results/tri_loop_part8_kappa_phase_sweep_v0.{txt,npz}`)
4. `plot_part8_figures_v0.py` (4 ja/en figures: `results/fig_p8_*_{ja,en}.png`)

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

### B. External Primary Literature
- **[E1]** K. G. Wilson, *Confinement of Quarks*, Phys. Rev. D **10**, 2445–2459 (1974).
- **[E2]** D. J. Gross and F. Wilczek, *Ultraviolet Behavior of Non-Abelian Gauge Theories*, Phys. Rev. Lett. **30**, 1343–1346 (1973); H. D. Politzer, *Reliable Perturbative Results for Strong Interactions?*, Phys. Rev. Lett. **30**, 1346–1349 (1973).
- **[E3]** J. C. Baez, *The Octonions*, Bull. Amer. Math. Soc. **39**, 145–205 (2002), arXiv:math/0105155.
- **[E4]** Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence*, Springer-Verlag (1984).
