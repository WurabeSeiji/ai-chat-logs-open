# Tri-Only Instability Band Across All Six GUT Cascade Steps, Nonlinear Winner-Take-All, and Antisymmetry Breaking / Angle-Tripling Map Outside $\Lambda^3$ (Rapid Report C)
## ― Full Verification of $E_8 \to E_7 \to E_6 \to SO(10) \to SU(5) \to SU(3)\times SU(2)\times U(1) \to SU(2)$ and Mechanisms Required for Multi-Gauge Coexistence ―

**Author:** Noriaki Kihara (WF System Co., Ltd.)
**ORCID:** 0009-0004-6753-4020
**Date:** November 30, 2026
**Version DOI:** 10.5281/zenodo.24675250
**Concept DOI:** 10.5281/zenodo.24675249
**Role:** Third rapid report following Rapid Report A (Schur–Casimir stability theorem and $E_8$ product splitting) and Rapid Report B (comparison with alternative cubic self-contractions). Reports deterministic, zero-randomness verification addressing Open Tasks 2 (nonlinear competition from $E_8$) and 3 (application across other simple Lie algebras) of Rapid Report A §6.

---

## Abstract

In Rapid Report A, we proved that for metric deformations $S \in R \subset \mathrm{Sym}^2(\mathfrak{g})$ around a simple Lie-algebra crystal $\mathrm{Tri}(f) = \lambda_0 f$ ($\lambda_0 = -h^\vee/2$) under the 3D triangle-loop product
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r} T_{ipq} T_{qjr} T_{rpk}, \qquad T(\tau+1) = \frac{\mathrm{Tri}(T(\tau))}{\|\mathrm{Tri}(T(\tau))\|_F}, \tag{1}$$
the exact tangent multiplier is $\mu(R) = 3 - C_2(R)/h^\vee$ (instability condition $C_2(R) < 2h^\vee$), whose threshold is exactly twice that of the Ricci flow ($C_2(R) < h^\vee$). Here we apply this theorem to the entire GUT-to-Standard-Model cascade down to $SU(2)$ and test nonlinear evolution separately in block-closure subspaces and in full $N^3$ tensor space (completely deterministic, zero random numbers).

1. **All Six GUT Cascade Steps Lie in the Tri-Only Instability Band ($h^\vee \le C_2 < 2h^\vee$) [Established inside $\Lambda^3$]:** Every step along $E_8 \to E_7\times SU(2)$ / $E_6\times SU(3)$, $E_7 \to E_6\times U(1)$, $E_6 \to SO(10)\times U(1)$, $SO(10) \to SU(5)\times U(1)$, $SU(5) \to SU(3)\times SU(2)\times U(1)$, and $SU(3) \to SU(2)\times U(1)$ is stable or neutral under the Ricci flow yet unstable under $\mathrm{Tri}$ ($\mu \in [7/5, 2]$). In particular, for $SU(5) \to SU(3)\times SU(2)\times U(1)$, both symmetry-breaking representations $\mathbf{24}$ ($\mu = 2$) and $\mathbf{75}$ ($\mu = 7/5$) lie in the Tri-only band. Inside the totally antisymmetric subspace $\Lambda^3$, $SU(2)$ ($\dim = 3$) is the unique endpoint stable against all metric deformations (*note: in full $N^3$ space, $SU(2)$ is conversely the most unstable with top multiplier `3.70`*).
2. **Nonlinear Winner-Take-All and Quadratic Drift Ordering in $E_8$ Block-Closure Subspaces [Established]:** Within the exact cubic block-closure subspaces (closure residual $\sim 10^{-14}$) of the three regular maximal product subgroups $E_7\times SU(2)$, $E_6\times SU(3)$, and $SU(5)\times SU(5)$, nonlinear iteration along the $\mathbf{3875}$ mode ($\mu = 7/5$) with $\pm\epsilon$ annihilates the coset in $\approx 30$ steps and converges 100% winner-take-all to the pure larger factor ($E_7, E_6, SU(5)$ for $+v$) or pure smaller factor ($SU(2), SU(3), SU(5)$ for $-v$). On the unit sphere, the normalization identity $\|f_H\|_F^2 = d_H h^\vee_H$ implies $|\lambda_H| = 1/(2 d_H)$, favoring lower-dimensional simple factors. The quadratic self-coupling $\alpha_2$ displays a clear ordering: $E_7\times SU(2)\;(-0.238) \to E_6\times SU(3)\;(-0.121) \to SU(5)\times SU(5)\;(0.000)$ (*this result applies to the block-closure subspace and is distinguished from full $248^3$ tensor evolution*).
3. **$\Lambda^3$ Preservation, Antisymmetry Breaking in Full $N^3$ Space ($8^3, 24^3, 45^3$), and Embedded Angle-Tripling Map [Established]:** $\mathrm{Tri}$ strictly preserves the totally antisymmetric subspace $\Lambda^3(\mathfrak{g})$, within which the Schur–Casimir spectrum exhausts all eigenvalues ($SU(3)$: `2`$\times 8$, `1`$\times 20$, `1/3`$\times 27$; $SU(2)$: no unstable modes). Outside $\Lambda^3$ in full $N^3$ space, however, stronger non-antisymmetric unstable modes exist ($SU(2)$: `3.70`, $SU(3)$: `3.12`, 0% antisymmetric; Claude Code audit `cmp_ops_fullspace_spectrum_v0.py`). In full-tensor iteration without block constraints, roundoff-seeded non-antisymmetric components grow by $\approx 3\times$/step, breaking antisymmetry and landing in our tested initial conditions on a 2-entry antisymmetric rotor $U_{abc} = -U_{cba} = \pm 1/\sqrt{2}$ ($|\lambda_{\mathrm{fin}}| = 1/2$). Stability verification (`cmp_ops_rotor_tripling_check_v0.py`) proves that this rotor is **not an attractor**, but an **unstable periodic point** ($|\mu| = 3$ along diagonal perturbations) at $\theta = \pi/2$ of the chaotic angle-tripling map $\theta \mapsto 3\theta$ ($M \mapsto M^3$ on a fixed-middle-index $2\times 2$ slice). Although $U(1)$ alone vanishes ($\mathrm{Tri}(U(1)) = 0$), along the $-s$ branches of $SU(3)$ and $SO(10)$ 99.5% of the energy lands on the `(U1, coset, coset)` rotor.
4. **Limitation of Pure $\mathrm{Tri}$ [Established] and Coexistence Mechanisms such as $\kappa$ [Hypothesis / Pending]:** Pure $\mathrm{Tri}$ alone cannot sustain simultaneous coexistence of multiple simple gauge factors inside $\Lambda^3$ block closures (winner-take-all), and breaks antisymmetry first in full $N^3$ space [Established]. Achieving Standard-Model-like multi-gauge coexistence therefore requires a stabilizing mechanism; whether the two-action coupling $\kappa$ (Parts IX–XI) or background vacuum mediation $H = O_8\otimes M_8$ (Rapid Report 3) provides such a coexistence window is separated as [Hypothesis / Pending] (Open Task 2).

---

## 1. Introduction

Rapid Report A [A] established that for any simple Lie algebra $\mathfrak{g}$, linear stability of metric deformations $S \in R \subset \mathrm{Sym}^2(\mathfrak{g})$ around the crystal $\mathrm{Tri}(f) = -\frac{h^\vee}{2} f$ is governed by
$$\mu(R) = 3 - \frac{C_2(R)}{h^\vee(\mathfrak{g})}, \qquad \text{instability condition: } C_2(R) < 2\,h^\vee(\mathfrak{g}). \tag{2}$$
For $E_8$, all four maximal product subgroups $E_7\times SU(2)$, $E_6\times SU(3)$, $SU(5)\times SU(5)$, and $G_2\times F_4$ tie at the exact same linear multiplier $\mu = 7/5$ ($\mathbf{3875}$).

Three immediate questions follow:
1. **What happens nonlinearly from $E_8$ along these product directions?** Do the two factors coexist, or does one win?
2. **How does Eq. (2) act on all simple Lie algebras below $E_8$ ($E_7, E_6, SO(10), SU(5), SU(3), SU(2)$), including Levi decompositions with $U(1)$ factors?**
3. **Do block-closure dynamics and unconstrained full-$N^3$ tensor dynamics agree or diverge?**

We answer all three questions deterministically without random numbers.

---

## 2. Tri-Only Instability Band Across All Six GUT Cascade Steps [Established]

### 2.1 Full $\mathrm{Sym}^2(\mathfrak{g})$ Spectra for $SU(2)$ through $SO(8)$

Extracting orthonormal structure-constant tensors for subalgebras embedded in the $E_8$ Dynkin diagram (`tri_loop_part12_cascade_stability_map_v0.py`) and directly diagonalizing $\mathcal{C}_2(S) = 2h^\vee S + 2\sum_a T_a S T_a$ on $\mathrm{Sym}^2(\mathfrak{g})$ gives:

| Lie algebra $\mathfrak{g}$ | $\dim$ | $h^\vee$ | $\mathrm{Sym}^2(\mathfrak{g})$ irreps (dim) | $C_2(R)$ | $\mu_{\mathrm{Tri}} = 3 - C_2/h^\vee$ | Ricci flow ($h^\vee$) | $\mathrm{Tri}$ ($2h^\vee$) |
| :--- | :---: | :---: | :--- | :---: | :---: | :--- | :--- |
| $SU(2)$ | 3 | 2 | $\mathbf{5}$ (5) | 6 | $0.000$ ($\delta_S f = 0$) | stable | **strictly stable (in $\Lambda^3$)** |
| $SU(3)$ | 8 | 3 | $\mathbf{8}$ (8) / $\mathbf{27}$ (27) | 3 / 8 | **$2.000$** / $1/3$ | neutral / stable | **unstable [Tri-only]** / stable |
| $SU(4)$ | 15 | 4 | $\mathbf{15}$ (15) / $\mathbf{20}$ (20) / $\mathbf{84}$ (84) | 4 / 6 / 10 | **$2.000$** / **$3/2$** / $1/2$ | neutral / stable / stable | **unstable [Tri-only]** $\times 2$ / stable |
| $SU(5)$ | 24 | 5 | $\mathbf{24}$ (24) / $\mathbf{75}$ (75) / $\mathbf{200}$ (200) | 5 / 8 / 12 | **$2.000$** / **$7/5$** / $3/5$ | neutral / stable / stable | **unstable [Tri-only]** $\times 2$ / stable |
| $SO(8)$ | 28 | 6 | $\mathbf{35}_{v,s,c}$ (105) / $\mathbf{300}$ (300) | 8 / 14 | **$5/3$** / $2/3$ | stable / stable | **unstable [Tri-only]** / stable |

*The overall scale mode $\mathbf{1}$ ($C_2 = 0,\ \mu = 3$) is omitted.*

### 2.2 Direct Verification of the Standard-Model Cascade with $U(1)$ Levi Factors

Although an isolated $U(1)$ has $\mathrm{Tri}(U(1)) = 0$, Eq. (2) applies directly to the sector-projected space $\mathrm{Sym}^2(\mathfrak{g})^H$ of any Levi decomposition $\mathfrak{g} = \mathfrak{h}_{\mathrm{ss}} \oplus \mathfrak{u}(1) \oplus \mathfrak{m}$ obtained by dropping one Dynkin node (all $\mathcal{C}_2$ eigenvector residuals lie between $8.2\times 10^{-16}$ and $1.7\times 10^{-14}$):

| Cascade step | $\dim\mathfrak{g}$ | $h^\vee$ | Sector dims | Unstable $C_2$ ($C_2/h^\vee$) | $\mu_{\mathrm{Tri}}$ | Ricci flow | $\mathrm{Tri}$ |
| :--- | :---: | :---: | :--- | :--- | :---: | :--- | :--- |
| $E_8 \to E_7\times SU(2)$ / $E_6\times SU(3)$ | 248 | 30 | `[133,3,112]` etc. | $48\;(1.600)$ | **$7/5 = 1.400$** | stable | **unstable [Tri-only]** |
| $E_7 \to E_6 \times U(1)$ | 133 | 18 | `[78, 1, 54]` | $28\;(1.556)$ | **$13/9 = 1.444$** | stable | **unstable [Tri-only]** |
| $E_6 \to SO(10) \times U(1)$ | 78 | 12 | `[45, 1, 32]` | $18\;(1.500)$ | **$3/2 = 1.500$** | stable | **unstable [Tri-only]** |
| $SO(10) \to SU(5) \times U(1)$ | 45 | 8 | `[24, 1, 20]` | $12\;(1.500)$ | **$3/2 = 1.500$** | stable | **unstable [Tri-only]** |
| $SU(5) \to SU(3)\times SU(2)\times U(1)$ | 24 | 5 | `[8, 3, 1, 12]` | $5\;(1.000),\ 8\;(1.600)$ | **$2.000,\ 7/5$** | neutral / stable | **unstable [Tri-only]** |
| $SU(3) \to SU(2) \times U(1)$ | 8 | 3 | `[3, 1, 4]` | $3\;(1.000)$ | **$2.000$** | neutral | **unstable [Tri-only]** |
| **$SU(2)$ (endpoint in $\Lambda^3$)** | 3 | 2 | — | none ($C_2=6$) | **$0.000$** | stable | **strictly stable (in $\Lambda^3$)** |

**Key Result:** Every one of the six steps from $E_8$ through $SU(3)\times SU(2)\times U(1)$ down to $SU(2)$ passes through the Tri-only instability band $h^\vee \le C_2 < 2h^\vee$. Inside $\Lambda^3$, $SU(2)$ is the unique simple Lie algebra with no unstable metric modes (*in full $N^3$ space, $SU(2)$ is conversely the most unstable with top multiplier `3.70`; see §4.1*).

---

## 3. Nonlinear Winner-Take-All and Quadratic Drift Ordering in $E_8$ Block-Closure Subspaces [Established]

Within the exact cubic block closures (residuals $1.1\times 10^{-14}$–$5.7\times 10^{-14}$) of $E_7\times SU(2)$, $E_6\times SU(3)$, and $SU(5)\times SU(5)$, we evaluate the quadratic self-coupling $\alpha_2$ along the $\mathbf{3875}$ eigenvector $v$ ($\|v\|_W = \|\mathbf{1}\|_W$, larger-factor component $v_0 > 0$),
$$\alpha_2 = \frac{\langle P_{\tan} q,\ v \rangle_W}{\langle v, v \rangle_W}, \qquad \frac{\mathrm{Tri}(\mathbf{1} + \epsilon v)}{\lambda_0} = \mathbf{1} + \epsilon\frac{7}{5} v + \epsilon^2 q + O(\epsilon^3), \tag{3}$$
and track nonlinear iteration from $\epsilon_0 = 10^{-4}$ in both $\pm v$ directions (`tri_loop_part12_e8_nonlinear_competition_v0.py`):

| Splitting $H_1 \times H_2$ | $\alpha_2$ | $+v$ endpoint (steps) | $-v$ endpoint (steps) | Final $|\lambda_{\mathrm{fin}}|$ ($+v$ / $-v$) | $1/(2|\lambda_{\mathrm{fin}}|)$ |
| :--- | :---: | :--- | :--- | :---: | :---: |
| $E_7 \times SU(2)$ | **$-0.237620$** | Pure $E_7$ 100% (31) | Pure $SU(2)$ 100% (29) | `0.003759` / `0.166667` | `133.0000` / `3.0000` |
| $E_6 \times SU(3)$ | **$-0.120990$** | Pure $E_6$ 100% (31) | Pure $SU(3)$ 100% (30) | `0.006410` / `0.062500` | `78.0000` / `8.0000` |
| $SU(5) \times SU(5)$ | **$0.000000$** | Pure $SU(5)_1$ 100% (31) | Pure $SU(5)_2$ 100% (31) | `0.020833` / `0.020833` | `24.0000` / `24.0000` |

*All fixed-point residuals lie between $10^{-16}$ and $10^{-41}$.*

### 3.1 Normalization Identity $|\lambda_H| = 1/(2 d_H)$
For any simple Lie algebra $H$ (dimension $d_H$, dual Coxeter number $h^\vee_H$), $\|f_H\|_F^2 = d_H h^\vee_H$ and $\mathrm{Tri}(f_H) = -\frac{h^\vee_H}{2} f_H$. On the unit sphere $\|U_H\|_F = 1$ ($U_H = f_H/\sqrt{d_H h^\vee_H}$), $h^\vee_H$ cancels identically, giving the normalization identity
$$|\lambda_H| = |I_{K_4}(U_H)| = \frac{h^\vee_H / 2}{d_H h^\vee_H} = \frac{1}{2\,d_H} \tag{4}$$
($E_8: 1/496$, $E_7: 1/266$, $E_6: 1/156$, $SU(5): 1/48$, $SU(3): 1/16$, $SU(2): 1/6$). Because $\mathrm{Tri}$ is the gradient flow of $I_{K_4}$ on $\Lambda^3$ (Rapid Report B), smaller-dimensional simple factors carry larger potential values.

### 3.2 Quadratic Drift Ordering and Scope Boundary
Although all three regular products share the same linear multiplier $\mu = 7/5$, the quadratic drift $\alpha_2$ orders them strictly as $E_7\times SU(2)\;(-0.238) \to E_6\times SU(3)\;(-0.121) \to SU(5)\times SU(5)\;(0.000)$, accelerating collapse toward the smaller factor ($-v$) more strongly for more asymmetric splittings.

**Explicit Scope Boundary:** This section holds within the block-closure subspace where weights are uniform inside each block; unconstrained full-$248^3$ tensor evolution remains unverified and is distinguished from the small-algebra full-tensor runs below.

---

## 4. Direct Full-Tensor Iteration in $8^3, 24^3, 45^3$ [Established]

Removing all block constraints and iterating Eq. (1) directly in full $N^3$ tensor space from $\epsilon_0 = 10^{-3}$ (`tri_loop_part12_su5_sm_nonlinear_v0.py`) yields:

| Splitting (full space) | Unstable mode ($\mu_{\mathrm{Tri}}$) | Sign | Steps | $|\lambda_{\mathrm{fin}}|$ | Surviving sector (energy share) |
| :--- | :--- | :---: | :---: | :---: | :--- |
| $SU(3)\to SU(2)\times U(1)$ ($8^3$) | $C_2=3\;(\mu=2.0)$ | $+s$ | 42 | `0.500000` | `(H1=SU2, H1, H1)`: **100.0%** |
| | | $-s$ | 51 | `0.500000` | `(U1, coset, coset)`: **99.57%** |
| $SU(5)\to SU(3)\times SU(2)\times U(1)$ ($24^3$) | $C_2=5\;(\mathbf{24},\ \mu=2.0)$ | $+s$ | 57 | `0.499990` | `(H1=SU3, H1, H1)`: **100.0%** |
| | | $-s$ | 46 | `0.500000` | `(H2=SU2, H2, H2)`: **100.0%** |
| | $C_2=8\;(\mathbf{75},\ \mu=7/5)$ | $+s$ | 45 | `0.500000` | `(H2=SU2, H2, H2)`: **100.0%** |
| | | $-s$ | 49 | `0.500000` | `(H2=SU2, H2, H2)`: **100.0%** |
| $SO(10)\to SU(5)\times U(1)$ ($45^3$) | $C_2=12\;(\mu=3/2)$ | $+s$ | 150+ | `0.500000` | `(H1=SU5, H1, H1)`: **100.0%** |
| | | $-s$ | 48 | `0.500000` | `(U1, coset, coset)`: **99.49%** |

### 4.1 Nature of the $|\lambda_{\mathrm{fin}}| = 1/2$ Fixed Point (Unstable Periodic Point of the Angle-Tripling Map) and Mechanism Outside $\Lambda^3$
Whereas the largest simple Lie-algebra eigenvalue inside $\Lambda^3$ is $|\lambda| = 1/6$ ($SU(2)$), all full-tensor runs above landed at **$|\lambda_{\mathrm{fin}}| = 1/2$**. Direct inspection shows exactly two nonzero entries:
$$U_{a,b,c} = +\frac{1}{\sqrt{2}}, \qquad U_{c,b,a} = -\frac{1}{\sqrt{2}} \quad \Longrightarrow \quad \mathrm{Tri}(U) = -\frac{1}{2} U, \tag{5}$$
a $2\times 2$ antisymmetric rotation matrix ($i\sigma_y$-type) at fixed middle index $b$.

Two audits by Claude Code (`cmp_ops_fullspace_spectrum_v0.py`, `cmp_ops_rotor_tripling_check_v0.py`) completely explain this behavior:
1. **Exact $\Lambda^3(\mathfrak{g})$ Preservation:** $\mathrm{Tri}$ strictly preserves $\Lambda^3(\mathfrak{g})$, where the full tangent spectrum coincides with the Schur–Casimir theorem ($SU(2)$: no unstable modes; $SU(3)$: `2`$\times 8$, `1`$\times 20$, `1/3`$\times 27$). Thus the cascade map of §2 holds strictly inside $\Lambda^3$.
2. **Stronger Instability Outside $\Lambda^3$:** In full $N^3$ space, larger multipliers exist purely outside $\Lambda^3$ (0% antisymmetric, $\sim 30\%$ symmetric + $\sim 70\%$ mixed): `3.701562` ($\times 3$) for $SU(2)$ and `3.118846` ($\times 8$) for $SU(3)$. Roundoff-seeded non-antisymmetric components ($\sim 10^{-16}$) grow by $\approx 3\times$/step and break antisymmetry around steps 30–50.
3. **Not an Attractor — Unstable Periodic Point of the Angle-Tripling Map:** On a fixed-middle-index $2\times 2$ slice, $\mathrm{Tri}$ acts as matrix cubing $M \mapsto M^3$, which on 2D rotations $R(\theta)$ reduces to the chaotic **angle-tripling map $\theta \mapsto 3\theta$** ($z \mapsto z^3$; potentially related to the triple-angle discretization of Rapid Report 4, pending cross-check). The 2-entry rotor (5) is the $\theta = \pi/2$ unstable periodic point ($3\pi/2 \equiv -\pi/2$) with an unstable multiplier **$|\mu| = 3$** along diagonal perturbations $(a,b,a), (c,b,c)$ (verified for $N=3, 8$). Hence one **cannot** claim that Lie-algebra crystals generically collapse to the rotor; the landing in Experiment 3 is a saddle landing enabled by the zero-diagonal symmetry of the initial perturbations and roundoff structure.

Consequently, **cascade dynamics inside $\Lambda^3$ (Lie-bracket sector)** and **full-$N^3$ dynamics (where antisymmetry breaks first)** must be explicitly separated as distinct state spaces.

### 4.2 Behavior of the $U(1)$ Factor
Although $U(1)$ vanishes in isolation ($\mathrm{Tri}(U(1)) = 0$), along the $-s$ branches of $SU(3)\to SU(2)\times U(1)$ and $SO(10)\to SU(5)\times U(1)$, 99.5% of the energy concentrated in the charged `(U1, coset, coset)` coupling block and landed on the 2-entry rotor. Along both $\pm s$ branches of the $\mathbf{75}$ mode ($\mu=7/5$) in $SU(5)$, 100% of the energy concentrated in the $SU(2)$ sector.

---

## 5. Discussion

1. **GUT Cascade and the Tri-Only Band [Established in $\Lambda^3$ + Hypothesis]:** It is an established mathematical and numerical fact inside $\Lambda^3$ that all six steps from $E_8$ to $SU(2)$ fall in $h^\vee \le C_2 < 2h^\vee$. Interpreting this as the dynamical origin of multi-stage grand unified symmetry breaking is separated as [Hypothesis / Pending].
2. **Limitation of Pure $\mathrm{Tri}$ [Established] vs. Coexistence Mechanisms [Hypothesis / Pending]:** Under pure $\mathrm{Tri}$ alone, $\Lambda^3$ block-closure dynamics produces winner-take-all collapse to a single simple factor, while full $N^3$ dynamics breaks antisymmetry first [Established]. Simultaneous coexistence of $SU(3)_C, SU(2)_L, U(1)_Y$ therefore requires a stabilizing mechanism. Whether the two-action coupling $\kappa$ (Parts IX–XI) or background vacuum $H = O_8\otimes M_8$ mediation (Rapid Report 3) halts both winner-take-all and antisymmetry breaking is [Hypothesis / Pending] (Open Task 2).

---

## 6. Open Tasks

1. **Full $248^3$ $E_8$ direct iteration:** Test whether unconstrained $248^3$ $E_8$ evolution exhibits metastable plateaus (supercooling) before antisymmetry breaking.
2. **Coexistence window under $\kappa$ for $SU(5) \to SU(3)\times SU(2)\times U(1)$:** Test in full 24D space whether coupling $\kappa$ stabilizes multi-gauge coexistence and suppresses antisymmetry breaking.
3. **Complete $\mathrm{Sym}^2(\mathfrak{g})$ classification for $G_2$ and $F_4$:** Add the remaining two exceptional algebras to complete the full 5-exceptional-algebra cascade map.

---

## 7. Reproducibility & Public Files

- $E_8$ nonlinear evolution & quadratic drift: `tri_loop_part12_e8_nonlinear_competition_v0.py` → `results/tri_loop_part12_e8_nonlinear_competition_v0.txt`
- GUT cascade stability map: `tri_loop_part12_cascade_stability_map_v0.py` → `results/tri_loop_part12_cascade_stability_map_v0.txt`
- Full-tensor $SU(3), SU(5), SO(10)$ iteration: `tri_loop_part12_su5_sm_nonlinear_v0.py` → `results/tri_loop_part12_su5_sm_nonlinear_v0.txt`
- Full-space tangent spectra for $SU(2), SU(3)$ (Claude Code audit): `cmp_ops_fullspace_spectrum_v0.py` → `results/cmp_ops_fullspace_spectrum_v0.txt`
- Rotor stability & angle-tripling map audit (Claude Code audit): `cmp_ops_rotor_tripling_check_v0.py` → `results/cmp_ops_rotor_tripling_check_v0.txt`

All scripts are deterministic with zero random numbers (`numpy` + `tri_loop_part11_e8_crystal_and_lock_v0.py` / `cmp_ops_common_v0.py`).

---

## References

### A. Self-Citations
- **[S1]** N. Kihara, *Crystal Selection and Melting via 3D Cubic Triangle-Loop Product (Rapid Report 1)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24614040` / Version DOI: `10.5281/zenodo.24614041` (revised Concept `24616930` / Version `24616931`).
- **[S3]** N. Kihara, *SO(3) Spin Selection, G_2/SU(3) Gauge Symmetry, Spatial Harmonic Localization, and Exact Two-Particle Coexistence (Rapid Report 3)*, Zenodo (2026-11-28), Concept DOI: `10.5281/zenodo.24619356` / Version DOI: `10.5281/zenodo.24619357`.
- **[P9]** N. Kihara, *Exact Gauge Structure-Constant Crystallinity, Emergent Arnold Tongues, and Interim RG-Running Audit (Part IX)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24639626` / Version DOI: `10.5281/zenodo.24639627`.
- **[P11]** N. Kihara, *248D E_8 Tri(f) Exact Crystal Theorem, Selective SSB via 7/5, and Triple-Constraint Intersection (Part XI)*, Zenodo (2026-11-29), Concept DOI: `10.5281/zenodo.24640678` / Version DOI: `10.5281/zenodo.24640679`.
- **[S]** N. Kihara, *Synthesis of Unified Structures in the 3D Cubic Triangle-Loop Product and Self-Review Audit of 18 Prior Papers (Second Synthesis Paper)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24667653` / Version DOI: `10.5281/zenodo.24667654`.
- **[A]** N. Kihara, *Schur–Casimir Stability Theorem and Product Splitting of E_8 in the 3D Triangle-Loop Product (Rapid Report A)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672927` / Version DOI: `10.5281/zenodo.24672928`.
- **[B]** N. Kihara, *Comparison of the Triangle-Loop Product with Alternative Cubic Self-Contractions: Tetrahedral Tensor Models, Melonic Gradients, and 216 Variants (Rapid Report B)*, Zenodo (2026-11-30), Concept DOI: `10.5281/zenodo.24672929` / Version DOI: `10.5281/zenodo.24672930`.

### B. External Literature
- **[E1]** H. Georgi and S. L. Glashow, *Unity of all elementary-particle forces*, Phys. Rev. Lett. **32**, 438 (1974).
- **[E2]** R. Slansky, *Group theory for unified model building*, Phys. Rep. **79**, 1–128 (1981).
- **[E3]** S. J. Hall, *The canonical Einstein metric on G2 is dynamically unstable under the Ricci flow*, arXiv:1808.00344.
- **[E4]** J. Lauret, *On the stability of homogeneous Einstein manifolds*, arXiv:2105.06336.
