# Observation Experiment of Adding One State from Outside to a Stable Background of the 3D Cubic Triangle-Loop Product ($N = 64$)
## — Localization That Does Not Break, Spreading to Half of the Outer Positions, and the Dimension, Motion, and Turn-Back of the Center Phase Read Against the Background of the Same Step —

**Author**: Noriaki Kihara (WF System Co., Ltd.)
**ORCID**: 0009-0004-6753-4020
**Date**: December 7, 2026 (v1.0, first report of the three-part observation series)
**Version DOI**: 10.5281/zenodo.24932091
**Concept DOI**: 10.5281/zenodo.24932090
**License**: CC BY 4.0
**Positioning**: For the system of the triangle-loop product $\mathrm{Tri}(T)$, this paper is the direct sequel to the erratum synthesis paper [Err] (Version DOI: `10.5281/zenodo.24886184`), which re-verified all 33 existing papers with the unlimited-exponent multiprecision engine v2.0 (`bigexp_v0_1`) in which per-step norm normalization was abolished, and it is Report 1 (addition of a single state) of the 3-part series of observation papers. Using the same normalization-free multiprecision run system as [Err], it records comprehensively, for a broad set of conditions in which 1 state is added from outside to a stable background state (4 series and 65 conditions; 130 runs at 2 precisions + 10 long runs + 2 background re-verification runs, 142 runs in total), the preservation of localization, the strong-coupling phase transition, the spatial spreading, the dimension, motion, and turn-back of the center phase, the 3-axis response, the limits of $N = 64$, and the influence of the information that had been lost by per-step norm normalization. The experiment that adds harmonics (Report 2) and the experiment that adds 2 states with different center phases (Report 3) are reported separately with the same run system.
**Repository (programs for the engine, measurement, readout, and plotting; raw data; 23 figures and the numerical values for each figure)**: `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/`

---

## Motivation

We have studied the system of the triangle-loop product using octonions, and have analyzed it as far as the fact that complex structure arises merely by letting a highly symmetric set of octonions self-interact. However, in the early low-precision numerical experiments (IEEE double precision and normalization by per-step norm division), there were cases in which computational aliases were mistaken for physical phenomena. We therefore built an unlimited-exponent, multiprecision computation system in which per-step norm normalization was abolished, re-tested and re-verified all 33 existing papers, and published the erratum synthesis [Err], which cancelled (provisionally withdrew) 5 of them.

In particular, behind the abolition of per-step norm normalization lies, beyond a mere reduction of rounding error, the concern that the quantities discarded by the per-step division (the cumulative binary exponent $E(\tau)$ and the suppressed sector that was crushed to zero in double precision) very likely contained the very basic information needed for judging harmonics, for the winding number (and its reversal), and ultimately for the readout of spacetime $(x, y, z, t)$ (rapidity, logarithmic scale, clock) [N1]. Furthermore, in the subsequent scrutiny [R1], structures such as the raw scale invariant $\|\mathrm{Tri}(\hat T)\|$, the critical escape radius $R_{\mathrm{crit}}$, and the tropical eigen-hierarchy of the suppressed sector have also been confirmed.

The largest open problem at present is that no method has been found to read out spacetime $(x, y, z, t)$ and particles from this structure. Because the approach of reading them out from the state itself had its limits, we relaxed the constraint for the time being and adopted an experimental method in which a state is added from outside to a stable background state and its response and motion are tracked over a broad range of conditions. Since this experimental system is sensitive to initial values, there was a concern that adding a state from outside would itself destroy the system, but the system was more stable than expected. Because of the limits of the CPU resources currently available, experiments have been possible only for $N = 64$, and the remaining issue is that the resolution is insufficient and the system is not an approximation that is flat over a wide range; however, since experiments up to about $N = 512$ appear feasible with large-scale CPU resources, we consider them as targets of future additional tests.

---

## Nature of this paper

This paper is an observation paper. It is not a paper that gives an answer to the readout of spacetime $(x, y, z, t)$ or particles. As a foundation for proceeding there, it records in detail, while changing the conditions, how the system behaves when 1 state is added from outside.

In the main text, claims are written in the following 3 categories.

- [Confirmed] Facts that can be read directly from the saved data, and that agreed at the 2 precisions of 256-bit and 512-bit. The numerical values were taken from the `.tsv` with the same name as the figure, from the `summary.json` of the measurement script, and from the `.json` of the readout program.
- [Interpretation] A way of reading the confirmed facts. There is room for other readings.
- [Undetermined] Things that cannot be decided by the experiments of this paper. The experiments needed to decide them are also stated.

The iteration count $\tau$ is called a "step". $\tau$ is not time. The variable name $t$ used by the measurement script (the length of the part of the background that remains in its original shape) is not time either. Neither is used in the sense of time in this paper.

---

## Abstract

In the system of the triangle-loop product using octonions,
$$\mathrm{Tri}(T)_{ijk} = \sum_{p,q,r=0}^{N-1} T_{ipq}\, T_{qjr}\, T_{rpk} \tag{1}$$
complex structure arises merely by letting a highly symmetric set of octonions self-interact. However, in the early numerical experiments based on double precision and per-step norm normalization, there were places where computational aliases were mistaken for physics. We therefore built an unlimited-exponent multiprecision engine in which per-step norm normalization was abolished, re-verified the 33 existing papers, and published the erratum synthesis [Err], which cancelled (provisionally withdrew) 5 of them. The largest remaining problem is that no method has been found to read out spacetime $(x, y, z, t)$ and particles from this structure itself. As the direct sequel to [Err], this paper therefore relaxes for the time being the constraint of direct readout from the state itself, carries out an observation experiment in which 1 state is added from outside to a stable background state and its response and motion are tracked, and also records the behavior of the raw scale and the suppressed sector that had been discarded by per-step norm normalization.

**Content of the experiment**: As the background we used the stable state $H$ obtained by adding a small seed to $O_8 \times O_8$ with $N = 64$ and running it for 400 steps [Err]. To this background we added 1 state from outside. There were 65 ways of adding it, divided into 4 series. Each condition was run independently at 256-bit and 512-bit, for 130 runs in total. In addition, 5 conditions of Series 1C were run up to $\tau = 4{,}000$ at 2 precisions (10 runs).

- Series 1A: the 4 Hurwitz stages $R_1, C_2, H_4, O_8$ × 3 amplitudes.
- Series 1B: $H_4$ with real part only × 25 amplitudes.
- Series 1C: $H_4$ with the imaginary part placed one-sidedly × 13 conditions. $\tau = 0$–$400$ was read at every step, and 5 of these conditions were run up to $\tau = 4{,}000$.
- Series 1D: 5 directions in which the imaginary part is placed × 3 amplitudes.

In the readout, we chose to read the phase of the added state against the background of the same step (center phase $s_m$, Eq. (14)). Read this way, the indeterminacy of the overall phase factor cancels. In the run system, the per-step norm division was abolished, and the cumulative binary exponent $E(\tau)$, the raw scale invariant $\|\mathrm{Tri}(\hat T)\|$, and the number of nonzero components `nz` were saved.

Following the 5 questions on the addition of a single state (Section 1.8), this paper confirmed the following.

1. **It did not break** [Confirmed]
   - The background did not break for added amplitudes $\varepsilon \le 0.72$. $t + R = 1$ held at the order of $10^{-15}$, and the raw scale invariant $\|\mathrm{Tri}(\hat T)\|$, which had been discarded by per-step normalization, was kept at $0.046874984236$ (agreeing with $3/64$ to 6 digits; critical escape radius $R_{\mathrm{crit}} = \|\mathrm{Tri}(\hat T)\|^{-1/2} \approx 8/\sqrt{3}$).
   - Between $\varepsilon = 0.72$ and $0.73$, the background moved discontinuously to another state (the number of dominant components `dom` went $768 \to 256$, $\|\mathrm{Tri}(\hat T)\|$ went $3/64 \to 1/16$ with 6-digit agreement, and $R/t = \sqrt{3}$ agreed to 15 digits). However, under the unlimited exponent, the 48 low edges among the 64 edges did not strictly vanish either, and the number of nonzero components `nz` $= 768$ was maintained.
   - Among the 4 stages, only $R_1$ did not remain at the placed position and was diluted. At $\varepsilon = 0.32$ it conversely broke the background and shrank to `dom` $= 16$, but here too `nz` $= 576$ remained nonzero.
   - For all 3 amplitudes, $H_4$ was fixed at an overlap of $0.707107$ with the placed waveform and a fraction of $0.5$ inside the placed range (Section 3).
2. **It spreads to half of the outer positions** [Confirmed]
   - The added $H_4$ was placed at $\tau = 0$ on 16 of the outer positions $(A, C)$. At step 1 it spread to 1 more $4 \times 4$ block facing it diagonally, giving 32 positions. The 32 positions are exactly half of the 64 positions of $(A, C)$.
   - About half of the energy moved to the new block and was kept thereafter up to $\tau = 400$.
   - The phase read per position against the background at the same position hardly moves after $\tau = 10$ (at most $5 \times 10^{-4}$ degrees in all conditions). It was $43.44^\circ$ at the placed positions with $B = 1$ and $1.14^\circ$ elsewhere (base condition). On the other hand, the slice center phase $\arg s_1$, read as a sum against the uniform background, moves smoothly by at most $10.46^\circ$ over $\tau = 10 \to 400$ (Section 4, Section 6).
   - Whether "hemisphere" is read as half of the positions is an [Interpretation] (Section 4).
3. **In how many dimensions can the center phase be read**
   - The directions in which the trajectory of $s_m$ of the 4 slices (8 real dimensions) spreads separated into 3 groups: in decreasing order, 2 directions, the next 2 directions (fractions $10^{-5}$–$10^{-8}$), and the remaining 4 directions ($10^{-30}$ or less) [Confirmed].
   - Most of the motion lies in 1 plane (a dimension that can be read as a rotation of $S^1$), and in addition there are small components in 2 directions. Together they do not exceed 4 real dimensions.
   - Whether it is $S^1$ or $S^3$ cannot be decided with $N = 64$ and $\tau \le 400$ [Undetermined] (Section 5).
4. **The center phase moves depending on the direction of the imaginary part, and not at constant speed** [Confirmed]
   - The amount by which the phase of slice 1 moved from $\tau = 10$ to $400$ differed by condition, from $0.005^\circ$ (weak amplitude) to $10.46^\circ$ (strong amplitude).
   - The motion is fast at first and slow later. The value approaches a constant value.
   - $\phi_0 = +90^\circ$ and $-90^\circ$ were mirror images with the sign reversed.
   - The direction of motion at even steps reversed in the base condition ($\tau \approx 67$), the strong amplitude ($\tau \approx 15$), $\phi_0 = 60^\circ$ ($\tau \approx 115$), and its mirror image $\phi_0 = -90^\circ$. In every case the reversal occurred only 1 time.
   - The maximum advance per 2 steps (pitch) ranged from $4.5 \times 10^{-5}$ degrees to $1.29$ degrees.
   - When the imaginary part was directed toward a block outside, the positions to which the state spread and the pattern of the per-position phase changed (Section 6).
5. **Is the motion that appears to go as far as the opposite phase and come back a turn-back, or an appearance due to the winding number not being readable** [Confirmed] + [Interpretation]
   - Read against the background, the change of the phase of slice 1 in 1 step is at most $16.6^\circ$ over the 13 conditions, far short of $180^\circ$. Therefore the winding number can be read uniquely.
   - On that basis, the phase of slice 0 ($B = 0$) switches by nearly $180^\circ$ at every step ($\approx 0^\circ$ at even steps, $\approx -178^\circ$ at odd steps). The motion of "going as far as the opposite phase and coming back" is not something that advances slowly and is reflected. It occurs at every step as a switching with a 2-step period.
   - Even when run up to $\tau = 4{,}000$, the slow motion never reached the opposite phase and came back.
   - Regarding the phenomena read in [N2] as "a turn-back at $\tau = 280$ and a $45^\circ$ lock at $\tau = 340$":
     - The turn-back at $\tau = 280$ is a minimum of the ratio of 2 edges of the background. It is not a turn-back of the center phase.
     - The lock at $\tau = 340$ and the jump of $\|\mathrm{Tri}\|$ by a factor of 2 occurred at $\tau \approx 170$ at 256-bit and at $\tau \approx 330$ at 512-bit. It is a precision-determined event. Before and after this event, the center phase agreed between the 2 precisions within $10^{-13}$ degrees (Section 7).

The background itself was also sensitive to small differences in the initial values. In the run that creates the background, the differences among the 3 inner pairs grew from the order of the computational precision ($2^{-256}$, $2^{-512}$) by about a factor of 3 at every step (0.477 digits in common logarithm). Which pair remains changed with the precision ($\{4,5\}$ at 256-bit, $\{2,3\}$ at 512-bit; Section 2.3). Even so, the quantities obtained by reading the added state against the background of the same step agreed at the 2 precisions.

We also examined saved runs with larger $N$. These stack 1 more level of multiplication table outside $N = 64$ and do not make the lattice finer. For $N = 256$, the dominant components shrank to 512, the same as for the background of $N = 64$. For $N = 128$ they remained 4. $N = 512$ takes 12 seconds per 1 step and was run for only 2 steps. With $N = 64$, a resolution at which the system can be regarded as flat over a wide range has not been reached (Section 9).

**With respect to the motivation**: The system did not break when a state was added from outside, and the phase of the added state became a quantity that can be followed at every step and with its winding number, if read against the background of the same step. A way has been opened to read, through a state added from outside, the "motion" that could not be read from the state itself. However, what could be followed in this paper is the motion of the phase, not a trajectory in which the added state moves over the outer positions. To read out spacetime and particles, experiments with larger $N$ and higher resolution (about $N = 512$) are needed (Section 10.6).

---

## Claims panel (Table 0)

| No. | Claim | Type | Evidence (figures, tables) | Falsification condition (Section 11) |
|---|---|---|---|---|
| C1 | The background does not break when $H_4$ with amplitude $\varepsilon \le 0.72$ is added ($t+R=1$, $\|\mathrm{Tri}(\hat T)\| = 0.0468749842$). Between 0.72 and 0.73 it moves discontinuously to another state | Confirmed | Figures 3-2, 3-3, Table 3-2 | The values disagree between the 2 precisions or between $\tau = 40$ and $100$. An intermediate value appears between 0.72 and 0.73 |
| C2 | $H_4$ is fixed at an overlap of $0.707107$ with the placed waveform and a fraction of $0.5$ inside the range, independent of amplitude. $R_1$ is diluted | Confirmed | Figure 3-1, Table 3-1 | The values change with amplitude. They disagree between the 2 precisions |
| C3 | The added $H_4$ spreads in 1 step from 16 outer positions to 32 (half of $(A,C)$), and about half of the energy moves to the new block | Confirmed | Figures 4-3, 4-4, 4-5 | The number of positions changes continuously with the condition. The fraction in the new block moves away from 0.5 |
| C4 | The per-position phase against the background is almost frozen after $\tau = 10$ (width of motion $< 5\times10^{-4}$ degrees) | Confirmed | Figures 4-4, 4-5 | The width grows in long runs |
| C5 | The motion of the center phase read by slices is contained in 4 real directions (2 main, 2 small, the remaining 4 at $10^{-30}$ or less) | Confirmed (the meaning of the dimension is undetermined) | Figure 5-1, Table 5-1 | The fractions of the 5th and later directions grow beyond the floor of the resolution |
| C6 | The center phase does not move at constant speed and approaches a constant value. The amount of motion is determined by the magnitude of the imaginary part, the ratio, and $\phi_0$, and is a mirror image for $\pm 90^\circ$ | Confirmed | Figures 6-1–6-4, Table 6-1 | $\pm 90^\circ$ are not mirror images. It keeps advancing uniformly in long runs |
| C7 | Read against the background, the change of the phase in 1 step is at most $16.6^\circ$, and the winding number can be read uniquely. The "round trip to the opposite phase" is the $\approx 180^\circ$ switching of slice 0 with a 2-step period | Confirmed + interpretation | Figure 7-1, Table 6-1, Table 7-1 | A condition is found in which the change in 1 step approaches $180^\circ$ |
| C8 | The "$45^\circ$ lock at $\tau = 340$ and the factor of 2 in $\|\mathrm{Tri}\|$" of [N2] is a precision-determined event, and the center phase is not affected | Confirmed | Figure 2-3, Figure 9-1, Table 2-3 | The step of the jump does not depend on precision. The center phase disagrees between the 2 precisions before and after the event |
| C9 | The inner orientation of the background $H$ is selected from differences at the order of the computational precision | Confirmed | Figure 2-2 | The same pair remains at the 2 precisions |
| C10 | In the earlier run `h4_asym_imag_v1` ([N2]), the difference of $2^{-61.2}$ at $\tau = 0$ grows by about $\log_2 3$ bits at every step and becomes as large as the components at $\tau \approx 40$. Even so, the pattern of the per-position phase is the same | Confirmed + interpretation | Figure 6-5, Table 6-3 | The growth deviates from a factor of 3 per step. The pattern of the phase changes |

---

## 1. Introduction: motivation and positioning relative to the erratum synthesis [Err]

### 1.1 Motivation of the research, and the connection from the full re-verification with per-step norm normalization abolished

As stated in the "Motivation" at the beginning, the starting point of this research consists of the following 4 pillars.

1. **Structure formation by self-interaction, and the full re-verification with per-step norm normalization abolished**: Previous research has analyzed as far as the fact that complex structure arises merely by letting a highly symmetric set of octonions self-interact through the triangle-loop product. However, in the early experiments based on float64 + per-step norm normalization, there were cases in which computational aliases were mistaken for physical phenomena. We therefore built an unlimited-exponent multiprecision engine (`tri_bigexp_mp_engine`) in which per-step norm normalization was abolished, re-tested all 33 existing papers, published the synthesis paper [Err] correcting the misidentifications, and cancelled (provisionally withdrew) 5 of them.
2. **Clarifying the influence of what per-step norm normalization had lost**: The abolition of the per-step normalization by `Tri(T) / ||Tri(T)||` is not a mere countermeasure against rounding error. The per-step division had been erasing at every step (a) the cumulative binary exponent $E(\tau)$, the raw scale invariant $\|\mathrm{Tri}(\hat T)\|$, and the critical escape radius $R_{\mathrm{crit}}$ [Err, R1], and (b) the tropical eigen-hierarchy ($0:-E:-2E$) of the suppressed sector that sinks below double-precision underflow (smallest subnormal number $2^{-1074}$, smallest normal number $2^{-1022}$) and the maximally entangled state inside it [R1]; in addition, (c) it may have caused the loss of the very basic information related to judging harmonics, the winding number, and the readout of spacetime $(x, y, z, t)$ (rapidity, logarithmic scale, clock) [N1]. As the direct sequel to [Err], this paper runs all experiments on the unified engine without per-step norm normalization and explicitly records how these elements that normalization had lost appear in the observed results.
3. **A change of experimental method to get past the barrier of spacetime and particle readout, and stability beyond expectation**: The largest open problem at present is that no method has been found to read out spacetime $(x, y, z, t)$ and particles from this structure. Because the approach of reading them out from the state itself alone had its limits, we relaxed the constraint for the time being and carried out experiments in which a state is added from outside to a stable background state and its response and motion are tracked broadly (4 series and 65 conditions, 142 runs in total). Since the system is sensitive to initial values, there was a concern that the addition from outside would destroy the system, but the actual behavior was more stable than expected.
4. **The resolution limit of $N = 64$ and the prospect toward $N = 512$**: Because of the limits of the CPU resources currently available, the experiments are restricted to $N = 64$, the resolution is insufficient, and the system is not an approximation that is flat over a wide range. However, since experiments up to about $N = 512$ appear feasible with large-scale CPU resources, we position them as targets of future additional tests.

Below, Sections 1.2–1.7 describe the background facts corresponding to each element of this motivation and how this paper handles them, and Section 1.8 presents the 5 questions that this paper examines.

### 1.2 Research so far: complex structure arises from self-interaction alone

The triangle-loop product (1) is a map of degree 3 that contracts a rank-3 array $T$ with itself 3 times. When the octonion multiplication table $O_8$ is placed on the outer side of $T$, multi-stage structure appeared from self-interaction alone, with neither random numbers nor external forces. This series was published as 33 papers from November 28 to December 3, 2026.

Among these, there are papers judged valid even after the re-verification of [Err].

- Rapid Report 6 [S6], which reported the selection of localization among the 4 Hurwitz stages.
- Rapid Report B [RB], which compared the triangle-loop product with other self-contractions of degree 3.

These show that a highly symmetric set of octonions selects stage-wise structure through self-interaction alone. Series 1A of this paper (addition of the 4 stages) re-checks the "selection among the 4 stages" of [S6] as an experiment in which a state is added from outside. However, it does not take [S6] as a premise (it is measured independently in Section 3).

### 1.3 Misidentification of computational aliases and the withdrawal

The numerical experiments of the 33 papers were carried out in IEEE double precision (float64). At every step, the state was normalized by dividing by the Frobenius norm. A map of degree 3 moves the magnitude by the order of the 3rd power at each iteration. As a result, the following 4 things were amplified by the iteration [Err].

- Rounding error and underflow.
- Errors of square roots and divisions.
- Artificial floor values.
- Leakage of rounding outside the support.

There were places where these were mistaken for physics.

In [Err], we built the multiprecision engine `tri_bigexp_mp_engine`, which holds the exponent as an unlimited integer and replaces the normalization by division with a shift by a power of 2. With it we redid the main experiments at 256-bit and 512-bit and made the following judgments.

- Fully cancelled (withdrawn): 5 papers (Part II, III, V, VI, Rapid Report K).
- Valid: 9 papers.
- Needs revision: 19 papers.

The run system of this paper uses the engine and the background of [Err] as they are.

### 1.4 Open problem: no method has been found to read out spacetime and particles from the structure

Many of the 5 withdrawn papers were papers that tried to read out spacetime $(x, y, z, t)$ (in the audit ledger of [Err], Part III was described as "the epicenter of the $xyzt$ readout"). The method of reading a fixed basis $\{e_1, e_2, e_3\}$ as the external three-dimensional space did not hold, because the phase of the background rotates from step to step (ledger of [Err], judgment on Part II). The structure itself exists, but there is not yet a method to read spacetime and particles from within it. This is the largest open problem at present.

### 1.5 Change of method: add a state from outside and track its motion

The approach of reading from the state itself had its limits. In this research we therefore relaxed that constraint for the time being. We add 1 state from outside (as an external perturbation) to a stable background state. We then track at every step where that state goes and how it moves.

It is an experimental system in which a small closed system is acted on from outside and its response is read.

[Interpretation, working hypothesis of this research] Since the Standard Model reads the internal state space (levels), the trajectory in the middle of a transition between levels cannot be read. Since this system moves deterministically, there is a possibility that the trajectory in between can be read at every step. As the first stage of checking that possibility, this paper records in detail the trajectory of 1 state.

### 1.6 Concern and result: does the addition break a system that is sensitive to initial values

This system is sensitive to initial values. In this paper too, we confirmed the following 2 actual examples.

- In the run that creates the background, the differences among the 3 pairs grow from the order of the computational precision by about a factor of 3 at every step, and which one remains changes with the precision (Section 2.3, Figure 2-2).
- In the earlier run `h4_asym_imag_v1` ([N2]), a difference of only $2^{-61.2}$ in the background at $\tau = 0$ became a difference as large as the components at $\tau \approx 40$ (Section 6.5, Figure 6-5).

For this reason, we were concerned that adding a state from outside would itself break the system.

The result was more stable than expected. The background did not break even when a state of $H_4$ was added with amplitude $\varepsilon \le 0.72$. The added state, while keeping half of the placed shape, spread to half of the outer positions and became stationary (Section 3, Section 4).

### 1.7 Limits of computational resources: $N = 64$

With the current computational resources, full-scale experiments are possible only for $N = 64$.

- The saved runs with $N = 128$ and $256$ stack 1 more level of multiplication table outside $N = 64$. Even for $N = 256$, the dominant components shrank to 512, the same as for the background of $N = 64$. For $N = 128$ they remained 4 (Section 9, Figure 9-2).
- $N = 512$ takes 12 seconds per 1 step in the computing environment of this experiment (10 threads), and was run for only 2 steps.

With $N = 64$ there are only $8 \times 8 \times 8$ outer positions, and the system is not an approximation that can be regarded as flat over a wide range. Up to about $N = 512$, runs appear feasible with a large-scale computer, and we take them as targets of future additional tests (Section 12).

### 1.8 The 5 questions addressed in this paper and its organization

To clarify what happens when 1 state is added from outside to the system with $N = 64$, this paper places the following 5 observation themes as the framework of Sections 3–7, before any interpretation in terms of spacetime $(x, y, z, t)$ or particles.

1. **Stability of the system**: Does the system not break even when 1 state is added from outside to a system in a stable background state (Section 3).
2. **Spatial spreading and the center phase**: When 1 state is added, does it appear as a wave covering a hemisphere, and does the center phase have meaning (Section 4).
3. **Dimension of the center phase**: In how many dimensions can that center phase be read (is it $S^1$ or $S^3$) (Section 5).
4. **Motion due to the imaginary part and the pitch**: When the center phase moves at non-constant speed depending on the direction of the imaginary part, what are the fine structure of the motion and the pitch of the motion per $\tau$ (Section 6).
5. **Reflection, turn-back, and the winding number**: Is the motion that appears to move as far as the opposite phase and then reflect or turn back an actual turn-back, or an appearance due to the winding number not being readable (Section 7).

In addition to these, Section 8 covers the response of the 3 axes of the background (Series 1D), Section 9 the limits of $N = 64$ and the saved runs with large $N$, Section 10 the discussion, the connection with [Err] (the terms discarded by per-step norm normalization), and what was reached with respect to the motivation, and Sections 11–16 summarize falsifiability, open issues, what cannot be said, the relation to cited works, the reproduction procedure, and the list of all runs.

| Section | Question / theme examined | Experiments used | Figures |
|---|---|---|---|
| 3 | Does the system not break even when 1 state is added from outside to a system in a stable state | 1A, 1B, 1C | 3-1–3-3 |
| 4 | When 1 state is added, does it appear as a wave covering a hemisphere, and does the center phase have meaning | 1A, 1C | 2-1, 4-1–4-5 |
| 5 | In how many dimensions can the center phase be read ($S^1$ or $S^3$) | 1C | 5-1, 5-2 |
| 6 | Non-constant-speed motion of the center phase depending on the direction of the imaginary part, and the pitch of the motion per $\tau$ | 1C, earlier run `h4_asym_imag_v1` ([N2]) | 6-1–6-5 |
| 7 | The true nature of the motion that looks like reflection or turn-back at the opposite phase, and the winding number | 1C (including $\tau = 4{,}000$) | 7-1, 7-2 |
| 8 | Response of the background: the direction of the imaginary part and the 3 axes of the background | 1D | 8-1 |
| 9 | The limits of $N = 64$ and extensibility to large $N$ | The maximum amplitude of 1C, runs with different $N$ | 9-1, 9-2 |

### 1.9 Expectations so far (the thought-experiment memos [N1] and [N2])

Before the experiments of this paper, there were the following expectations. The comparison with the results is made in Section 10.4.

1. **A wave covering a hemisphere** ([N1] Section 1.4)
   - A base wave without harmonics ($N = 1$) is localized around the center phase $\theta_0$ as the positive crest of $\cos$. Its extent is $-90^\circ$ to $+90^\circ$, that is, a width $\pi$ covering a hemisphere.
   - It covers a semicircle for $\mathbb{C}$ ($S^1$), a 3-dimensional hemisphere for $\mathbb{H}$ ($S^3$), and a 7-dimensional hemisphere for $\mathbb{O}$ ($S^7$).
2. **Center phase** ([N1] Sections 1.2, 2.2)
   - The phase $\theta_0$ of the base wave becomes the center phase as it is.
   - For $\mathbb{H}$, the data of the center phase are the pair of a scalar angle $\theta_0$ and an imaginary axis $\mathbf{n} \in S^2$.
3. **The winding number cannot be read from 1 number** ([N1] Section 3.1)
   - When $(A, \theta)$ is read from $z = a + ib$, there is a hidden assumption that there is no winding number and that the base wavelength is $m = 1$.
4. **Run with an asymmetric imaginary part** ([N2] Section 2.1, `H4-B`)
   - It does not become an equally spaced back-and-forth motion. It turns back 1 time at $\tau = 280$.
   - At $\tau = 340$ the real part and the imaginary part lock at $1:1$ ($45^\circ$).
   - Thereafter it decelerates as a power of $1/(\tau + \tau_0)$.
5. **Antipodal alias hypothesis** ([N2] Section 2.2)
   - The base wave is accompanied by an image of opposite sign on the side $180^\circ$ opposite. The hypothesis is that it appears to turn back through interaction with its own image.

---

## 2. System and methods

### 2.1 The triangle-loop product and the run system

To a complex rank-3 array $T \in \mathbb{C}^{N \times N \times N}$ we apply $\mathrm{Tri}$ of Eq. (1) at every step. Eq. (1) is a homogeneous expression of degree 3. The product of complex numbers is the holomorphic product without conjugation (engine `bec_mul`, $\mathrm{re} = a_r b_r - a_i b_i$, $\mathrm{im} = a_r b_i + a_i b_r$).

Therefore, for an overall phase $e^{i\alpha}$, the following holds immediately from the definition.
$$\mathrm{Tri}(e^{i\alpha} T) = e^{3i\alpha}\, \mathrm{Tri}(T) \tag{2}$$

Eq. (2) is used in Sections 2.8 and 6.5.

We used the same run system as [Err], without modification.

- **Engine**: `tri_bigexp_mp_engine` (C++20, GMP [E3]. Executable sha256 `550aab2c8f652579…`, source `tri_bigexp_mp_engine.cpp` sha256 `41ed46647c1e2b53…`).
- **Number representation**: each nonzero component is held as a pair $m \cdot 2^e$ of a significand $m$ (GMP `mpf_t`, precision 256 or 512 bits) and an unlimited integer exponent $e$ (`mpz_t`). Underflow due to a fixed-width exponent does not occur. The design of holding the exponent and the significand separately follows the ideas of Arb [E1] and MPFR [E2].
- **Normalization**: no division by the norm is performed at any step. The state is shifted by a power of 2, by the integer $k_{\mathrm{tri}}(\tau)$ determined from the maximum exponent. This preserves the ratios of the values bit for bit.
- **Random numbers**: not used. No artificial floor values are placed either. The same input gives the same output (confirmed by the reproduction test in Section 15).

### 2.2 How the indices are split

The indices $i, j, k \in \{0, \dots, 63\}$ of $N = 64$ are split into outer indices $A, B, C \in \{0, \dots, 7\}$ and inner indices $a, b, c \in \{0, \dots, 7\}$.
$$i = 8A + a,\quad j = 8B + b,\quad k = 8C + c \tag{3}$$

The outer indices are the indices of the octonion multiplication table. In this paper, "position" means the outer $(A, B, C)$. In the figures, $(A, C)$ is laid out vertically and horizontally, and $B$ is shown by the letter in each cell.

The 2nd inner index $b$ is split into 2 paths (channels).

- Background channel: $b \in \{0, 1\}$.
- Channel of the added state: $b \in \{4, 5\}$ (`probe_b` in the measurement script).

### 2.3 How the background $H$ is made, and how it comes about (Figure 2-2)

The background is the state at $\tau = 400$ of the run `runs/n64_control_bigexp_500/I1_prec512` of [Err]. Its initial value is $O_8 \times O_8$ with $1/10000$ added as a seed at the inner $(0, 1, 0)$. From the state file `state_tau_000400.tri2` (sha256 `da60236454e9001c…`) of this run, the background is made by the following procedure.

1. From the dominant components (within 20 bits of the maximum exponent) of the block $(A, B, C) = (0, 0, 0)$, we extract the inner 8-component pattern $M_8(a, b, c)$. With 600-bit `mpmath`, it is normalized to Frobenius norm 1 ($\hat M_8$).
2. The inner orientation that appears here is $a, c \in \{2, 3\}$, $b \in \{0, 1\}$ (`active_ac` $= \{2, 3\}$).
3. The background is made as the tensor product with the outer multiplication table $O_8 \in \{0, \pm 1\}^{8 \times 8 \times 8}$ [E8][E9] (64 nonzero components, $\|O_8\|_F = 8$).
$$H(8A + a, 8B + b, 8C + c) = \tfrac{1}{8}\, O_8(A, B, C)\, \hat M_8(a, b, c) \tag{4}$$
$\|H\|_F = 1$, with 512 nonzero components.

![Figure 2-2: Energies of the 3 inner pairs in the run that made the background (N = 64, O8×O8 + seed (0,1,0) = 1/10000)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig2_2_bg_generation_en.png)

**How to read Figure 2-2, and the results**

The run that makes the background was rerun at both 256 bits and 512 bits, saving the state at every step.

- Comparison with the original run: the trajectory is identical. All 16 of the 16 states saved by the original run are identical (`bg_generation.json`).
- Lower row: the energy fractions $f_k$ of the 3 inner pairs $\{2,3\}$, $\{4,5\}$, $\{6,7\}$.
- Upper row: the order of magnitude of the differences between pairs, $\log_{10}|f_p - f_q|$.

[Confirmed]

- The fractions of the 3 pairs become equal at $1/3$ each at $\tau \approx 36$.
  - Their differences are initially at the order of the precision of that run ($\log_{10} 2^{-256} \approx -77$ at 256 bits, $\approx -154$ at 512 bits).
  - From there the differences grow with a nearly constant slope in the logarithm. At 512 bits, $-122.4$ at $\tau = 100$ and $-27.4$ at $\tau = 300$. That is about 95 digits in 200 steps, about 0.475 digits per 1 step (the difference of the 2 values in `fig2_2_bg_generation.tsv` divided by the number of steps).
  - At 256 bits, $-74.3$ at $\tau = 40$ and $-22.2$ at $\tau = 150$. That is about 52 digits in 110 steps.
- The step at which only 1 pair remains is $\tau \approx 198$–$200$ at 256 bits and $\tau \approx 357$–$360$ at 512 bits.
- The pair that remains is $\{4, 5\}$ at 256 bits and $\{2, 3\}$ at 512 bits.

[Interpretation]

- 0.477 digits per 1 step agrees with $\log_{10} 3$. Since Eq. (1) is of degree 3, this can be read as a certain kind of difference being amplified by a factor of 3 at every step.
- The inner orientation of the background $H$ ($\{2, 3\}$) was not determined by a physical reason. It was selected as the result of differences at the order of the computational precision growing by a factor of 3 at each step. Since the 3 pairs are related symmetrically, whichever remains is considered equivalent as a background. However, this paper has not confirmed that they are equivalent (open issue 6 in Section 12).
- "Type 8: hard-coding of the inner indices $\{4,5\}$ ($\{4,5\}$ at 256 bits, $\{2,3\}$ at 512 bits)" listed in the audit ledger of [Err] is the same fact as this figure.

In this paper the background is made from the 512-bit run, and the channel of the added state is placed at $b \in \{4, 5\}$, orthogonal to it. The 256-bit runs also use the same background (the one made from 512 bits) as the initial value.

### 2.4 The state to be added (Figure 2-1)

The inner pattern of the added state is the inner pattern of the background with only $b$ moved to $\{4, 5\}$.
$$\hat M_{\mathrm{probe}}(a, b, c) = \hat M_8(a, \mathrm{idx}_b, c),\quad a, c \in \{2, 3\},\ b = \texttt{probe\_b}[\mathrm{idx}_b] \in \{4, 5\} \tag{5}$$

The outer pattern is matched to the 4 Hurwitz subalgebras [E8][E9]. For $d \in \{1, 2, 4, 8\}$ ($R_1, C_2, H_4, O_8$), $O_8$ is restricted to $0 \le A, B, C < d$ and given norm 1.
$$P_d(A, B, C) = \frac{O_8(A, B, C)\, \mathbf{1}_{A, B, C < d}}{\sqrt{\sum_{A', B', C' < d} O_8(A', B', C')^2}} \tag{6}$$

The number of nonzero entries is $d^2$. We also use the cut (slice) at $B = m$ inside $H_4$.
$$P_4^{(B = m)}(A, B, C) = \tfrac{1}{2}\, O_8(A, m, C)\, \delta_{B, m}\, \mathbf{1}_{A, C < 4},\quad m \in \{0, 1, 2, 3\} \tag{7}$$

Each slice has 4 nonzero entries and norm 1.

[Theory used] The 4 stages were taken as $R_1, C_2, H_4, O_8$ because of Hurwitz's theorem [E8]. There are only 4 algebras over the real numbers that have a norm-preserving product (normed division algebras), of dimensions 1, 2, 4, and 8. We placed these 4 in order, as the closed subalgebras contained in the multiplication table of $O_8$ [E9].

![Figure 2-1: Where the added state and the background are located among the outer positions (A, B, C) at τ = 0 (512 bits)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig2_1_initial_layout_en.png)

**How to read Figure 2-1**

- Upper row: the length of the added state. It is the square root of the sum of squares over $B$ at that $(A, C)$.
- Lower row: the length of the background.
- Columns: the 4 stages of Series 1A ($\varepsilon = 0.16$) and the base condition of Series 1C.

[Confirmed] The number of positions occupied by the added state at $\tau = 0$ is as follows (`init_layout.json`).

| State | Number of positions |
|---|---|
| $R_1$ | 1 |
| $C_2$ | 4 |
| $H_4$ | 16 |
| $O_8$ | 64 |
| 1C base | 16 |

In the base condition of 1C, only the 4 positions with $B = 1$ are longer than the others. This is because the imaginary part is added there. The background is uniformly present at the 64 positions.

### 2.5 Initial values of the 4 series

The initial-value files (`.tri2`) and the argument `--seed-imag` that gives the imaginary part were computed with 600-bit `mpmath`. The values were written out as 170-digit base-10 numbers. All initial values are determined only by finite rational amplitudes and the exact patterns above. No random numbers are used.

- **Series 1A** (4 stages × 3 amplitudes × 2 precisions, $\tau = 200$)
$$T^{(1A)}_{d, \varepsilon}(0) = H + \varepsilon\, \big(P_d \otimes \hat M_{\mathrm{probe}}\big),\quad d \in \{1, 2, 4, 8\},\ \varepsilon \in \{\tfrac{8}{100}, \tfrac{16}{100}, \tfrac{32}{100}\} \tag{8}$$
- **Series 1B** (real-part-only $H_4$ × 25 amplitudes × 2 precisions, $\tau = 100$)
$$T^{(1B)}_{\varepsilon}(0) = H + \varepsilon\, \big(P_4 \otimes \hat M_{\mathrm{probe}}\big) \tag{9}$$
  - 23 points of the amplitude $\varepsilon$: 0.00, 0.05, 0.10, 0.16, 0.22, 0.27, 0.35, 0.50, 0.70, 0.72, 0.74, 0.76, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88, 0.90, 1.00, 1.20, 1.50, 2.00.
  - 2 points added by the measurement script, which automatically subdivides the interval where the values jump: 0.03, 0.73.
  - 25 points in total.
- **Series 1C** ($H_4$ with the imaginary part placed on one side × 13 conditions × 2 precisions. At 512 bits, every step for $\tau = 0$–$400$; checked against 256 bits. 5 conditions up to $\tau = 4{,}000$)
$$T^{(1C)}_{\varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}, \phi_0}(0) = H + \varepsilon_{\mathrm{re}}\, \big(P_4 \otimes \hat M_{\mathrm{probe}}\big) + \varepsilon_{\mathrm{im}}\, e^{i\phi_0}\, \big(P_4^{(B = 1)} \otimes \hat M_{\mathrm{probe}}\big) \tag{10}$$
- **Series 1D** (5 directions of the imaginary part × 3 amplitudes × 2 precisions, $\tau = 200$)
$$T^{(1D)}_{\varepsilon_{\mathrm{re}}, a_{\mathrm{im}}, \boldsymbol v}(0) = H + \varepsilon_{\mathrm{re}}\, \big(P_4 \otimes \hat M_{\mathrm{probe}}\big) + i\, a_{\mathrm{im}} \sum_{m=1}^{3} v_m\, \big(P_4^{(B = m)} \otimes \hat M_{\mathrm{probe}}\big) \tag{11}$$
  - Amplitude pairs $(\varepsilon_{\mathrm{re}}, a_{\mathrm{im}})$: $(0.08, 0.04)$ (weak), $(0.16, 0.08)$ (base), $(0.32, 0.16)$ (strong).
  - Unit directions $\boldsymbol v$: $(1,0,0)$, $(0,1,0)$, $\tfrac{1}{\sqrt 2}(1,1,0)$, $\tfrac15(3,4,0)$, $\tfrac{1}{\sqrt 3}(1,1,1)$.

The 13 conditions of Series 1C are as follows. A condition is denoted by $(\varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}, \phi_0)$.

| Group | Condition name | $(\varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}, \phi_0)$ | Aim |
|---|---|---|---|
| Amplitude | `amp_weak_2to1_p90` | $(0.08, 0.04, 90^\circ)$ | Halve the whole while keeping the ratio 2:1 |
| Amplitude | `amp_base_2to1_p90` (base) | $(0.16, 0.08, 90^\circ)$ | Base |
| Amplitude | `amp_strong_2to1_p90` | $(0.32, 0.16, 90^\circ)$ | Multiply the whole by 2 while keeping the ratio 2:1 |
| Ratio | `ratio_4to1_p90` | $(0.16, 0.04, 90^\circ)$ | Halve the imaginary part |
| Ratio | `ratio_1to1_p90` | $(0.16, 0.16, 90^\circ)$ | Multiply the imaginary part by 2 |
| Maximum amplitude | `strong_phase_ref` | $(1.00, 0.20, 90^\circ)$ | The strong-coupling side (Section 9) |
| $\phi_0$ | `phi_0deg` | $(0.16, 0.08, 0^\circ)$ | No imaginary part (real control) |
| $\phi_0$ | `phi_30deg` | $(0.16, 0.08, 30^\circ)$ | |
| $\phi_0$ | `phi_45deg` | $(0.16, 0.08, 45^\circ)$ | |
| $\phi_0$ | `phi_60deg` | $(0.16, 0.08, 60^\circ)$ | |
| $\phi_0$ | `phi_120deg` | $(0.16, 0.08, 120^\circ)$ | |
| $\phi_0$ | `phi_180deg` | $(0.16, 0.08, 180^\circ)$ | Control in which the coefficient of slice 1 becomes 0 |
| $\phi_0$ | `phi_m90deg` | $(0.16, 0.08, -90^\circ)$ | Mirror-image control of $+90^\circ$ |

The 5 conditions run up to $\tau = 4{,}000$ are `amp_weak`, `amp_base`, `amp_strong`, `ratio_1to1`, and `phi_60deg`.

### 2.6 Definition of the readouts

A readout reads the state afterwards, once it has been run. Nothing at all is done to the run itself. The state is rescaled to Frobenius norm 1 before it is read (declared in Section 2.7).

**(a) Decomposition of the background $(t, R, Q)$** (Series 1B, 1D)

The unit state $\hat T$ is split into 3 parts.

- The length $t$ of the part of the background channel that lies along the uniform $O_8$ pattern.
- The length $R$ of the rest of the background channel (the deformed part of the background).
- The length $Q$ of the channel of the added state.

$t^2 + R^2 + Q^2 = 1$ holds. $t$ is a variable name in the measurement script; it is not time.

In addition, the following were recorded.

- $\|\mathrm{Tri}(\hat T)\|$ (`norm_Tri_T`).
- The numbers of high edges and low edges in amplitude among the 64 edges of the background (`bg_64edge_n_high`, `n_low`).
- The values of the 3 axes $d_{Bm} = 1 - \mathrm{diag}_{Bm}$ (the edges $B_m = (0, m, m)$).

**(b) How the waveform remains** (Series 1A)

- `init_ov`: the overlap between the 1st singular vector of the added channel and that at $\tau = 0$.
- `in_sub`: the fraction of the energy that lies inside the placed $d \times d \times d$ range.
- `E_pr`: the fraction of the energy in the added channel.
- `dom`: the number of dominant components (the number of nonzero components within 20 bits of the binary exponent `emax` of the largest component, that is, at $2^{-20}$ times it or more).

**(c) Per-position readout** (the 13 conditions of Series 1C, 512 bits, every step)

For each outer position $(A, B, C)$ ($8 \times 8 \times 8$), the following 10 items were recorded.

- The energy of the added channel, `pr_e`.
- The energy of the background channel, `bg_e`.
- The complex numbers $z_{\mathrm{pr}}, z^J_{\mathrm{pr}}, z_{\mathrm{bg}}, z^J_{\mathrm{bg}}$ obtained by projecting both channels onto the inner pattern $W = \hat M_8$ and onto $W_J$, the same pattern rotated in the inner index $a$ by $J = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$.

The quantities read against the background at the same position are defined as follows.
$$s(A,B,C) = z_{\mathrm{pr}}\, \overline{z_{\mathrm{bg}}} + z^J_{\mathrm{pr}}\, \overline{z^J_{\mathrm{bg}}},\qquad \mathrm{amp}(A,B,C) = \sqrt{|z_{\mathrm{pr}}|^2 + |z^J_{\mathrm{pr}}|^2} \tag{12}$$

The per-position phase is $\arg s$.

**(d) Slice lengths and the center phase** (Series 1C, every step)

The projection onto slice $m$ (Eq. (7)) is taken with 2 references: a fixed reference, giving $q_m$, and a reference with the inner part rotated by $J$, giving $q^J_m$. Let $g$ and $g_J$ be the same 2 projections of the uniform background $O_8 \otimes \hat M_8$.
$$\mathrm{amp}_m = \sqrt{|q_m|^2 + |q^J_m|^2} \tag{13}$$
$$s_m = q_m\, \overline{g} + q^J_m\, \overline{g_J},\qquad \text{center phase} = \arg s_m \tag{14}$$

Steps with $s_m = 0$ are treated as having no value. At $\phi_0 = 180^\circ$, $s_1 = 0$.

**Why 2 references are used, and why we read against the background**

In the initial readout scheme (the readout with a single fixed reference), the length and the phase were read only from the projection $q_m$ onto 1 fixed reference. However, on examining the saved states, the inner $2 \times 2$ block had the form $\alpha I + \beta J$. Moreover, that inner angle changed from step to step even in the background (Section 2.3). When read with 1 fixed reference, the length and the sign are dragged by this angle (Figure 4-1, left).

With 2 references, a length that does not depend on the inner angle can be read (Eq. (13), Figure 4-1, right). Taking the product with the background of the same step gives the phase relative to the background (Eq. (14)).

[Confirmed, from the definition] Eq. (14) does not change when the whole state is multiplied by a phase $e^{i\alpha}$ ($q_m, q^J_m, g, g_J$ are all multiplied by $e^{i\alpha}$, and this cancels in the products with the conjugates). The same holds for Eq. (12). As seen in Eq. (2), the overall phase is multiplied by 3 at every step, so this property matters in Sections 2.8 and 6.5.

![Figure 4-1: 2 ways of reading the slice lengths (base condition (0.16, 0.08, 90°), 512 bits)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig4_1_readout_method_en.png)

**How to read Figure 4-1, and the results**

- Left column: the length of the added state read with 1 fixed reference (vertical axis), plotted against the length of the background $|g|$ read with the same reference (horizontal axis). 1 point is 1 step.
- Right column: the length $\mathrm{amp}_m$ read with 2 references, plotted against $\tau$.

[Confirmed]

- In the left column, the points lie almost on 1 straight line. The length read with the fixed reference is determined by where the inner angle of the background points at that step, rather than by a property of the added state.
- $\mathrm{amp}_m$ in the right column is smooth and takes different values at even steps and odd steps.
  - Even steps: $\mathrm{amp}_1$ goes from 0.0570 ($\tau = 10$) to 0.0559 ($\tau = 400$).
  - Odd steps: $\mathrm{amp}_1$ goes from 0.0592 to 0.0600.
  - Slices 0, 2, 3 are equal to one another, at about 0.040 (`fig4_1_readout_method.tsv`).

![Figure 4-2: Comparison of the phase readout at τ = 0 with the formula for the initial value (Series 1C)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig4_2_readout_check_tau0_en.png)

**Figure 4-2: Check of the readout**

From Eq. (10), the coefficient of slice 1 at $\tau = 0$ is $\varepsilon_{\mathrm{re}}/2 + \varepsilon_{\mathrm{im}}\, e^{i\phi_0}$. $\varepsilon_{\mathrm{re}}$ is divided equally among the 4 slices of $H_4$, and $\varepsilon_{\mathrm{im}}$ is added to slice 1 only.

[Confirmed] The difference between the argument of this expression and the readout $\arg s_1$ ($\tau = 0$) was $7 \times 10^{-15}$ degrees or less in all 12 conditions. For example, the base condition is $0.08 + 0.08i$, giving $45^\circ$; `ratio_1to1` gives $63.43^\circ$; `phi_m90deg` gives $-45^\circ$. For $\phi_0 = 180^\circ$ the coefficient is 0 and there is no value.

The center phase of Eq. (14) correctly reads the phase of the initial value that was placed.

### 2.7 Declaration of divisions, normalizations, and transformations, and the relation to the abolition of per-step norm normalization

Division or normalization is performed at the following places. **None of them enters the run system at all**; they are only on the side that reads the saved states and in the figures.

1. Before a readout, the state is rescaled to Frobenius norm 1 (`load_complex_or_real_array`). The center phase (14) does not depend on the overall magnitude, so it is not affected by this normalization. The lengths (12), (13) are the values after normalization. The magnitude before normalization is kept at every step in the engine's `trajectory.tsv` (cumulative binary exponent `E_bitlen`, `norm_log2`, $k_{\mathrm{tri}}$).
2. $f_k$ in Figure 2-2: energy of a pair ÷ total.
3. "Fraction at positions that were empty" in Figure 4-5: energy at those positions ÷ total energy of the added state.
4. Figure 5-1: squared singular value ÷ their sum.
5. `bg_011_over_022` in Figure 7-2: a ratio divided by the measurement script.
6. `R_over_t` in Series 1B: a ratio divided by the measurement script.
7. Figure 9-2: run time ÷ number of steps.
8. Numbers written in the text as "per 1 step", "about 1/2", and the like are differences or ratios of values in the saved data, written on the spot. Each time, we state which values they were obtained from.

**Separating the abolition of normalization in the run from normalization in the readout (connection from [Err])**

In the earlier double-precision experiments, Frobenius-norm division was put into the per-step run itself, so that 2 things were erased in the course of the run: (i) the cumulative binary exponent $E(\tau)$ carried by the raw degree-3 homogeneous scale $T_\tau^{\mathrm{raw}} = 2^{E(\tau)} M_\tau$, together with the local contraction rate $\sigma(\tau) = \log_2 \|\mathrm{Tri}(\hat T_{\tau-1})\|$, and (ii) the nonzero components of the suppressed sector that decay far away from the main flow under critical collapse or strong coupling (components truncated to 0.0 in float64) [Err].

In the run system of this paper, per-step norm normalization is abolished, so these 2 are retained as they are. In fact, in `trajectory.tsv` of the base condition `amp_base_2to1_p90`, the bit length `E_bitlen` of the cumulative binary exponent $E(\tau)$ is **0, 17, 160, 319, 636 bits** at $\tau = 0, 10, 100, 200, 400$ respectively (in exact agreement between 256 bits and 512 bits), and reaches **6,341 bits** at $\tau = 4{,}000$ (the scale $|E(\tau)| \sim 3^\tau$). Also, as shown in Section 3, for `R1_eps0.32` of Series 1A (`nz = 576` against `dom = 16`) and for $\varepsilon \ge 0.73$ of Series 1B (`nz = 768` against `dom = 256`), the non-dominant components that look like 0 under double-precision normalization on the readout side remain nonzero in the run state, with not even 1 component vanishing. By removing normalization from the run to keep the raw state exact, and applying explicit normalization (readout of ratios) only at the readout stage, the phenomena on the raw-scale side (the jump of $\|\mathrm{Tri}(\hat T)\|$, the precision-dependent jump by a factor of 2, the persistence of the non-dominant sector) can be separated, without confusion, from the phenomena on the ratio and phase side (the relaxation of the center phase, the spreading to half of the positions).

### 2.8 Valid range of the precision: comparison of 256 bits and 512 bits (Figure 2-3)

[Basis for the method] The same initial value is run independently at 2 precisions. Only the range in which the results agree is trusted as a computational result. This follows the method of Clean Numerical Simulation [E4], which checks the reliability of numerical solutions of chaotic systems, and the idea of verifying dynamical systems by high-precision computation [E5]. The basics of float64 errors follow [E6].

![Figure 2-3: Comparison of 256 bits and 512 bits (Series 1C, 13 conditions. Conditions are (ε_re, ε_im, φ0))](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig2_3_precision_range_en.png)

**How to read Figure 2-3, and the results**

The upper row shows the per-step values of the effective norm (`eff_tri_norm`, the quantity corresponding to $\|\mathrm{Tri}(\hat T)\|$). Left is 256 bits, right is 512 bits.

[Confirmed] The effective norm jumps discontinuously at a certain step. The step of the jump differs with the precision (`fig2_3_precision_range.tsv`).

| Condition | Step of the jump at 256 bits | Step of the jump at 512 bits | Before → after the jump |
|---|---|---|---|
| Base $(0.16, 0.08, 90^\circ)$ | $\tau = 168$–$173$ | $\tau = 327$–$332$ | $0.04656 \to 0.09313$ (factor of 2) |
| Maximum amplitude $(1.00, 0.20, 90^\circ)$ | $\tau = 161$–$168$ | $\tau = 323$–$330$ | $0.12020 \to 0.48081$ (factor of 4) |
| $\phi_0 = 0^\circ$, $180^\circ$ | No jump | No jump | Stays at $0.04686$, $0.04687$ |

*Table 2-3: Precision-determined events*

- The difference between the jump steps at the 2 precisions is about 160 steps. The difference in precision is 256 bits. If $\log_2 3 \approx 1.585$ bits are lost per 1 step, this gives $256 / \log_2 3 \approx 161.5$ steps (an estimate made by division). This is the same rate at which the differences among the 3 pairs grew by a factor of 3 per step in Figure 2-2.
- After the jump, the energy fraction of the imaginary part, `pr_im_frac`, is fixed at $0.5$. The difference from $0.5$ was $10^{-79}$ at 256 bits and $10^{-154}$ at 512 bits (`hp_lock_*` in `summary.json`).
- For $\phi_0 = 0^\circ$, where no imaginary part is put in, and for $\phi_0 = 180^\circ$, where the coefficient of slice 1 is 0, this event did not occur.

The lower row shows the differences between the 2 precisions in the length $\mathrm{amp}_1$ of slice 1 and in the center phase $\arg s_1$ ($\tau = 200$ and $400$).

[Confirmed]

- In the 12 conditions other than the maximum-amplitude condition, the difference was $2.4 \times 10^{-16}$ or less for $\mathrm{amp}_1$ and $1.2 \times 10^{-13}$ degrees or less for $\arg s_1$.
- $\tau = 200$ is after the event at 256 bits and before the event at 512 bits. They agree nevertheless.

That is, the jump of the effective norm by a factor of 2 and the $45^\circ$ lock do not affect the center phase or the length.

- Only for the maximum-amplitude condition `strong_phase_ref` did $\mathrm{amp}_1$ disagree by 0.248 and the phase by $2.68^\circ$ at $\tau = 200$. The readout of this condition depends on the precision (treated separately in Section 9).

[Interpretation] We consider the content of the precision-determined event from Eq. (2) and Eq. (14).

- A small difference in the overall phase is multiplied by 3 at every step, by Eq. (2).
- A difference at the order of the precision becomes as large as the components in about $\mathrm{prec}/\log_2 3$ steps.
- The center phase does not depend on the overall phase (Section 2.6 (d)).

These 3 points are not in contradiction with the fact that "the center phase agrees between the 2 precisions, while the effective norm and the fraction of the imaginary part change at a step determined by the precision". However, the mechanism itself by which the effective norm becomes 2 times (4 times) as large cannot be explained by the overall phase alone, because multiplying by an overall phase does not change the norm. What grows from the order of the precision is not necessarily the overall phase alone. Its content is [Undetermined] and is listed as open issue 4 in Section 12.

In this paper, values after this event are not used as precision-independent results. The exceptions are the center phase and the length, whose agreement between the 2 precisions was confirmed (lower row).

### 2.9 Order of the experiments, and why each was done

| Order | Experiment | Why it was done | What was examined |
|---|---|---|---|
| 0 | Rerun of the background (Figure 2-2) | To confirm at every step the point made in the [Err] ledger (type 8) that the inner orientation of the background $H$ differs with the precision | Fractions of the 3 inner pairs and the order of magnitude of their differences |
| 1 | Series 1A | To compare, over the 4 Hurwitz stages, whether a state added from outside remains without breaking, and which shapes remain | Overlap, fraction inside the range, fraction of energy, number of components |
| 2 | Series 1B | To examine, with the real-part-only $H_4$, how strongly a state can be added without the background breaking | $t, R, Q$, $\|\mathrm{Tri}(\hat T)\|$, high and low of the 64 edges |
| 3 | Series 1C | To examine at every step how the center phase moves when the imaginary part is placed on one side. The amplitude, the ratio, and $\phi_0$ were changed 1 at a time | Per-position readout, slice lengths and center phase, ratio of 2 edges of the background |
| 4 | Long runs of Series 1C | To see whether a motion that "goes as far as the opposite phase and returns" occurs over many steps | Center phase and length up to $\tau = 4{,}000$ |
| 5 | Series 1D | To see how the direction in which the imaginary part is put in appears on the 3 axes of the background | $R$, $d_{B1}, d_{B2}, d_{B3}$ |
| 6 | Re-reading of the earlier run `h4_asym_imag_v1` ([N2]) (Figure 6-5) | To see whether the motion changes with the direction of the imaginary part (inside or outside the placed block). No new run was made; the saved states were read | Per-position length and phase, difference in state from the base condition of Paper 1 |
| 7 | Saved runs with larger $N$ (Figure 9-2) | To show the limit of $N = 64$ and the prospect for $N = 512$ | Number of components, number of dominant components, time per 1 step |

The run system (engine, background, way of making the initial values, experimental conditions) is identical in all of the above.

The measurement script only had records of readouts added to it, from rev 2 to rev 5.

- rev 3: the 2nd reference for the center phase.
- rev 4: the per-position readout.
- rev 5: the per-position readout extended to the 13 conditions and saved as compressed npz.

No version changed the computation of the values. The output of rev 5 agreed with the output of rev 2 in all items (Section 15.3).

---

## 3. Verification of stability: does the system break when 1 state is added from outside?

**Question to be verified**: Does the system break when 1 state is added from outside to a system in a stable background state?

### 3.1 Question and why we examined it

As written in Section 1.6, this system is sensitive to initial values. Adding a state from outside to the stable background $H$ might by itself break the system. We therefore examined the following 3 points.

1. Whether the added state remains in the placed shape (Series 1A).
2. Up to what strength the state can be added without the background breaking (Series 1B).
3. Whether the system breaks when an imaginary part is included (Series 1C).

### 3.2 Experiment and conditions

- **Series 1A**
  - The 4 stages $R_1, C_2, H_4, O_8$ were placed with amplitudes $\varepsilon = 0.08, 0.16, 0.32$ (Eq. (8)).
  - They were run up to $\tau = 200$ at 256-bit and 512-bit.
  - The states at $\tau = 0, 10, 40, 200$ were read. 24 runs in total.
- **Series 1B**
  - $H_4$ with a real part only was placed with 25 amplitudes (Eq. (9)).
  - They were run up to $\tau = 100$ at 2 precisions, and $\tau = 40$ and $100$ were read. 50 runs in total.
- **Series 1C**
  - The 13 conditions (Eq. (10)) were run at 512-bit with every step recorded, and checked at 256-bit.
  - In this section, only the energy fraction on the added side and the number of positions are used.

### 3.3 Result: the way of remaining differs among the 4 stages (Series 1A)

![Figure 3-1: Course after placing the states of the 4 stages (Series 1A, 3 amplitudes, 2 precisions)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig3_1_stages_survival_en.png)

**How to read Figure 3-1**

- Rows: the overlap with the placed waveform `init_ov`, the fraction lying inside the placed range `in_sub`, the energy fraction on the added side `E_pr`, and the number of dominant components `dom`.
- Horizontal axis: the 4 recorded steps, arranged at equal intervals (not a time scale).
- Filled circles are 512-bit, open squares are 256-bit.

| Stage | $\varepsilon$ | `init_ov` | `in_sub` | `E_pr` ($\tau = 0 \to 200$) | `dom` ($\tau = 0 \to 200$) |
|---|---|---|---|---|---|
| $R_1$ | 0.08 | 0.369283 | 0.136370 | → 0.000681 | 520 → 576 |
| $R_1$ | 0.16 | 0.381620 | 0.145634 | 0.024961 → 0.001513 | 520 → 576 |
| $R_1$ | 0.32 | 1 | 1 | → 0.957909 | 520 → 16 |
| $C_2$ | 0.08 | 0.501915 | 0.251918 | → 0.001588 | 544 → 640 |
| $C_2$ | 0.16 | 0.507594 | 0.257652 | 0.024961 → 0.006214 | 544 → 640 |
| $C_2$ | 0.32 | 0.529399 | 0.280263 | → 0.022902 | 544 → 640 |
| $H_4$ | 0.08 | 0.707107 | 0.500000 | → 0.003204 | 640 → 768 |
| $H_4$ | 0.16 | 0.707107 | 0.500000 | 0.024961 → 0.012850 | 640 → 768 |
| $H_4$ | 0.32 | 0.707107 | 0.500000 | → 0.051330 | 640 → 768 |
| $O_8$ | 0.08 | 1 | 1 | 0.006359 → 0.006359 | 1024 → 1024 |
| $O_8$ | 0.16 | 1 | 1 | 0.024961 → 0.024961 | 1024 → 1024 |
| $O_8$ | 0.32 | 1 | 1 | 0.092888 → 0.092888 | 1024 → 1024 |

*Table 3-1: Values of Series 1A at $\tau = 200$ (512-bit; `fig3_1_stages_survival.tsv`). The value of `E_pr` at $\tau = 0$ is shown only for $\varepsilon = 0.16$ and for $O_8$. In all 12 conditions, the difference in `init_ov` between 256-bit and 512-bit is 0 (`tau200_init_ov_diff_256v512` in `summary.json`).*

[Confirmed]

1. **$H_4$**
   - For all 3 amplitudes, the values were fixed at `init_ov` $= 0.707107$ and `in_sub` $= 0.500000$.
   - Already at $\tau = 10$, `init_ov` $= 0.70711$ and `in_sub` $= 0.50001$, and from $\tau = 40$ onward they do not move within 6 digits.
   - Even when the amplitude is made 4 times larger, these 2 values do not change.
2. **$C_2$**
   - `in_sub` stopped at about 0.25, and `init_ov` stopped at about 0.50.
   - The values at which they stop depended slightly on the amplitude (0.2519, 0.2577, 0.2803).
3. **$O_8$**
   - It stayed in the placed shape without change (`init_ov` $=$ `in_sub` $= 1$, and `E_pr` is also unchanged).
   - Since the type of $O_8$ is the same as the outer type of the background, it moves together with the background in the same shape.
4. **$R_1$**
   - For $\varepsilon = 0.08$ and $0.16$, `in_sub` fell to around 0.14. `E_pr` became 1/10 or less of its value at $\tau = 0$ (0.0250 → 0.0015). The state did not remain at the placed position and was diluted.
   - For $\varepsilon = 0.32$, on the contrary, `E_pr` became 0.958 and `dom` became 16. The background broke, and the added state occupied most of the system. However, the number of nonzero components `nz` under the unlimited exponent is maintained at **576** throughout $\tau = 10, 40, 200$ (`summary.json`), and the remaining 560 components survive as non-dominant components. The binary exponent of the smallest component reaches about $-1.8 \times 10^{12}$ at $\tau = 40$ and about $-2.6 \times 10^{60}$ at $\tau = 200$ (`trajectory.tsv`); these components stay nonzero at a magnitude that cannot be represented in double precision (smallest subnormal number $2^{-1074}$).

[Interpretation]

- The increase of `dom` ($\tau = 0 \to 200$), after subtracting the 512 components of the background, is as follows.

  | Stage | Components on the added side ($\tau = 0 \to 200$) |
  |---|---|
  | $R_1$ | 8 → 64 |
  | $C_2$ | 32 → 128 |
  | $H_4$ | 128 → 256 |
  | $O_8$ | stays at 512 |

  Since the inner type has 8 components ($a, c \in \{2,3\}$, $b \in \{4,5\}$), converted to the number of positions this gives 1 → 8 for $R_1$, 4 → 16 for $C_2$, 16 → 32 for $H_4$, and 64 unchanged for $O_8$. This is, however, an estimate that assumes the number of background components stays at 512.
- The values of `in_sub` (about 0.14 for $R_1$, about 0.25 for $C_2$, 0.5 for $H_4$, 1 for $O_8$) are close to 1/8, 1/4, 1/2, 1, the ratios of the numbers of positions (number placed ÷ number after spreading). This can be read as the added state having divided almost evenly among the positions over which it spread.
- Among the 4 stages, those that keep half or more of the placed shape are $H_4$ and $O_8$. Of these, only $H_4$ has a shape different from the background.

### 3.4 Result: up to what strength can the state be added without the background breaking (Series 1B)

![Figure 3-2: State of H4 placed with a real part only, 25 amplitudes (Series 1B, τ = 100, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig3_2_real_amplitude_sweep_en.png)

![Figure 3-3: Checks of Series 1B (25 values)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig3_3_sweep_checks_en.png)

**How to read Figures 3-2 and 3-3**

- Figure 3-2, upper row: the whole range.
- Figure 3-2, lower row: enlargement around $\varepsilon = 0.72$ and $0.73$.
- Red band: the interval between the 2 points where $\|\mathrm{Tri}\|$ jumps the most. It was chosen automatically from the values.
- Figure 3-3: from the left, $t + R - 1$, the difference in $\|\mathrm{Tri}\|$ between the 2 precisions, and the difference in $\|\mathrm{Tri}\|$ between $\tau = 40$ and $100$.

| $\varepsilon$ | $t$ | $R$ | $Q$ | $t + R - 1$ | $\|\mathrm{Tri}(\hat T)\|$ | Number of dominant components | 64 edges (high / low) |
|---|---|---|---|---|---|---|---|
| 0.00 | 1.000000 | $8.9 \times 10^{-16}$ | 0 | $4.4 \times 10^{-16}$ | 0.046874984236 | 512 | 64 / 0 |
| 0.03 | 0.999775 | 0.000225 | 0.021215 | $8.9 \times 10^{-16}$ | 0.046874984236 | 768 | 32 / 32 |
| 0.16 | 0.993533 | 0.006467 | 0.113356 | $-2.2 \times 10^{-16}$ | 0.046874984236 | 768 | 32 / 32 |
| 0.50 | 0.935592 | 0.064408 | 0.347160 | $2.2 \times 10^{-16}$ | 0.046874984236 | 768 | 32 / 32 |
| 0.70 | 0.879240 | 0.120760 | 0.460819 | $1.3 \times 10^{-15}$ | 0.046874984236 | 768 | 32 / 32 |
| 0.72 | 0.873101 | 0.126899 | 0.470736 | $-1.0 \times 10^{-15}$ | 0.046874984236 | 768 | 32 / 32 |
| **0.73** | **0.370009** | **0.640874** | **0.672588** | **$+1.09 \times 10^{-2}$** | **0.062499978982** | **256** | **16 / 48** |
| 0.74 | 0.366904 | 0.635496 | 0.679358 | $+2.4 \times 10^{-3}$ | 0.062499978982 | 256 | 16 / 48 |
| 0.80 | 0.348079 | 0.602891 | 0.717888 | $-4.9 \times 10^{-2}$ | 0.062499978982 | 256 | 16 / 48 |
| 0.90 | 0.316825 | 0.548757 | 0.773620 | $-1.3 \times 10^{-1}$ | 0.062499978982 | 256 | 16 / 48 |
| 1.00 | 0.287428 | 0.497840 | 0.818255 | $-2.1 \times 10^{-1}$ | 0.062499978982 | 256 | 16 / 48 |
| 1.50 | 0.185834 | 0.321874 | 0.928366 | $-4.9 \times 10^{-1}$ | 0.062499978982 | 256 | 16 / 48 |
| 2.00 | 0.134570 | 0.233083 | 0.963101 | $-6.3 \times 10^{-1}$ | 0.062499978982 | 256 | 16 / 48 |

*Table 3-2: Values of Series 1B at $\tau = 100$ (512-bit; 13 of the 25 points are shown. All points are in `fig3_2_real_amplitude_sweep.tsv` and `fig3_3_sweep_checks.tsv`. The high/low counts of the 64 edges are from $\tau = 40$ in `summary.json`).*

[Confirmed]

1. **Agreement of the 2 precisions**
   - At all 25 points, the difference in $\|\mathrm{Tri}(\hat T)\|$ between the 2 precisions was 0 (`d256_norm_Tri_tau100`).
   - The difference between $\tau = 40$ and $\tau = 100$ is $2.1 \times 10^{-17}$–$2.9 \times 10^{-16}$, so the state is stationary by $\tau = 40$.
2. **The rise from $\varepsilon = 0.00$ to $\varepsilon = 0.03$, and the side $\varepsilon \le 0.72$**
   - At $\varepsilon = 0.00$ (background only), the number of dominant components is `dom` $= 512$, and the 64 background edges are all uniform, `64 / 0`. As soon as $\varepsilon = 0.03$ is added, `dom` $= 768$ (background 512 + added 256), the 64 background edges split into 32 high edges and 32 low edges (`32 / 32`), and this structure is kept up to $\varepsilon = 0.72$.
   - $t + R - 1$ satisfied $|\cdot| \le 1.3 \times 10^{-15}$. Together with $t^2 + R^2 + Q^2 = 1$, this is the same as $2Rt = Q^2$ (`two_R_t_minus_Q2` is $\le 8 \times 10^{-16}$).
   - $\|\mathrm{Tri}(\hat T)\| = 0.046874984236$ does not depend on the amplitude and is stationary at a value close to $3/64 = 0.046875$ to 6 digits (relative difference about $3.4 \times 10^{-7}$; whether it is an exact rational value is unverified). This is the raw-scale contraction rate that the conventional per-step normalization discarded, and the corresponding critical escape radius $R_{\mathrm{crit}} = \|\mathrm{Tri}(\hat T)\|^{-1/2}$ is kept constant at the measured value $4.61880293$ ($8/\sqrt{3} = 4.61880215\dots$).
3. **The side $\varepsilon \ge 0.73$**
   - $t + R = 1$ broke down.
   - The value jumped to $\|\mathrm{Tri}(\hat T)\| = 0.062499978982$ (stationary at a value close to $1/16 = 0.0625$ to 6 digits, relative difference about $3.4 \times 10^{-7}$; whether it is an exact rational value is unverified). The corresponding critical escape radius shrinks discontinuously to $R_{\mathrm{crit}} = 4.00000067$ (a value close to $4$ to 6 digits), and this value also does not depend on the amplitude.
   - Of the 64 edges, 48 fell to the low side and only 16 are high. The number of dominant components `dom` became 256. On the other hand, the number of nonzero components `nz` in the unlimited-exponent state remains **768** without decreasing even at $\varepsilon = 0.73, 1.00$ (`summary.json`), and the 512 non-dominant components that appear to vanish in the double-precision readout (`bg_64edge_amp_min = 0.0`) (including the 384 components of the 48 low background edges and the non-dominant components on the added side) are not exactly 0 but survive (the binary exponent of the smallest component at $\varepsilon = 0.73, \tau = 100$ is about $-4.8 \times 10^{26}$, a magnitude that cannot be represented in double precision; `trajectory.tsv`).
   - $R/t$ agreed with $\sqrt 3 = 1.7320508075688772\dots$ to 15 digits at all points at 0.73 and above (measured $1.7320508075688759$–$1.7320508075688776$; `R_over_t` in `summary.json`).
4. **Position of the jump**
   - No intermediate value appeared between 0.72 and 0.73.

[Interpretation]

- The background does not break as long as the amplitude of the added state is up to 0.72. The added amount is absorbed in a form in which the deformation of the background $R$ and the added state $Q$ keep the relation $2Rt = Q^2$.
- Beyond 0.73, the background moves to a different state. The state it moves to also has values that do not depend on the amplitude ($\|\mathrm{Tri}\| \approx 1/16$, $R = \sqrt 3\, t$).
- Rather than "breaking", this can be read as moving to a different stable state. The nature of that destination state is outside the questions of this paper (open issue 7 in Section 12).

### 3.5 Result: the system does not break when an imaginary part is included (Series 1C)

This concerns 12 of the 13 conditions of Series 1C, excluding the maximum amplitude `strong_phase_ref` ($\varepsilon_{\mathrm{re}} = 1.00$).

[Confirmed]

- The number of positions of the added state kept, up to $\tau = 400$, the number it had at $\tau = 1$ (Figure 4-5 in Section 4).
- The energy fraction on the added side `pr_tot` fell, in the base condition, from 0.0310 at $\tau = 0$ to 0.0179 at $\tau = 1$. After that it was constant at around 0.016 (`fig9_1_large_amplitude.tsv`).
- In the maximum-amplitude condition, `pr_tot` rose to 0.717 by $\tau = 8$. The added state occupied the greater part of the system, and the number of positions shrank from 16 → 4 (Section 9).

### 3.6 What changed when the conditions were changed

| What was changed | Range of change | What changed | What did not change |
|---|---|---|---|
| Stage (shape) | $R_1, C_2, H_4, O_8$ | The fraction remaining in the placed range (about 0.14, 0.25, 0.5, 1). $R_1$ is diluted | 0.707107 and 0.5 of $H_4$ |
| Amplitude (1A) | 0.08–0.32 | $R_1$ breaks the background at 0.32. The value at which $C_2$ stops changes slightly | The values of $H_4$ and $O_8$ |
| Amplitude (1B) | 0–2.00 | Between 0.72 and 0.73 the background moves discontinuously to a different state | The value of $\|\mathrm{Tri}\|$ on each side (independent of the amplitude) |
| Imaginary part (1C) | 12 conditions | The motion of the center phase (Section 6) | That the system does not break; the number of positions |

### 3.7 What can be said and what cannot yet be said

- **What can be said**
  - Even when a state of the $H_4$ shape is added to the background $H$ of $N = 64$ up to amplitude 0.72, the background does not break.
  - The added state becomes stationary while keeping half of the placed shape.
  - This agrees at the 2 precisions, and the stationary state is reached by $\tau = 40$.
- **What cannot yet be said**
  - Why only $H_4$ stops at "half". [S6] reports a selection among the 4 stages, but this paper does not take [S6] as a premise and has recorded only the facts. The view that this is related to how the multiplication table of $O_8$ closes as a subalgebra is a candidate [Interpretation].
  - The exact position between 0.72 and 0.73, and its mechanism (open issue 7).
  - Whether the same holds when $N$ is made larger (open issue 1).

---

## 4. Spatial spreading and the center phase: does the state appear as a wave covering a hemisphere, and does the center phase have meaning?

**Question to be verified**: When 1 state is added, does it appear as a wave covering a hemisphere, and does the center phase have meaning?

### 4.1 Question and why we examined it

The thought experiment of [N1] predicted that a base wave without harmonics is localized around the center phase with a width covering a hemisphere (Section 1.9). We read, position by position, where the added state actually is and how it spreads, and compared this with the prediction. We also checked whether the center phase (Eq. (14)) can be read as a meaningful quantity.

### 4.2 Experiment and conditions

- The 13 conditions of Series 1C were run at 512-bit with every step recorded, and the per-position readout (Section 2.6 (c), 10 items) was recorded at all steps (rev 4 and rev 5).
- The size of the array is $401 \times 8 \times 8 \times 8 \times 10$. It was saved as a compressed npz for each condition.
- The number of positions and the division into blocks were also checked against $H_4$ of Series 1A.

### 4.3 Result: in 1 step the state spreads to half of the outer positions

![Figure 4-3: Positions where the added state is present (base condition (0.16, 0.08, 90°), 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig4_3_block_maps_en.png)

**How to read Figure 4-3**

- Each cell is an outer position $(A, C)$. The text in a cell is the $B$ that has a length.
- Upper row: the length $\mathrm{amp}$ (square root of the sum of squares over $B$).
- Lower row: the phase read against the background at the same position (degrees). Positions of length 0 are white.

[Confirmed]

1. **$\tau = 0$**
   - The added state is at 16 positions in the $4 \times 4$ block $A, C \in \{0, \dots, 3\}$ (the nonzero positions of the multiplication table of $H_4$).
   - The 4 positions with $B = 1$ have length 0.0557 and phase $45^\circ$.
   - The other 12 positions have length 0.0394 and phase $0^\circ$.
2. **$\tau = 1$**
   - Lengths also appeared in the diagonally opposite $4 \times 4$ block $A, C \in \{4, \dots, 7\}$, giving 32 positions.
   - The arrangement of $B$ in the new block has the same type as in the original block (the layout of $B = 0, 1, 2, 3$ is the same).
3. **From $\tau = 2$ onward**
   - It stays at 32 positions without change. It is 32 positions at $\tau = 400$ as well.
   - In the remaining 2 blocks of size $4 \times 4$ ($A < 4 \le C$ and $C < 4 \le A$), no length ever appeared up to $\tau = 400$.
4. **Length ($\tau = 400$)**
   - The positions with $B = 1$ have 0.0279, and the others have 0.0200 (`fig4_3_block_maps.tsv`).
   - The positions with the same $B$ in the new block have the same values, and the 2 blocks have the same magnitude.
5. **Phase**
   - $\tau = 1$: $41.79^\circ$ for $B = 1$, and $3.64^\circ$ for the others.
   - $\tau = 2$: $43.6^\circ$ and $0.4^\circ$ (original block), $43.2^\circ$ and $1.9^\circ$ (new block).
   - From $\tau = 10$ onward: both blocks settle at $43.44^\circ$ and $1.14^\circ$, and keep these values up to $\tau = 400$.

![Figure 4-4: Course of the per-position length and phase (base condition (0.16, 0.08, 90°), 512-bit, all 32 positions)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig4_4_block_timeseries_en.png)

**How to read Figure 4-4**

- The 32 positions are colored in 4 groups: whether $B = 1$ or $B \ne 1$, and whether the position was placed at $\tau = 0$ or was empty. Lines of the same group overlap.
- Even steps and odd steps are drawn in separate panels (in this system the values alternate with a 2-step period, so they are not overlaid in the same panel).

[Confirmed]

1. **Alternation of the lengths**
   - For the length at positions with $B = 1$, at even steps the positions that were empty (0.0296 → 0.0300) are longer than the placed positions (0.0285 → 0.0279).
   - At odd steps, this is exactly interchanged.
   - The same holds for positions with $B \ne 1$: the placed positions and the positions that were empty interchange at every step.
   - The 2 blocks hand energy to each other at every 1 step.
2. **Slow change of the lengths**
   - All 4 groups have an extremum near $\tau = 250$–$270$. The change is not at constant speed.
3. **Freezing of the phase**
   - The positions with $B = 1$ settled at $43.437843^\circ$ and the positions with $B \ne 1$ at $1.140861^\circ$ by $\tau \approx 15$.
   - After that, they do not move even at the order of $10^{-6}$ degrees up to $\tau = 400$.

![Figure 4-5: Summary of the per-position readout for the 13 conditions (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig4_5_blocks_all_conditions_en.png)

| Condition | Number of positions at $\tau = 0$ | Number of positions at $\tau = 400$ | Fraction in the positions that were empty ($\tau = 399$ / $400$) | Maximum width over which the phase moved ($\tau \ge 10$, degrees) |
|---|---|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | 16 | 32 | 0.4989 / 0.5011 | $4.7 \times 10^{-5}$ |
| $(0.16, 0.08, 90^\circ)$ base | 16 | 32 | 0.4922 / 0.5078 | $1.7 \times 10^{-4}$ |
| $(0.32, 0.16, 90^\circ)$ | 16 | 32 | 0.4914 / 0.5086 | $4.4 \times 10^{-4}$ |
| $(0.16, 0.04, 90^\circ)$ | 16 | 32 | 0.4995 / 0.5005 | $8.0 \times 10^{-5}$ |
| $(0.16, 0.16, 90^\circ)$ | 16 | 32 | 0.4811 / 0.5189 | $4.3 \times 10^{-4}$ |
| $(1.00, 0.20, 90^\circ)$ | 16 | **4** | 0 / 0 | $2.8 \times 10^{-14}$ |
| $(0.16, 0.08, 0^\circ)$ | 16 | 32 | 0.5099 / 0.4901 | 0 |
| $(0.16, 0.08, 30^\circ)$ | 16 | 32 | 0.5106 / 0.4895 | $1.2 \times 10^{-4}$ |
| $(0.16, 0.08, 45^\circ)$ | 16 | 32 | 0.5115 / 0.4885 | $1.7 \times 10^{-4}$ |
| $(0.16, 0.08, 60^\circ)$ | 16 | 32 | 0.5131 / 0.4869 | $1.9 \times 10^{-4}$ |
| $(0.16, 0.08, 120^\circ)$ | 16 | 32 | 0.4993 / 0.5007 | $7.7 \times 10^{-5}$ |
| $(0.16, 0.08, 180^\circ)$ | **12** | **24** | 0.5054 / 0.4946 | 0 |
| $(0.16, 0.08, -90^\circ)$ | 16 | 32 | 0.4922 / 0.5078 | $1.7 \times 10^{-4}$ |

*Table 4-5: Per-position readout of Series 1C (`fig4_5_blocks_all_conditions.tsv`. The "fraction in the positions that were empty" is a value obtained by a division, declared in Section 2.7).*

[Confirmed]

1. **Number of positions**
   - In 11 of the 13 conditions, the 16 positions at $\tau = 0$ became 32 positions.
   - For $\phi_0 = 180^\circ$, the coefficient of slice 1 is $\varepsilon_{\mathrm{re}}/2 + \varepsilon_{\mathrm{im}} e^{i\pi} = 0.08 - 0.08 = 0$, so the 4 positions with $B = 1$ are empty. The count therefore goes $12 \to 24$ positions, and the point that it becomes exactly 2 times is the same.
   - Only in the maximum-amplitude condition did the count shrink, $16 \to 4$ positions.
2. **Fraction in the positions that were empty**
   - In the 12 conditions other than the maximum amplitude, the fraction of the energy of the added state lying in the block that was empty at $\tau = 0$ alternated between even steps and odd steps within 0.48–0.52. The average over 2 steps is close to 0.5.
3. **Freezing of the phase**
   - The width over which the per-position phase moved from $\tau = 10$ onward was $4.5 \times 10^{-4}$ degrees or less in all conditions.
   - For $\phi_0 = 0^\circ$, which has no imaginary part, and for $180^\circ$, where slice 1 is empty, it was exactly 0.

The fact that `in_sub` was fixed at 0.5 for $H_4$ of Series 1A (Section 3.3) is the same fact as "half of the energy moves to the new block" seen by position, viewed through a different readout.

### 4.4 Can this be read as "a wave covering a hemisphere"?

[Confirmed]

- The added $H_4$ occupies, out of the $8 \times 8 = 64$ outer positions $(A, C)$, the 2 diagonally opposite $4 \times 4$ blocks, exactly 32 positions (half).
- The placed block and the new block have the same type and the same magnitude. The two hand energy to each other at every 1 step.
- It never appears in the remaining half.

[Interpretation]

- The "wave covering a hemisphere" in the question of Section 1.8 can be read, within the range observed in this paper, as "covering half of the outer positions".
- The prediction of [N1] was that the base wave covers $\pm 90^\circ$, that is, a hemisphere of width $\pi$. It matches in the point of half in terms of the number of positions.
- However, the prediction of [N1] is an angular spread on $S^3$, while the observation of this paper is a count on the lattice of outer positions. To regard the two as the same, a correspondence between the outer positions $(A, C)$ and angles on $S^3$ is needed. This paper has not constructed that correspondence.
- For this reason, "hemisphere" can be used in 2 senses.
  1. **The confirmed sense**: half of the outer positions.
  2. **The predicted sense**: width $\pi$ on $S^3$.
  
  What this paper has verified is only sense 1. The relation to sense 2 is [Undetermined], and is taken as open issue 2 in Section 12.

### 4.5 Does the center phase have meaning?

[Confirmed] For the center phase (Eq. (14)), the following held.

1. **It reads the phase of the initial value correctly**: the readout at $\tau = 0$ agreed with the argument given by the initial-value formula within $7 \times 10^{-15}$ degrees (Figure 4-2).
2. **It does not depend on the precision**: in 12 conditions, the difference between the 2 precisions at $\tau = 200$ and $400$ is $1.2 \times 10^{-13}$ degrees or less (Figure 2-3). They agreed even across the event in which the effective norm jumps.
3. **It does not depend on the overall phase**: by definition, it does not change when the whole state is multiplied by a phase (Section 2.6 (d)).
4. **It is consistent when viewed by position**: the per-position phases settle at 2 values, for $B = 1$ and for $B \ne 1$, and freeze (Figure 4-4).
5. **Difference from the reading with a single fixed reference**
   - The overall phase `theta_q0` from the readout with a single fixed reference jumped in 1 step by a median of $104.7^\circ$ and a maximum of $179.8^\circ$, and the winding number was not determined (base condition; `winding_theta_q0_all` in `summary.json`).
   - When read with Eq. (14), the change in 1 step was at most $4.32^\circ$ (same condition, Section 7).

[Interpretation]

- "The center phase has meaning" was confirmed in the following sense: when read against the background of the same step, the placed phase can be read, and it becomes a quantity that does not depend on the precision and can be followed smoothly at every step.
- When read with a single fixed reference, the amount by which the inner angle of the background rotates at each step is mixed in, and the result was not a meaningful quantity.
- Whereas the prediction of [N1] took the center phase to be "the phase $\theta_0$ of the base wave", the center phase of this paper is "the phase relative to the background". It is a quantity that cannot be read without a counterpart (the background), and this is also consistent with the idea of placing the resolution and the reference of a readout as a relation to the observing side (the counterpart) [Res].
- **Relation between the freezing of the per-position phase (Figure 4-4) and the motion of the slice center phase (Section 6)**: in the per-position readout (Eq. (12)), the phase is frozen against the background at the same position over $\tau = 10$–$400$ (width $< 5 \times 10^{-4}$ degrees), whereas the center phase $\arg s_1$ (Eq. (14)), read over the whole slice against the uniform background, moves over the same $\tau = 10 \to 400$ at even steps by $-1.53^\circ$ in the base condition and by up to $-10.46^\circ$ for the strong amplitude (Section 6). The two do not contradict each other because the references of the readouts differ. $s_1$ of Eq. (14) is, as in Eq. (7), the sum of inner products between the $B = 1$ slice components in the placed block ($A, C < 4$) and the uniform background $g, g_J$. [Interpretation, unverified] Even if the relative phase against the local background at each position is constant, the argument of the composite complex number $s_1$ against the common reference of the uniform background can move if the distribution of lengths among the positions within the placed block (Section 4.3) and the distribution of weights among the 64 edges on the background side (Sections 3.4 and 7.6) change with $\tau$. A position-by-position decomposition of which positions' contributions determine the motion of $\arg s_1$ has not been carried out in this paper, and is taken as open issue 13.

### 4.6 What can be said and what cannot yet be said

- **What can be said**
  - The added $H_4$ spreads in 1 step to half of the outer positions (the 2 diagonal blocks), which hold half of the energy each and hand it to each other with a 2-step period.
  - The per-position phase against the background freezes.
  - The center phase of a slice becomes a quantity that does not depend on the precision when read against the background.
- **What cannot yet be said**
  - The reason the 2 diagonal blocks are selected. It is expected to come from the structure of the multiplication table of $O_8$, but it has not been derived.
  - The correspondence between "half of the positions" and "a hemisphere of $S^3$" (open issue 2).
  - Whether the lattice of outer positions itself can be read as space (this paper does not read it so).

---

## 5. Dimension of the center phase: can it be read on $S^1$, or on $S^3$?

**Question to be verified**: In how many dimensions can the center phase of the added state be read (is it $S^1$, or $S^3$)?

### 5.1 Question and why we examined it

In [N1], it was predicted that the data of the center phase of a quaternion would be the pair of a scalar angle $\theta_0$ and an imaginary axis $\mathbf n \in S^2$ (together, $S^3$). On the other hand, Eq. (14) of this paper reads 1 complex number (an angle on $S^1$) per slice. We examined, by the number of directions over which the orbit spreads, whether the motion of the center phase is exhausted by a rotation within 1 plane ($S^1$), or has a spread corresponding to the 3-dimensional sphere $S^3$.

### 5.2 Method

- For the 13 conditions of Series 1C, the $s_m$ of the 4 slices at even steps ($\tau = 10$–$400$) are arranged side by side. Since these are 4 complex numbers, this is 8 real dimensions. The singular values of this $196 \times 8$ matrix were computed.
- Without subtracting the mean: the spread of directions from the origin.
- With the mean subtracted: the spread of the motion itself.
- The same was done for $s(A,B,C)$ at all positions that have a length (64 real dimensions).
- The fractions obtained by dividing the squared singular values by their total are arranged in descending order (a division, declared in Section 2.7).
- The computation was done with the readout program `readout_paper1_supplement_20261207.py orbit_spread`, and the results were saved in `orbit_spread.json`.

![Figure 5-1: Number of directions over which the orbit spreads (Series 1C, even steps, τ = 10–400, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig5_1_orbit_spread_en.png)

![Figure 5-2: Orbits of s_1 (Series 1C, 13 conditions, τ = 10–400, 512-bit. Filled circles are the starting points, open circles are τ = 400)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig5_2_orbits_en.png)

### 5.3 Results

| Condition | 1st | 2nd | 3rd | 4th | 5th | 6th |
|---|---|---|---|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | 1.0 | $3.0 \times 10^{-4}$ | $8.6 \times 10^{-5}$ | $3.4 \times 10^{-13}$ | $1.4 \times 10^{-34}$ | $2.9 \times 10^{-37}$ |
| $(0.16, 0.08, 90^\circ)$ base | 0.90 | 0.10 | $5.3 \times 10^{-7}$ | $4.5 \times 10^{-8}$ | $2.6 \times 10^{-33}$ | $9.5 \times 10^{-39}$ |
| $(0.32, 0.16, 90^\circ)$ | 0.83 | 0.17 | $3.1 \times 10^{-5}$ | $3.7 \times 10^{-6}$ | $4.1 \times 10^{-33}$ | $7.2 \times 10^{-36}$ |
| $(0.16, 0.04, 90^\circ)$ | 1.0 | $1.7 \times 10^{-3}$ | $1.9 \times 10^{-6}$ | $1.4 \times 10^{-11}$ | $1.9 \times 10^{-34}$ | $6.8 \times 10^{-40}$ |
| $(0.16, 0.16, 90^\circ)$ | 0.93 | $7.5 \times 10^{-2}$ | $1.4 \times 10^{-6}$ | $5.9 \times 10^{-8}$ | $4.6 \times 10^{-35}$ | $6.2 \times 10^{-38}$ |
| $(1.00, 0.20, 90^\circ)$ | 0.97 | $2.6 \times 10^{-2}$ | $2.3 \times 10^{-5}$ | $1.1 \times 10^{-7}$ | $5.2 \times 10^{-12}$ | $5.4 \times 10^{-30}$ |
| $(0.16, 0.08, 0^\circ)$ | 1.0 | $6.4 \times 10^{-7}$ | $4.9 \times 10^{-34}$ | $1.7 \times 10^{-64}$ | 0 | 0 |
| $(0.16, 0.08, 30^\circ)$ | 0.97 | $3.4 \times 10^{-2}$ | $4.0 \times 10^{-8}$ | $2.2 \times 10^{-8}$ | $6.4 \times 10^{-35}$ | $1.0 \times 10^{-40}$ |
| $(0.16, 0.08, 45^\circ)$ | 0.91 | $9.0 \times 10^{-2}$ | $5.2 \times 10^{-7}$ | $3.0 \times 10^{-8}$ | $7.6 \times 10^{-35}$ | $5.3 \times 10^{-39}$ |
| $(0.16, 0.08, 60^\circ)$ | 0.78 | 0.22 | $3.5 \times 10^{-6}$ | $4.8 \times 10^{-7}$ | $5.9 \times 10^{-35}$ | $3.6 \times 10^{-37}$ |
| $(0.16, 0.08, 120^\circ)$ | 0.99 | $1.1 \times 10^{-2}$ | $3.1 \times 10^{-7}$ | $3.8 \times 10^{-9}$ | $3.7 \times 10^{-35}$ | $2.6 \times 10^{-40}$ |
| $(0.16, 0.08, 180^\circ)$ | 1.0 | $1.8 \times 10^{-32}$ | $3.0 \times 10^{-64}$ | $3.0 \times 10^{-66}$ | 0 | 0 |
| $(0.16, 0.08, -90^\circ)$ | 0.90 | 0.10 | $5.3 \times 10^{-7}$ | $4.5 \times 10^{-8}$ | $2.6 \times 10^{-33}$ | $9.5 \times 10^{-39}$ |

*Table 5-1: Fractions of the squared singular values of the mean-subtracted orbit of the $s_m$ of the 4 slices (8 real dimensions) (even steps, $\tau = 10$–$400$; `orbit_spread.json`).*

[Confirmed]

1. **3 groups**
   - In the 10 conditions with an imaginary part (excluding the maximum amplitude), the fractions of the directions separated clearly into 3 groups.
     - 1st–2nd: main (the 2nd is $10^{-4}$–$0.22$).
     - 3rd–4th: small ($10^{-5}$–$10^{-13}$).
     - 5th onward: $10^{-33}$ or less.
   - Between the 5th and the 4th there is a step of 20 digits or more in every condition.
   - The same step is present when the mean is not subtracted (Figure 5-1, upper left).
2. **Presence or absence of an imaginary part**
   - For $\phi_0 = 0^\circ$, which has no imaginary part, there was only 1 main direction; the 2nd was $6.4 \times 10^{-7}$, and the 3rd onward were $10^{-34}$ or less.
   - For $\phi_0 = 180^\circ$, there was only the 1st, and the 2nd onward were $10^{-32}$ or less.
3. **Maximum-amplitude condition**
   - The 5th remained at $5.2 \times 10^{-12}$, and the step moved to the 6th.
4. **Viewed by position**
   - For $s$ at all positions that have a length (64 real dimensions) as well, the orbit was likewise concentrated in a small number of directions.
   - The fractions in the base condition continue as 1.0, $3.6 \times 10^{-3}$, $8.8 \times 10^{-7}$, $1.0 \times 10^{-8}$, $4.5 \times 10^{-12}$, $6.2 \times 10^{-19}$, and the clear step was at the 5th–6th (Figure 5-1, right).
5. **Orbit of $s_1$**
   - In the base condition, the even steps and the odd steps each traced a short arc (Figure 5-2).
   - For the strong amplitude $(0.32, 0.16)$ and for $(0.16, 0.16)$, the arcs were long and traced a shape close to a semicircle.
   - For $\phi_0 = 0^\circ$, the orbit stayed at 2 points on the real axis (even steps and odd steps).

### 5.4 $S^1$ or $S^3$?

[Confirmed]

- The motion of the center phase read by slices does not exceed 4 directions out of the 8 real dimensions.
- Of these, the main motion lies in 2 directions (1 plane).

[Interpretation]

- That the main motion lies in 1 plane is consistent with reading it as a rotation on $S^1$.
- However, the 3rd–4th directions are definitely present at the order of $10^{-5}$–$10^{-8}$. This is clearly distinguished from the $10^{-33}$ or less of the 5th onward (far larger than the rounding order of 512-bit, but smaller than the others by 20 digits or more).
- 4 real dimensions is the dimension in which $S^3$ of the unit quaternions is contained. For this reason, the fact that the motion has the form "rotation in a plane ($S^1$) + small oscillation in 2 directions orthogonal to it" can also be regarded as a small motion within $S^3$.
- In summary, the data of this paper can be stated as follows.
  - The main motion can be read on $S^1$.
  - However, the dimension of the motion is not fully contained in $S^1$ and spreads up to 4 dimensions (the dimension that contains $S^3$).
  - It does not exceed 4 dimensions.

[Undetermined] To decide between $S^1$ and $S^3$, the following are needed.

1. How the amplitude of the 2 small directions grows, or vanishes, with the amplitude and with the steps (in the present 10 conditions, raising the amplitude increased the fraction of the 3rd: apart from weak $8.6 \times 10^{-5}$, base $5.3 \times 10^{-7}$ → strong $3.1 \times 10^{-5}$).
2. Whether the 2 small directions can be read as a rotation of the imaginary axis $\mathbf n \in S^2$ of the quaternion.
3. Whether this step is kept when $N$ is made larger and the resolution is raised.

### 5.5 What can be said and what cannot yet be said

- **What can be said**
  - The motion of the center phase is contained in 4 real directions. Among them, 2 directions are main and 2 directions are small.
  - When there is no imaginary part it becomes 1 direction, and when the coefficient of slice 1 is 0 it becomes only 1 direction.
- **What cannot yet be said**
  - Whether the 4 directions form coordinates of $S^3$.
  - The meaning of the 2 small directions (open issue 3).

---

## 6. Non-uniform motion of the center phase depending on the direction of the imaginary part, and the pitch of motion per $\tau$

**Question to be verified**: Does the center phase move at a non-uniform speed depending on the direction of the imaginary part? If so, what are the fine details of the motion, and what is the pitch of motion per $\tau$?

### 6.1 Question and why we examined it

In the earlier run [N2], the phase of an $H_4$ with the imaginary part placed off to one side moved, and the motion was not uniform in speed. However, the reading in [N2] used a single fixed reference, and, as seen in Section 4.5, the rotation of the inner angle of the background was mixed in. We therefore re-examined the following 4 points with the center phase read against the background (Eq. (14)).

1. How does the motion change when the way the imaginary part is put in (amplitude, ratio of real to imaginary part, $\phi_0$) is changed 1 item at a time?
2. Is the motion uniform in speed?
3. How large is the advance (pitch) per 1 step and per 2 steps?
4. Does the motion change with the position where the imaginary part is put in (inside or outside the placed block)?

The question of "dimension" was treated in Section 5. This section follows the direction of the main motion (the argument of slice 1).

### 6.2 Experiment and conditions

- The 13 conditions of Series 1C (table in Section 2.5). We read every step for $\tau = 0$–$400$ at 512-bit.
- The conditions were divided into 3 groups. The base condition $(0.16, 0.08, 90^\circ)$ belongs to every group.
  - Amplitude group: keeping the ratio 2:1 and $\phi_0 = 90^\circ$, the whole was scaled by 0.5, 1, and 2.
  - Ratio group: keeping $\varepsilon_{\mathrm{re}} = 0.16$ and $\phi_0 = 90^\circ$, $\varepsilon_{\mathrm{im}}$ was set to 0.04, 0.08, and 0.16.
  - $\phi_0$ group: keeping the amplitude $(0.16, 0.08)$, $\phi_0$ was set to $0^\circ, 30^\circ, 45^\circ, 60^\circ, 90^\circ, 120^\circ, 180^\circ, -90^\circ$.
- For the comparison in which the position of the imaginary part is changed, no new run was made. The saved earlier run of [N2], `runs/h4_asym_imag_v1` (4 cases, 2 precisions, $\tau \le 200$), was re-read with the same readout (Section 6.5).
- In this system the values alternate with a 2-step period (Section 4.3). We therefore treated even steps and odd steps as separate sequences. The starting point was $\tau = 10$ for even steps and $\tau = 11$ for odd steps. $\tau < 10$ was excluded as the rise (`T_START = 10`).

### 6.3 Results: how the phase moves (Figures 6-1–6-3)

![Figure 6-1: Change of the slice phase read against the uniform background — varying the amplitude (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig6_1_phase_vs_amplitude_en.png)

![Figure 6-2: Change of the slice phase read against the uniform background — varying the ratio of real to imaginary part (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig6_2_phase_vs_ratio_en.png)

![Figure 6-3: Change of the slice phase read against the uniform background — varying φ0 (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig6_3_phase_vs_phi0_en.png)

**How to read Figures 6-1–6-3**

- Upper row: the phase $\arg s_1$ of slice 1 (the slice into which the imaginary part was put). Lower row: the phase $\arg s_0$ of slice 0.
- The left column is even steps, the right column is odd steps.
- Each line is the change after subtracting the value at the starting point ($\tau = 10$ or $11$). The values at the starting point are written in the legend.

| Condition $(\varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}, \phi_0)$ | $\tau = 0$ | Even steps $\tau = 10$ | Even steps $\tau = 400$ | Change at even steps | Odd steps $\tau = 11$ | Odd steps $\tau = 399$ | Change at odd steps | Steps at which the direction reverses at even steps |
|---|---|---|---|---|---|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | 45 | 44.8027 | 44.8079 | $+0.0052$ | 43.7225 | 43.7191 | $-0.0034$ | none |
| $(0.16, 0.08, 90^\circ)$ base | 45 | 44.3670 | 42.8339 | $-1.533$ | 40.0926 | 41.5356 | $+1.443$ | $\tau = 66 \to 68$ |
| $(0.32, 0.16, 90^\circ)$ | 45 | 45.1639 | 34.7029 | $-10.46$ | 28.7024 | 34.8594 | $+6.157$ | $\tau = 14 \to 16$ |
| $(0.16, 0.04, 90^\circ)$ | 26.5651 | 26.2000 | 26.3656 | $+0.166$ | 24.0963 | 23.9556 | $-0.141$ | none |
| $(0.16, 0.16, 90^\circ)$ | 63.4349 | 62.3989 | 57.4395 | $-4.959$ | 54.3343 | 57.4470 | $+3.113$ | none |
| $(0.16, 0.08, 0^\circ)$ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | — |
| $(0.16, 0.08, 30^\circ)$ | 15.0000 | 13.9634 | 12.6119 | $-1.352$ | 10.3839 | 12.0891 | $+1.705$ | none |
| $(0.16, 0.08, 45^\circ)$ | 22.5000 | 21.3543 | 19.4279 | $-1.926$ | 16.4677 | 18.6913 | $+2.224$ | none |
| $(0.16, 0.08, 60^\circ)$ | 30.0000 | 28.9718 | 26.5747 | $-2.397$ | 23.4985 | 25.9885 | $+2.490$ | $\tau = 114 \to 116$ |
| $(0.16, 0.08, 120^\circ)$ | 60.0000 | 59.7274 | 59.1282 | $-0.599$ | 57.9019 | 58.4071 | $+0.505$ | none |
| $(0.16, 0.08, 180^\circ)$ | no value | no value | no value | — | no value | no value | — | — |
| $(0.16, 0.08, -90^\circ)$ | $-45$ | $-44.3670$ | $-42.8339$ | $+1.533$ | $-40.0926$ | $-41.5356$ | $-1.443$ | $\tau = 66 \to 68$ |

*Table 6-1: Phase $\arg s_1$ of slice 1 (degrees, 512-bit; `fig7_2_bg_ratio_and_phase.tsv` and the `.tsv` files of `fig6_1`–`fig6_3`). "Change" is the difference of the 2 values in the table. "Steps at which the direction reverses" is the pair of even steps at which the sign of the advance per 2 steps (Section 6.4) changes (`fig6_4_pitch.tsv`). The maximum amplitude $(1.00, 0.20, 90^\circ)$ depends on precision and is treated in Section 9.*

[Confirmed]

1. **Without an imaginary part there is no motion**
   - For $\phi_0 = 0^\circ$ (no imaginary part), the phase of slice 1 was exactly $0^\circ$ from $\tau = 0$ to $400$.
   - For $\phi_0 = 180^\circ$, the coefficient of slice 1 is 0 and there is no value (Section 2.6).
2. **With an imaginary part there is motion. The amount of motion differs greatly between conditions**
   - The change at even steps over $\tau = 10 \to 400$ ranged from $+0.0052^\circ$ for the weak amplitude to $-10.46^\circ$ for the strong amplitude, a difference of more than 3 orders of magnitude.
   - When the overall amplitude was multiplied by 2, the change became about 7 times larger (base $-1.53^\circ$ → strong $-10.46^\circ$). When it was halved, even the direction changed ($+0.0052^\circ$).
   - When only the imaginary part was multiplied by 2 (ratio 1:1), the change was $-4.96^\circ$. When it was halved (ratio 4:1), the direction changed and the change was $+0.17^\circ$.
3. **$\pm 90^\circ$ are mirror images**
   - The values for $\phi_0 = -90^\circ$ were, in every column of Table 6-1, the values for $+90^\circ$ with the sign reversed (agreeing to the digits shown).
   - The phase of slice 0 also reverses its sign (lower row of Figure 6-3).
4. **Even steps and odd steps move in opposite directions and approach each other**
   - In the 4 conditions of the $\phi_0$ group ($30^\circ, 45^\circ, 60^\circ, 120^\circ$) and in the base ($\phi_0 = 90^\circ$), strong amplitude, and ratio 1:1 conditions, the phase at odd steps rose when the phase at even steps fell.
   - As a result, the difference between even steps and odd steps shrank.
     - Base: $4.27^\circ$ ($\tau = 10/11$) → $1.30^\circ$ ($\tau = 400/399$).
     - Strong amplitude: $16.46^\circ$ → $-0.16^\circ$ (they crossed over).
     - Ratio 1:1: $8.06^\circ$ → $-0.01^\circ$.
   - For the weak amplitude and the ratio 4:1, on the contrary, even steps and odd steps moved slightly in the direction of separating (weak: $1.080^\circ$ → $1.089^\circ$; ratio 4:1: $2.104^\circ$ → $2.410^\circ$).
5. **Slice 0 points almost in the opposite direction with a 2-step period**
   - The phase of slice 0 is near $0^\circ$ at even steps and near $-180^\circ$ at odd steps (base: $0.57^\circ$ at $\tau = 10$, $-177.94^\circ$ at $\tau = 11$).
   - The value at even steps moved slowly, reaching $1.08^\circ$ at $\tau = 400$.
   - For $\phi_0 = 0^\circ$ and $180^\circ$, even steps were exactly $0^\circ$ and odd steps were exactly $180^\circ$.

[Interpretation]

- What determines the direction and amount of motion is not only the "size" of the imaginary part. Halving the whole while keeping the ratio 2:1 changes the direction, and setting the ratio to 4:1 also changes the direction. Both the real part and the imaginary part are involved.
- In the conditions where even steps and odd steps approach each other, this can be read as the amplitude of the 2-step-period alternation becoming smaller. In the long runs seen in Section 7, this approach becomes still slower.

### 6.4 Results: is it uniform in speed, and how large is the pitch (Figure 6-4)

![Figure 6-4: Advance of the phase per 2 steps (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig6_4_pitch_en.png)

**How to read Figure 6-4**

- Vertical axis: the difference of $\arg s_1$ from its value 2 steps earlier (degrees). Even steps are compared with even steps, and odd steps with odd steps.
- Columns: the 3 groups of conditions. The upper row is even steps, the lower row is odd steps.

In this system the values at even steps and odd steps alternate at every 1 step. In this paper we therefore defined the "pitch" as the advance per 2 steps. The change in 1 step mainly represents the size of this alternation (Section 7).

| Condition | $\tau = 12$ | $\tau = 50$ | $\tau = 100$ | $\tau = 150$ | $\tau = 200$ | $\tau = 250$ | $\tau = 300$ | $\tau = 400$ | Maximum per 2 steps |
|---|---|---|---|---|---|---|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | $+4\!\times\!10^{-5}$ | $+3\!\times\!10^{-5}$ | $+3\!\times\!10^{-5}$ | $+3\!\times\!10^{-5}$ | $+3\!\times\!10^{-5}$ | $+2\!\times\!10^{-5}$ | $+2\!\times\!10^{-5}$ | $+2\!\times\!10^{-5}$ | $4.5\!\times\!10^{-5}$ |
| Base | $+0.0032$ | $+0.0012$ | $-0.0033$ | $-0.0093$ | $-0.0134$ | $-0.0137$ | $-0.0115$ | $-0.0065$ | 0.0140 |
| $(0.32, 0.16, 90^\circ)$ | $+0.1733$ | $-0.0803$ | $-0.0068$ | $-0.0020$ | $-0.0009$ | $-0.0005$ | $-0.0003$ | $-0.0001$ | 1.289 |
| $(0.16, 0.04, 90^\circ)$ | $+0.0008$ | $+0.0008$ | $+0.0008$ | $+0.0008$ | $+0.0009$ | $+0.0009$ | $+0.0009$ | $+0.0009$ | 0.0009 |
| $(0.16, 0.16, 90^\circ)$ | $-0.1505$ | $-0.1005$ | $-0.0217$ | $-0.0077$ | $-0.0037$ | $-0.0021$ | $-0.0013$ | $-0.0006$ | 0.192 |
| $\phi_0 = 0^\circ$ | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| $\phi_0 = 30^\circ$ | $-0.0165$ | $-0.0152$ | $-0.0113$ | $-0.0079$ | $-0.0054$ | $-0.0038$ | $-0.0028$ | $-0.0016$ | 0.0197 |
| $\phi_0 = 45^\circ$ | $-0.0046$ | $-0.0111$ | $-0.0171$ | $-0.0163$ | $-0.0121$ | $-0.0082$ | $-0.0056$ | $-0.0028$ | 0.0210 |
| $\phi_0 = 60^\circ$ | $+0.0112$ | $+0.0120$ | $+0.0062$ | $-0.0274$ | $-0.0473$ | $-0.0238$ | $-0.0110$ | $-0.0034$ | 0.0637 |
| $\phi_0 = 120^\circ$ | $-0.0049$ | $-0.0046$ | $-0.0040$ | $-0.0035$ | $-0.0030$ | $-0.0026$ | $-0.0022$ | $-0.0016$ | 0.0049 |
| $\phi_0 = -90^\circ$ | $-0.0032$ | $-0.0012$ | $+0.0033$ | $+0.0093$ | $+0.0134$ | $+0.0137$ | $+0.0115$ | $+0.0065$ | 0.0140 |

*Table 6-2: Advance per 2 steps at even steps (degrees; `fig6_4_pitch.tsv`). "Maximum per 2 steps" is the maximum of the absolute value over even steps and odd steps with $\tau \ge 10$ (v2 of `max_step` in `fig7_1_step_size_and_long_run.tsv`).*

[Confirmed]

1. **Not uniform in speed**
   - In none of the 13 conditions was the advance per 2 steps constant.
   - Only for the ratio 4:1 did it increase slightly at a nearly constant value, from $+0.00077^\circ$ to $+0.00090^\circ$.
2. **3 types**
   - **Type that decelerates and stops**: strong amplitude, ratio 1:1, $\phi_0 = 30^\circ, 120^\circ$. It is fastest at the beginning and then slows monotonically. For the strong amplitude it slowed by 3 orders of magnitude, from $0.17^\circ$ at $\tau = 12$ to $0.00014^\circ$ at $\tau = 400$.
   - **Type that accelerates and then decelerates**: base, $\phi_0 = 45^\circ, 60^\circ, -90^\circ$. The size of the advance reaches its maximum partway. For the base this is at $\tau \approx 250$ ($-0.0137^\circ$), and for $\phi_0 = 60^\circ$ at $\tau \approx 200$ ($-0.0473^\circ$).
   - **Nearly constant type**: weak amplitude and ratio 4:1.
3. **Reversal of direction**
   - The sign of the advance at even steps changed in 4 conditions.
     - Base: $\tau = 66 \to 68$ (advance $+2.1 \times 10^{-5}$ → $-1.5 \times 10^{-4}$ degrees).
     - Strong amplitude: $\tau = 14 \to 16$.
     - $\phi_0 = 60^\circ$: $\tau = 114 \to 116$ ($+5.4 \times 10^{-4}$ → $-5.0 \times 10^{-4}$ degrees).
     - $\phi_0 = -90^\circ$: the mirror image of the base, $\tau = 66 \to 68$.
   - At odd steps, the base and $\phi_0 = -90^\circ$ changed sign at $\tau = 31 \to 33$, and $\phi_0 = 60^\circ$ at $\tau = 137 \to 139$. The steps at which the reversal occurs differ between even steps and odd steps.
   - In every condition there was only 1 reversal ($\tau \le 400$).
4. **Range of the size of the pitch**
   - The maximum absolute value of the advance per 2 steps ranged from $4.5 \times 10^{-5}$ degrees for the weak amplitude to $1.29$ degrees for the strong amplitude.
   - For the base condition the maximum is $0.014$ degrees, a speed at which going around $360^\circ$ would take at least 50,000 steps ($360/0.014 \times 2$; an estimate obtained by a division).

[Interpretation]

- The motion of the center phase is not a rotation at a constant speed. It is closer to a "relaxation": after moving in a direction determined in the first tens to hundreds of steps, it approaches a constant value.
- Because there is a type that accelerates and then decelerates, it is not a simple exponential decay either. [N2] took the deceleration to be a power of $1/(\tau + \tau_0)$, but this paper does not fit any functional form (open issue 5 in Section 12).
- There was only 1 reversal, and the motion did not repeat back and forth.

### 6.5 Results: does the motion change with the position where the imaginary part is put in (Figure 6-5, re-reading of the earlier run `h4_asym_imag_v1`)

![Figure 6-5: 4 cases with different directions of the imaginary part (reference: earlier run h4_asym_imag_v1, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig6_5_imag_direction_en.png)

The earlier run `h4_asym_imag_v1` ([N2]) put the imaginary part into an $H_4$ of amplitude $(\varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}) = (0.16, 0.08)$ in the following 4 ways (`desc` in `imag_direction.json`).

| Case | How the imaginary part is put in |
|---|---|
| A | No imaginary part (control) |
| B | Imaginary part at $B = 1$ (inside the placed $4 \times 4$ block; the same placement as Series 1C of this paper) |
| C | Imaginary part at $B = 4$ (the direction toward the outer $4 \times 4$ block) |
| D | Imaginary part in the tilted $H_4' = \{0, 1, 4, 5\}$ |

**How to read Figure 6-5**: the per-position length at $\tau = 200$ (upper row) and the phase against the background (lower row). The arrangement of the cells is the same as in Figure 4-3.

| Case | Number of positions with length | Phase values (degrees) and the number of positions with each |
|---|---|---|
| A | 32 | $0$ (32) |
| B | 32 | $43.43784$ (8), $1.14086$ (24) |
| C | 40 | $0$ (32), $90.0000$ (8) |
| D | 48 | $0.5478$ (16), $26.0005$ (16), $90.5987$ (16) |

*Table 6-3a: Per-position readout at $\tau = 200$ of the earlier run `h4_asym_imag_v1` ([N2]) (512-bit; `fig6_5_imag_direction.tsv`)*

[Confirmed]

1. **A (no imaginary part)**: all 32 positions have the same length (0.020039), and the phase is $0^\circ$.
2. **B (inside the placed block)**
   - 32 positions. The phase takes 2 values, $43.43784^\circ$ and $1.14086^\circ$.
   - These are the same as the values of the base condition of this paper (Section 4.3, $43.437843^\circ$, $1.140861^\circ$).
3. **C (direction toward a block outside)**
   - The number increased to 40 positions. 32 positions have phase $0^\circ$, and 8 positions have phase $90.0000^\circ$.
   - The positions to which the real part spread and the positions to which the imaginary part spread are separate, and the two did not mix even at $\tau = 200$. The phase stays at $0^\circ$ and $90^\circ$ and does not move.
4. **D (tilted $H_4'$)**
   - The number increased to 48 positions. The phase took 3 values.

**Are B of the earlier run `h4_asym_imag_v1` and the base condition of this paper the same state?**

The placement of B is the same as the base condition of this paper. We therefore compared the saved states with each other (`B_vs_paper1_base` in `imag_direction.json`; the counterpart of the comparison is `runs/paper1_s3_precision_v1/series_1C_asym_matrix/amp_base_2to1_p90_1step_p512`).

| $\tau$ | Number of differing components / all components | Maximum of the difference ($\log_2$) | Maximum of the components ($\log_2$) | Maximum of the sum ($\log_2$) |
|---|---|---|---|---|
| 0 | 128 / 640 | $-61.17$ | $-4.11$ | $-3.11$ |
| 10 | 768 / 768 | $-46.47$ | $-0.48$ | $0.52$ |
| 40 | 768 / 768 | $-0.85$ | $-0.83$ | $-0.57$ |
| 100 | 768 / 768 | $-1.38$ | $-0.56$ | $0.28$ |
| 200 | 768 / 768 | $-0.38$ | $-0.56$ | $-0.58$ |

*Table 6-3b: Difference between the states of B of the earlier run `h4_asym_imag_v1` and the base condition of this paper (512-bit)*

[Confirmed]

1. At $\tau = 0$, 128 components of the background differed by at most $2^{-61.2}$. This is because the earlier run `h4_asym_imag_v1` wrote out the background $H$ by a different procedure.
2. This difference grew to $2^{-46.5}$ at $\tau = 10$. That is 14.7 bits in 10 steps, or 1.47 bits per 1 step (the difference of the 2 values in the table divided by the number of steps). A factor of 3 at every step would be $\log_2 3 = 1.585$ bits.
3. From $\tau = 40$ onward, the size of the difference became comparable to the size of the components. Since the sum is also comparable, it is not merely that the overall sign is opposite.
4. Even so, the per-position readout at $\tau = 200$ agreed with the base condition of this paper ($\tau = 200$ in `fig4_4_block_timeseries.tsv` and `fig6_5_imag_direction.tsv`).
   - Length: $0.0300555265836658$, $0.0279249837666673$, $0.0200450588810659$, $0.0195590807902010$ agree to 15 digits.
   - Phase: $43.4378431977388^\circ$, $1.14086071680174^\circ$ agree to 14 digits.

[Interpretation]

- The states themselves differ by an amount as large as the components. Even so, the quantities read against the background agree to 15 digits. This is not inconsistent with the difference between the 2 states being of a kind that Eq. (12) cancels (such as a phase multiplying the whole). By Eq. (2), a difference in the overall phase is multiplied by 3 at every step. 1.47 bits/step is close to that 1.585 bits/step.
- However, this paper has not confirmed that the difference is only an overall phase (we have not made a comparison that takes the ratio of the states $T_a / T_b$ component by component).
- From this, the following 2 things can be said.
  1. The state of B of the earlier run `h4_asym_imag_v1` cannot be used in place of the state of the base condition of this paper. The values of the individual components differ.
  2. As far as the quantities read against the background (center phase and length) are concerned, the results of B of the earlier run and the results of the base condition of this paper may be compared as the same thing.
- The result for C shows that when the imaginary part is directed outside the placed block, the real part and the imaginary part separate into different positions and the phase does not move. This can be read as meaning that, for the center phase to move, the imaginary part must be at the same positions as the real part and mix with it.

### 6.6 What changed when the conditions were changed

| What was changed | What changed | What did not change |
|---|---|---|
| Overall amplitude (0.5, 1, 2 times) | The amount of motion differs by more than 3 orders of magnitude. At 0.5 times the direction also changes. The stronger it is, the faster the beginning and the earlier it stops | 2-step period |
| Ratio of the imaginary part (4:1, 2:1, 1:1) | At 4:1 the direction changes and the speed is nearly constant. At 1:1 it moves a lot and stops early | 2-step period |
| $\phi_0$ | The amount and type of motion (decelerating type, or accelerating and then decelerating). $60^\circ$ reverses at $\tau \approx 115$ | $\pm 90^\circ$ are mirror images |
| Position of the imaginary part (the 4 cases of the earlier run `h4_asym_imag_v1`) | It moves if inside. When directed outward, the number of positions it spreads to increases, and the phase stays at $0^\circ$ and $90^\circ$ and does not move | — |

### 6.7 What can be said and what cannot yet be said

- **What can be said**
  - The center phase read against the background moves only when an imaginary part is put in. The motion is not uniform in speed and approaches a constant value.
  - The advance per 2 steps (pitch) is $4.5 \times 10^{-5}$–$1.29$ degrees depending on the condition. For $\tau \le 400$, the direction reverses at most 1 time.
  - $\phi_0 = \pm 90^\circ$ are mirror images.
  - When the imaginary part is directed toward a block outside, the phase does not move.
- **What cannot yet be said**
  - A formula that predicts the direction and amount of motion from the initial values (open issue 5).
  - What determines the value at which it stops (the asymptotic value).
  - Whether the "motion of the center phase" can be read as a motion over the outer positions. The center phase of this paper is the argument of a slice, not a motion of position. As seen in Section 4.3, the per-position phase is frozen, and the positions with length also remain at 32 positions without change.

---

## 7. The nature of the motion that looks like reflection or turn-back at the opposite phase, and the winding number

**Question to be verified**: Is the motion that appears to reflect and come back upon reaching the opposite phase, and to reflect again upon returning to the original position, an actual turn-back, or an appearance caused by the winding number not being readable?

### 7.1 Question and why we examined it

[N1] pointed out that, when a phase is read from 1 number $z = a + ib$, the assumption that there is no winding number ($m = 1$) is hidden. If the change of the phase in 1 step exceeds $180^\circ$, $\arg$ is folded into $(-180^\circ, 180^\circ]$, so a motion that is in fact continuing to rotate appears to reflect at the opposite phase and come back. The "turn-back at $\tau = 280$" of [N2] might also be this appearance.

To answer this question, it suffices to check the following 3 points.

1. Is the change of the phase in 1 step sufficiently smaller than $180^\circ$ (if so, the winding number can be read uniquely)?
2. In a long run, does a motion that reaches the opposite phase and comes back occur?
3. What is happening at $\tau = 280$, which was read as a "turn-back" in [N2]?

### 7.2 Experiment and conditions

- Change in 1 step: the 13 conditions of Series 1C, 512-bit, every step for $\tau = 10$–$400$.
- Long run: 5 conditions (weak amplitude, base, strong amplitude, ratio 1:1, $\phi_0 = 60^\circ$) were run to $\tau = 4{,}000$ and read at $\tau = 340, 400, 500, 1{,}000, 2{,}000, 3{,}000, 4{,}000$. $\tau = 1{,}000$ and $4{,}000$ were also read at 256-bit.
- Ratio of 2 edges of the background: `bg_011_over_022` of the measurement script (the ratio of the energies of edge $(0,1,1)$ and edge $(0,2,2)$; a value divided by the measurement script, Section 2.7) was recorded at every step.

### 7.3 Results: the change in 1 step is far below $180^\circ$ (Figure 7-1, left)

![Figure 7-1: Size of the change of the phase in 1 step, and values up to τ = 4,000 (Series 1C)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig7_1_step_size_and_long_run_en.png)

| Condition | Maximum change in 1 step (degrees) | Maximum change in 2 steps (degrees) |
|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | 1.089 | $4.5 \times 10^{-5}$ |
| $(0.16, 0.08, 90^\circ)$ base | 4.320 | 0.0140 |
| $(0.32, 0.16, 90^\circ)$ | **16.63** | 1.289 |
| $(0.16, 0.04, 90^\circ)$ | 2.410 | 0.00090 |
| $(0.16, 0.16, 90^\circ)$ | 8.065 | 0.192 |
| $(1.00, 0.20, 90^\circ)$ | 15.49 | 1.892 |
| $\phi_0 = 0^\circ$ | 0 | 0 |
| $\phi_0 = 30^\circ$ | 3.580 | 0.0197 |
| $\phi_0 = 45^\circ$ | 4.887 | 0.0210 |
| $\phi_0 = 60^\circ$ | 6.967 | 0.0637 |
| $\phi_0 = 120^\circ$ | 1.826 | 0.0049 |
| $\phi_0 = 180^\circ$ | no value | no value |
| $\phi_0 = -90^\circ$ | 4.320 | 0.0140 |

*Table 7-1a: Maximum absolute value of the change of $\arg s_1$ in 1 step and in 2 steps ($\tau \ge 10$, 512-bit; `fig7_1_step_size_and_long_run.tsv`)*

[Confirmed]

- The maximum change in 1 step was, even at its largest among the 13 conditions, $16.63^\circ$ (strong amplitude). This is no more than 1/10 of $180^\circ$.
- The change in 1 step is of almost the same size as the difference between the values at even steps and odd steps (item 4 of Section 6.3), and is much larger than the change in 2 steps.

[Interpretation]

- The phase of slice 1 read against the background does not exceed $180^\circ$ in 1 step. Therefore, if the values at even steps and at odd steps are each connected in order, the winding number is determined uniquely. In no condition with $\tau \le 400$ did the phase of slice 1 go around 1 full turn ($360^\circ$).
- As seen in Section 4.5, the phase from the readout with a single fixed reference jumped by up to $179.8^\circ$ in 1 step (base condition). The reason the winding number was not determined with that readout (Section 4.5) can be interpreted as lying not in the point made in Section 3.1 of [N1] itself (the winding number cannot be read from 1 number), but in the way of reading with a single fixed reference.

### 7.4 Results: the motion that "comes back at the opposite phase" is the 2-step period of slice 0

[Confirmed] (restatement of and supplement to item 5 of Section 6.3)

- The phase of slice 0 is near $0^\circ$ at even steps and near $-180^\circ$ at odd steps (near $+180^\circ$ for $\phi_0 = -90^\circ$). At every step it goes almost to the opposite phase and comes back.
- For $\phi_0 = 0^\circ$ and $180^\circ$, it is exactly an alternation between $0^\circ$ and $180^\circ$.
- In the conditions with an imaginary part, there is a small deviation from the opposite phase (base: $-177.94^\circ$ at $\tau = 11$, $-178.42^\circ$ at $\tau = 399$).
- Slice 1 also has the same 2-step period, but the width of the alternation is $1^\circ$–$16^\circ$ and it does not reach the opposite phase.

[Interpretation]

- The "motion that appears to reflect and come back upon reaching the opposite phase" in the question of Section 1.8 appears, in the reading of this paper, as the every-step alternation of slice 0. It does not advance slowly, reach the opposite phase, and reflect there. It goes to the opposite phase at every 1 step and comes back at the next 1 step.
- This is neither a "turn-back" nor an "appearance of the winding number", but a 3rd answer: **an alternation with a 2-step period**.
- The 2-step period itself is also present in the ratio of 2 edges of the background (Section 7.6; the ratio differs greatly between even steps and odd steps). It is also present in the per-position length of the added state (Section 4.3). Because Eq. (1) is of degree 3, an overall sign $-1$ becomes $(-1)^3 = -1$ in 1 step, and the alternation of sign is preserved. That slice 0 alternates almost in the opposite direction relative to the background can be read as meaning that the phases of the alternations of the added state and of the background are shifted by half a period. This reading is an [Interpretation] and has not been verified.

### 7.5 Results: up to $\tau = 4{,}000$, there is no motion that reaches the opposite phase and comes back (Figure 7-1, middle and right)

| Condition | $\tau = 340$ | $400$ | $500$ | $1{,}000$ | $2{,}000$ | $3{,}000$ | $4{,}000$ | Difference from 256-bit ($\tau = 4{,}000$) |
|---|---|---|---|---|---|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | 44.80739 | 44.80792 | 44.80855 | 44.80608 | 44.76412 | 44.67448 | 44.57242 | $4.3 \times 10^{-14}$ |
| Base | 43.06772 | 42.83389 | 42.58932 | 42.23556 | 42.13745 | 42.11621 | 42.10779 | 0 |
| $(0.32, 0.16, 90^\circ)$ | 34.70795 | 34.70294 | 34.69791 | 34.69012 | 34.68753 | 34.68691 | 34.68666 | $2.8 \times 10^{-14}$ |
| $(0.16, 0.16, 90^\circ)$ | 57.46198 | 57.43954 | 57.41671 | 57.38039 | 57.36792 | 57.36487 | 57.36360 | $1.4 \times 10^{-14}$ |
| $\phi_0 = 60^\circ$ | 26.71418 | 26.57466 | 26.46253 | 26.33411 | 26.30188 | 26.29486 | 26.29205 | $8.5 \times 10^{-14}$ |

*Table 7-1b: $\arg s_1$ in the long runs (degrees, even steps, 512-bit; `long` in `fig7_1_step_size_and_long_run.tsv`. The last column is the difference from the 256-bit value in the same table)*

| Condition | $\tau = 340$ | $1{,}000$ | $4{,}000$ |
|---|---|---|---|
| $(0.08, 0.04, 90^\circ)$ | 0.028329 | 0.028297 | 0.028199 |
| Base | 0.055782 | 0.056695 | 0.057380 |
| $(0.32, 0.16, 90^\circ)$ | 0.116589 | 0.118496 | 0.119779 |
| $(0.16, 0.16, 90^\circ)$ | 0.094582 | 0.096084 | 0.097117 |
| $\phi_0 = 60^\circ$ | 0.071319 | 0.069777 | 0.068992 |

*Table 7-1c: Length $\mathrm{amp}_1$ of slice 1 in the long runs (512-bit, the same `.tsv`)*

[Confirmed]

1. **It does not go to the opposite phase**
   - In all 5 conditions, the change of the phase from $\tau = 400$ to $4{,}000$ was less than $1^\circ$ (base: $42.834^\circ \to 42.108^\circ$, $-0.73^\circ$). This is far from the opposite phase ($180^\circ$ away).
2. **It is coming to a stop**
   - In 4 conditions (base, strong amplitude, ratio 1:1, $\phi_0 = 60^\circ$), the change became smaller with the steps. For the base it was $-0.098^\circ$ over $\tau = 1{,}000 \to 2{,}000$ and $-0.0084^\circ$ over $3{,}000 \to 4{,}000$.
3. **Only the weak amplitude started moving late**
   - The weak amplitude moved slightly in the $+$ direction until $\tau = 500$ ($44.8074^\circ \to 44.8086^\circ$). After that it changed direction by $\tau = 1{,}000$ ($44.8061^\circ$). At $\tau = 4{,}000$ it had fallen to $44.5724^\circ$, and the change was still $-0.10^\circ$ over $3{,}000 \to 4{,}000$, showing no sign of stopping.
   - Here too there is only 1 reversal of direction.
4. **Agreement between the 2 precisions**
   - The difference between 256-bit and 512-bit at $\tau = 1{,}000$ and $4{,}000$ was at most $8.5 \times 10^{-14}$ degrees in the phase and at most $4 \times 10^{-17}$ in the length.
   - At 256-bit, the precision-determined event (Section 2.8) has already occurred at $\tau \approx 170$. At 512-bit it has also occurred at $\tau \approx 330$. Even so, the center phase and the length agreed.
5. **The length moves slowly**
   - It became longer for the base, strong amplitude, and ratio 1:1, and shorter for the weak amplitude and $\phi_0 = 60^\circ$. The change over $\tau = 340 \to 4{,}000$ is at most 3.5% in every case.

[Interpretation]

- In the range up to $\tau = 4{,}000$, there is no motion in which the center phase advances slowly, reaches the opposite phase, and comes back from there. The motion is a relaxation that changes direction only 1 time.
- That the weak amplitude started moving late suggests that the smaller the amplitude, the longer the time scale of the motion (in how many steps it moves). Since it is still moving at $\tau = 4{,}000$, the value at which this condition stops cannot be read within the range of this paper.

### 7.6 Results: the "turn-back at $\tau = 280$" of [N2] is a local minimum of the ratio of 2 edges of the background (Figure 7-2)

![Figure 7-2: The ratio of the background edges and the phase of slice 1 placed side by side at the same steps (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig7_2_bg_ratio_and_phase_en.png)

**How to read Figure 7-2**

- Upper row: the ratio of 2 edges of the background `bg_011_over_022` (even steps). The circle marks the step of the minimum of the ratio recorded by the measurement script (only when it is at an even step).
- Lower row: the change of $\arg s_1$ at the same steps from $\tau = 10$ (even steps).

| Condition | Minimum of the ratio (step, value) | Maximum of the ratio (step, value) | Steps at which the direction of the phase reverses at even steps |
|---|---|---|---|
| Base | $\tau = 274$, 0.918625 | $\tau = 253$, 1.127647 | $\tau = 66 \to 68$ |
| $(0.32, 0.16, 90^\circ)$ | $\tau = 26$, 0.621537 | $\tau = 19$, 1.516408 | $\tau = 14 \to 16$ |
| $(0.16, 0.16, 90^\circ)$ | $\tau = 30$, 0.849290 | $\tau = 21$, 1.370767 | none |
| $\phi_0 = 45^\circ$ | $\tau = 167$, 0.852037 | $\tau = 150$, 1.077275 | none |
| $\phi_0 = 60^\circ$ | $\tau = 213$, 0.821427 | $\tau = 202$, 1.150411 | $\tau = 114 \to 116$ |
| $\phi_0 = 0^\circ$ | $\tau = 11$, 0.807848 | $\tau = 10$, 1.067664 | — |

*Table 7-2: Extrema of the ratio of 2 edges of the background (all steps of $\tau = 0$–$400$; `stats_1step` in `summary.json`) and the steps of the phase reversal (Table 6-2)*

[Confirmed]

1. In the base condition, the ratio of the background at even steps is at its minimum (0.9186) at $\tau = 274$. What [N2] read as "turns back 1 time at $\tau = 280$" corresponds to this local minimum (the earlier run `h4_asym_imag_v1` has a slightly different state, as described in Section 6.5, so the step also differs slightly).
2. Around the same step, the phase of slice 1 does not turn back. The values at even steps were $43.937^\circ$ at $\tau = 200$, $43.394^\circ$ at $\tau = 280$, and $42.834^\circ$ at $\tau = 400$, continuing to move in the same direction.
3. The steps at which the direction of the phase reversed (base $\tau \approx 67$; $\tau \approx 115$ for $\phi_0 = 60^\circ$; strong amplitude $\tau \approx 15$) do not coincide with the steps of the extrema of the ratio of the background (274, 202–213, and 19–26, respectively).
4. The extrema of the ratio of the background are sometimes at odd steps (the maximum of the base at $\tau = 253$, the minimum of $\phi_0 = 60^\circ$ at $\tau = 213$). The value of the ratio differs greatly between even steps and odd steps (base: 0.926 at $\tau = 398$, 1.117 at $\tau = 399$).

[Interpretation]

- The "turn-back at $\tau = 280$" of [N2] is a local minimum of the ratio of the energies of 2 edges of the background, not a turn-back of the center phase.
- The motion of the ratio of the background and the reversal of the direction of the center phase occur at different times. The relation between the two is not known in this paper.

### 7.7 On the "$45^\circ$ lock at $\tau = 340$" of [N2]

[N2] read that at $\tau = 340$ the real part and the imaginary part lock at $1:1$ ($45^\circ$) and $\|\mathrm{Tri}\|$ becomes 2 times larger. As seen in Section 2.8,

- The step at which $\|\mathrm{Tri}\|$ (the effective norm) jumps by a factor of 2 is $\tau = 168$–$173$ at 256-bit and $\tau = 327$–$332$ at 512-bit, and is determined by the precision.
- After the jump, the fraction of the energy of the imaginary part is fixed at $0.5$ (this is the "$45^\circ$ lock").
- The center phase and the length agree between the 2 precisions before and after this event.

Therefore, the "lock at $\tau = 340$" of [N2] corresponds to the time at which, in the 512-bit run, the difference in the digits of precision had fully grown. It is unrelated to the motion of the center phase (turn-back, lock) [Confirmed].

### 7.8 What can be said and what cannot yet be said

- **What can be said**
  - When read against the background, the change of the phase in 1 step is at most $4.32^\circ$ in the base condition (at most $16.6^\circ$ over all conditions), and the winding number can be read uniquely.
  - The motion of "going to the opposite phase and coming back" occurs at every step as the 2-step-period alternation of slice 0. It is not a slow back-and-forth motion.
  - Up to $\tau = 4{,}000$, the center phase does not reach the opposite phase and come back. The motion is a relaxation that changes direction only 1 time.
  - The "turn-back at $\tau = 280$" of [N2] is a local minimum of the ratio of the background, and the "lock at $\tau = 340$" is a precision-determined event.
- **What cannot yet be said**
  - Why the phase of the alternation of slice 0 is shifted by half a period from the background.
  - The value at which the weak amplitude stops.
  - Whether the direction changes once more beyond $\tau = 4{,}000$.

---

## 8. Response of the background: direction of the imaginary part and the 3 axes of the background (Series 1D)

The 5 questions listed in Section 1.8 center on the behavior of the added state, but to read the results of Sections 3–7 accurately, it is also necessary to grasp how the added state deforms the 3 axes of the background. This section therefore records the observations of Series 1D.

### 8.1 Question and why we examined it

Of the slices of $H_4$, the 3 slices $B = 1, 2, 3$ can receive an imaginary part ($B = 0$ is the real unit). We examined how the 3 edges of the background $B_m = (0, m, m)$ respond when the direction in which the imaginary part is put is changed by the combination of the 3 slices $\boldsymbol v = (v_1, v_2, v_3)$. This is because, in the considerations of [N2], whether the 3 axes of the background can be read as the 3 directions of space became an issue. This paper does not read them as space. It records only the symmetry of the response.

### 8.2 Experiment and conditions

Eq. (11). 3 amplitude sets × 5 directions × 2 precisions were run up to $\tau = 200$, and $\tau = 40$ and $200$ were read.

### 8.3 Results

![Figure 8-1: Background values for 5 placement directions × 3 amplitudes (Series 1D, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig8_1_three_axis_en.png)

| Amplitude | Direction $\boldsymbol v$ | $R$ ($\tau = 40$) | $R$ ($\tau = 200$) | $d_{B1}$ | $d_{B2}$ | $d_{B3}$ |
|---|---|---|---|---|---|---|
| weak | $(1,0,0)$ | 0.0050817 | 0.0051294 | 0.010051 | 0.003116 | 0.003116 |
| weak | $(0,1,0)$ | 0.0050817 | 0.0051294 | 0.003116 | 0.010051 | 0.003116 |
| weak | $\frac{1}{\sqrt2}(1,1,0)$ | 0.0041087 | 0.0041087 | 0.006387 | 0.006387 | 0.003280 |
| weak | $\frac15(3,4,0)$ | 0.0041669 | 0.0041700 | 0.005463 | 0.007335 | 0.003268 |
| weak | $\frac{1}{\sqrt3}(1,1,1)$ | 0.0031931 | 0.0032023 | 0.005351 | 0.005351 | 0.005351 |
| base | $(1,0,0)$ | 0.0205050 | 0.0214462 | 0.076206 | 0.000570 | 0.000570 |
| base | $(0,1,0)$ | 0.0205050 | 0.0214462 | 0.000570 | 0.076206 | 0.000570 |
| base | $\frac{1}{\sqrt2}(1,1,0)$ | 0.0160950 | 0.0160950 | 0.025429 | 0.025429 | 0.014049 |
| base | $\frac15(3,4,0)$ | 0.0163659 | 0.0165636 | 0.018240 | 0.034461 | 0.013085 |
| base | $\frac{1}{\sqrt3}(1,1,1)$ | 0.0126992 | 0.0133649 | 0.022861 | 0.022861 | 0.022861 |
| strong | $(1,0,0)$ | 0.0629449 | 0.0472000 | 0.154064 | 0.066812 | 0.066812 |
| strong | $(0,1,0)$ | 0.0629449 | 0.0472000 | 0.066812 | 0.154064 | 0.066812 |
| strong | $\frac{1}{\sqrt2}(1,1,0)$ | 0.0593508 | 0.0593508 | 0.100955 | 0.100955 | 0.068959 |
| strong | $\frac15(3,4,0)$ | 0.0627086 | 0.0467236 | $-0.026708$ | 0.168413 | 0.094422 |
| strong | $\frac{1}{\sqrt3}(1,1,1)$ | 0.0593863 | 0.0405900 | 0.103171 | 0.103171 | 0.103171 |

*Table 8-1: Background values of Series 1D (512-bit. $d_{Bm}$ is at $\tau = 200$. `fig8_1_three_axis.tsv`). weak $= (0.08, 0.04)$, base $= (0.16, 0.08)$, strong $= (0.32, 0.16)$.*

[Confirmed]

1. **Agreement of the 2 precisions**: In all 15 conditions, the difference between the 2 precisions in $R$ at $\tau = 200$ was $1 \times 10^{-16}$ or less (`series_1D` in `summary.json`). The 256-bit runs are, at $\tau = 200$, already after the precision-determined event, and $\|\mathrm{Tri}(\hat T)\|$ differed by a factor of 2 between the 2 precisions (512-bit 0.04656, 256-bit 0.09313, for $(1,0,0)$ of base). Even so, $R$ agreed.
2. **Exchange of axes**: For $(1,0,0)$ and $(0,1,0)$, $R$ was the same, and $d_{B1}$ and $d_{B2}$ were exactly exchanged (to the digits displayed; for all 3 amplitudes).
3. **Symmetric directions**: For $\frac{1}{\sqrt3}(1,1,1)$, $d_{B1} = d_{B2} = d_{B3}$. For $\frac{1}{\sqrt2}(1,1,0)$, $d_{B1} = d_{B2}$.
4. **Axes that receive no imaginary part**: For $(1,0,0)$, $d_{B2}, d_{B3}$ are equal, and their value changed with the amplitude: weak 0.003116, base 0.000570, strong 0.066812.
5. **Order of the size of $R$**: For weak and base, axis direction $>$ $(3,4,0)$ $>$ $(1,1,0)$ $>$ $(1,1,1)$. The more the imaginary part is concentrated on 1 axis, the more the background is deformed.
6. **$(1,1,0)$ stops at $\tau = 40$**: For all 3 amplitudes, $R$ at $\tau = 40$ and at $200$ agreed to 15 digits. For the other directions, $R$ increased slightly for weak and base, and decreased for strong.
7. **$(3,4,0)$ of strong**: $d_{B1}$ became negative ($-0.0267$). The value of the edge $B_1$ exceeded the value of the uniform background.

[Interpretation]

- The response accurately keeps the symmetry under exchange of the 3 axes. The exchange of axis 1 and axis 2, and the equality in directions where the 3 axes are equivalent, held exactly to the digits displayed.
- The response is not linear in the direction. For example, $d_{B1} = 0.006387$ of $(1,1,0)$ for weak is close to the mean 0.0065835 of $d_{B1}$ of $(1,0,0)$ and $(0,1,0)$, but not equal to it (the mean of the 2 values was computed on the spot).
- This paper does not read the 3 axes as directions of space. To read them so, a correspondence between the lattice of outer positions and space is needed (Section 4.4).

### 8.4 What can be said and what cannot yet be said

- **What can be said**: The response of the background keeps the symmetry under exchange of the placement directions, and is larger the more the imaginary part is concentrated on 1 axis. In the $(1,1,0)$ direction, the deformation of the background stops by $\tau = 40$.
- **What cannot yet be said**: A formula that predicts the size of the response from the direction. The reason why only $(1,1,0)$ stops early.

---

## 9. Limits of $N = 64$

### 9.1 Question and why we examined it

As stated in Section 1.1, because of the constraints of the computing resources currently available, the experiments are limited to $N = 64$, and have not reached a resolution sufficient to obtain an approximation that is flat over a wide range. This section records, from 2 aspects, where this limit appears in the results of this paper.

1. How the $N = 64$ system behaves when the amplitude is made large (the maximum amplitude of Series 1C).
2. What the saved runs with larger $N$ look like.

### 9.2 When the amplitude is made large: the maximum-amplitude condition (Figure 9-1)

![Figure 9-1: The condition with the largest amplitude and the base condition (Series 1C, 512-bit)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig9_1_large_amplitude_en.png)

| $\tau$ | `pr_tot` | $\mathrm{amp}_1$ | $\arg s_1$ (degrees) | Effective norm |
|---|---|---|---|---|
| 0 | 0.5098 | 0.3770 | 21.80 | — |
| 1 | 0.6221 | 0.4207 | 5.06 | 0.03813 |
| 2 | 0.6370 | 0.4215 | 36.28 | 0.04687 |
| 4 | 0.6846 | 0.4451 | 42.92 | 0.06037 |
| 6 | 0.6868 | 0.4802 | 80.02 | 0.06512 |
| 8 | 0.7171 | 0.8411 | 29.61 | 0.12022 |
| 10 | 0.7172 | 0.8415 | 29.21 | 0.12022 |
| 50 | 0.7175 | 0.8449 | 25.25 | 0.12022 |
| 100 | 0.7176 | 0.8459 | 23.48 | 0.12021 |
| 200 | 0.7177 | 0.8465 | 21.99 | 0.12021 |
| 400 | 0.7178 | 0.5990 | 18.89 | 0.48081 |

*Table 9-1: Course of the maximum-amplitude condition $(1.00, 0.20, 90^\circ)$ (512-bit, `fig9_1_large_amplitude.tsv`). `pr_tot` of the base condition is 0.01615 at $\tau = 10$ and 0.01614 at $\tau = 400$.*

[Confirmed]

1. The energy fraction of the added state, `pr_tot`, rose from 0.51 at $\tau = 0$ to 0.717 at $\tau = 8$, and was almost constant thereafter. The added state occupies 70% of the system.
2. The effective norm jumped to 0.1202 at $\tau = 8$. It further jumped as 0.1372 → 0.2503 → 0.4599 over $\tau = 326 \to 327 \to 328$ (0.4808 at $\tau = 400$). The latter is a precision-determined event (Section 2.8; at 256-bit, $\tau = 161$–$168$).
3. The positions that have length shrank from $16 \to 4$ positions (Table 4-5).
4. The difference between the 2 precisions at $\tau = 200$ was 0.248 in $\mathrm{amp}_1$ and $2.68^\circ$ in phase (Section 2.8). The readout of this condition depends on the precision.
5. The 5th direction of the trajectory remained at $5.2 \times 10^{-12}$ (Table 5-1).

[Interpretation]

- In the maximum-amplitude condition, the added state pushed the background aside and gathered at only 4 positions of $(A, C)$. This is considered to be a phenomenon on the same side as the move of $\varepsilon \ge 0.73$ to another state in Series 1B of Section 3.4. However, Series 1B has only a real part and this condition includes an imaginary part, so they are not treated as the same quantity.
- Because the center phase of this condition changes with the precision, it is not used as grounds for the conclusions of Sections 5–7 of this paper (it was removed from Table 6-1).

### 9.3 Saved runs with larger $N$ (Figure 9-2)

![Figure 9-2: Saved runs with different size N (earlier saved runs)](unified_engine_v2/bigexp_v0_1/runs/paper1_s3_precision_v2/figures/fig9_2_large_n_en.png)

No new runs were made. Runs saved earlier were re-read (`large_n.json`).

| $N$ | Initial value | Precision | Steps run | Number of components | Number of dominant components | Time per 1 step (seconds) |
|---|---|---|---|---|---|---|
| 64 | $O_8 \times O_8$ + seed | 512 | 500 | 8192 ($\tau \ge 10$) | $4097 \to 6992$ ($\tau = 36$) $\to 3072$ ($\tau = 45$) $\to 512$ ($\tau = 400$) | 0.036 |
| 64 | same as above | 256 | 500 | 8192 | same as above, except $1536$ ($\tau = 200$) $\to 512$ ($\tau = 300$) | 0.025 |
| 128 | $C_2 \times O_8 \times O_8$ + seed | 256 | 400 | 764 | 4 ($\tau = 10$–$400$) | 0.016 |
| 256 | $H_4 \times O_8 \times O_8$ + seed | 256 | 400 | 131072 | $102752$ ($\tau = 10$) $\to 6656$ ($\tau = 36$) $\to 512$ ($\tau \ge 45$) | 2.82 |
| 512 | analytic background of $O_8 \otimes O_8 \otimes \hat M_8$ | 256 | 2 | 32768 | 32768 | 12.3 |

*Table 9-2: Saved runs with different $N$ (`fig9_2_large_n.tsv`, `large_n.json`. "Time per 1 step" is run time ÷ number of steps, a value for the computing environment of this experiment with 10 threads). The seed is $1/10000$ at the inner $(0,1,0)$. The $N = 128$ run is the earlier benchmark `runs/repro_20261206_bench_large_N`, $N = 256$ is `runs/n256_vacuum_control_tau400`, and $N = 512$ is `runs/bench_large_N/run_N512_p256`.*

[Confirmed]

1. **How $N$ was made larger**: The saved runs with $N = 128, 256, 512$ stack 1 more layer of the product table of $C_2$ (2), $H_4$ (4), or $O_8$ (8) outside the $O_8 \times O_8$ of $N = 64$. They do not make the lattice finer.
2. **$N = 128$**: The dominant components remained 4 from $\tau = 10$ to $400$. The description of the earlier benchmark `repro_20261206_bench_large_N` calls this "confirmation of the collapse due to $\mathrm{Tri}(C_2) = 0$".
3. **$N = 256$**: The components spread to 131072, but the dominant components shrank to 512 from $\tau = 45$ onward. 512 is the same as the number of nonzero components of the background $H$ of $N = 64$.
4. **$N = 512$**: It takes 12.3 seconds per 1 step, and only 2 steps were run.
5. **Background of $N = 64$**: The step at which the dominant components become 512 was $\tau = 400$ at 512-bit and $\tau = 300$ at 256-bit. Like the step in Figure 2-2 at which only 1 pair remains ($\tau \approx 357$, $\approx 198$), it differs with the precision.

[Interpretation]

- With the way of enlarging that stacks 1 more layer of the product table outside, even at $N = 256$ the dominant structure shrank to the same size as $N = 64$. With this method, the resolution does not increase.
- For "an approximation that is flat over a wide range", a different way of enlarging that increases the number of outer positions itself (placing the same structure on a finer lattice) is considered necessary. Such an initial value has not been constructed in this paper (open issue 1 of Section 12).
- The 12.3 seconds per 1 step for $N = 512$ is a value for the computing environment of this experiment (10 threads). The estimate is about 80 minutes for $\tau = 400$ and about 14 hours for $\tau = 4{,}000$ (12.3 seconds × number of steps; it changes if the number of components changes with the content of the run). If large-scale computing resources are committed, there is a prospect that the same series as in this paper can be extended to $N = 512$ for additional tests (Section 1.1).

### 9.4 What can be said and what cannot yet be said

- **What can be said**
  - All results of this paper are for $N = 64$ (outer positions $8 \times 8 \times 8$).
  - When the amplitude is raised to $1.00$, the added state occupies 70% of the system, and the readout depends on the precision.
  - The saved runs with $N = 128, 256$ stack 1 more layer outside, and the dominant structure shrank to the same size as $N = 64$ or smaller.
- **What cannot yet be said**
  - Whether the results of Sections 3–8 of this paper hold when $N$ is made larger. In particular, whether "half of the outer positions" approaches a "hemisphere" when the number of positions is increased (open issues 1, 2).

---

## 10. Discussion

### 10.1 What was newly found

We list what was found for the first time in the experiments of this paper.

1. **A state added from outside becomes stationary without breaking the background. When it breaks, it moves discontinuously to another state** (Section 3)
   - Up to amplitude 0.72, the deformation of the background $R$ and the added state $Q$ are accommodated in a form that keeps $2Rt = Q^2$, and $\|\mathrm{Tri}(\hat T)\|$ keeps a value close to $3/64$ regardless of the amplitude.
   - At 0.73 and above, $\|\mathrm{Tri}(\hat T)\|$ jumps to a value close to $1/16$, and $R = \sqrt3\, t$. This value also does not depend on the amplitude.
   - No intermediate value was found.
2. **The added $H_4$ spreads to half of the outer positions in 1 step, and the 2 blocks pass energy to each other every step** (Section 4)
   - It spreads only to the diagonally facing $4 \times 4$ block, and never appears in the remaining half.
   - The per-position phase against the background freezes by $\tau \approx 15$.
3. **The phase becomes a meaningful quantity when read against the background of the same step** (Sections 2.6, 4.5)
   - The phase, which jumped by up to $179.8^\circ$ (base condition) in 1 step when read with a single fixed reference, becomes at most $4.32^\circ$ in the base condition (and $16.6^\circ$ even at the maximum over all 13 conditions) when read against the background, and agreed between the 2 precisions to $10^{-13}$ degrees.
   - In the earlier run `h4_asym_imag_v1` ([N2]), although the state itself differed by the same size as the components, the length and phase read against the background agreed to 15 digits (Section 6.5).
4. **The motion of the center phase is contained in 4 real directions, of which 2 directions are the main ones** (Section 5)
   - The directions from the 5th onward are smaller than the 4th by 20 digits or more.
5. **The center phase relaxes toward a constant value only when there is an imaginary part** (Sections 6, 7)
   - It is not a back-and-forth motion; the reversal of direction occurs at most 1 time for $\tau \le 4{,}000$.
   - The width of the 2-step-period alternation becomes smaller in many conditions.
   - When the imaginary part is directed outside the placed block, the phase does not move.
6. **The motion of "going to the opposite phase and returning" is a 2-step-period alternation** (Section 7.4)
   - The phase of slice 0 goes almost to the opposite phase and returns every step.
7. **The inner direction of the background is selected from the digits of the computational precision. The precision-determined event does not affect the quantities read against the background** (Sections 2.3, 2.8)
   - The difference grows by roughly 3 times ($\log_{10} 3$ digits) every step. The step of that event shifts by about 160 steps for a precision difference of 256 bits.
8. **The response of the background keeps the symmetry under exchange of the placement directions** (Section 8)

### 10.2 What was found about the way of reading

Many of the results of this paper were obtained by changing the way of reading. We summarize the main points as findings on method.

- The inner $2 \times 2$ block of the background has the form $\alpha I + \beta J$, and its angle rotates from step to step. When read with a single fixed reference, this rotation mixes into the length and the phase (Figure 4-1).
- When the references are made 2, $W$ and $W_J$, a length that does not depend on the inner angle can be read (Eq. (13)).
- When the product with the background of the same step is taken, the overall phase cancels, and the phase relative to the background can be read (Eq. (14)). By Eq. (2), a difference in the overall phase grows by 3 times every step, so without this cancellation, the difference in the digits of precision dominates the readout within a few hundred steps.
- This way of reading is also consistent with the idea [Res] of reading an observed object not alone but in relation to a reference (a counterpart). The center phase of this paper was defined as a quantity relative to the counterpart that is the background.
- "The freezing of the per-position relative phase (claim C4, width less than $5 \times 10^{-4}$ degrees for $\tau = 10$–$400$)" confirmed in Section 4.5 and "the relaxation of the slice center phase $\arg s_1$ (claim C6, $-1.53^\circ$ in the base condition and at most $-10.46^\circ$ at strong amplitude over the even steps of $\tau = 10 \to 400$)" confirmed in Section 6 do not contradict each other, because the reference of the readout differs. The former is a relative phase difference referred to **the phase of the local background component at the same position**, whereas the latter reads the phase of the weighted sum $q_m$ over the whole slice of the placed block ($A, C < 4$) against **the uniform background references $g, g_J$**. [Interpretation, unverified] It is possible that the change with the steps of the per-position amplitude ratios within the placed block and of the ratio of the 2 background edges moves the weighted mean phase of the whole slice (the per-position decomposition is open issue 13).

### 10.3 What per-step norm normalization had been losing, and its influence on experiments and observations (comprehensive connection from [Err] and [R1])

In this research, all of the 33 existing papers were retested with the unified multiprecision engine `tri_bigexp_mp_engine` without per-step norm normalization [Err], and the wide range of numerical experiments of this paper (4 series, 65 conditions, 142 runs in total) were also all executed on the same normalization-free engine. The information that the conventional float64 + per-step norm normalization had been losing, and how it had affected the conventional interpretations and the observations of this paper, are organized into the following 5 layers.

1. **Elimination of false phase transitions, false collapses, and false disconnections due to computational aliases (the 8 types of [Err] and the separation made in this paper)**
   - With the conventional float64 + per-step norm division, rounding errors, underflow, errors of square roots and divisions, code fallback values ($\mathrm{tr} < 10^{-20} \to I/4$, etc.), and SVD rounding leakage were amplified by the degree-3 iteration, and computational aliases such as the horizon entanglement disconnection (Part 6: in fact $\mathrm{purity} = 1, S = 2\sqrt{2}$ are maintained), the unmodified Case 2 thawed phase (Rapid Report K: in fact not thawed through 20,000 steps), the $\kappa = 0.763$ rounding-floor boundary (Part 8), the 2.08-fold resonance jump of the full 64D (Part 9), and the $S_{16}$ step 36 self-destruction and the $O_8$ real drop to 8 cells (in fact a 336:112 split) were mistaken for physical phenomena [Err].
   - In this paper as well, by abolishing per-step norm normalization and applying the 256/512-bit two-precision comparison to all 4 series, we identified that "the $45^\circ$ lock at $\tau = 340$ and the jump of $\|\mathrm{Tri}\|$ by a factor of 2", which had been read as a phenomenon in [N2], is a precision-determined event ($\tau \approx 170$ at 256-bit, $\tau \approx 330$ at 512-bit), and could clearly separate it from the precision-independent physical and geometric observed quantities (Sections 2.8, 7.7).

2. **Loss and recovery of the global scale factor $E(\tau)$, the degree-3 Green's function, and the critical escape radius $R_{\mathrm{crit}}$**
   - The triangle-loop product is a homogeneous map of degree 3, and the raw trajectory $T_\tau^{\mathrm{raw}} = 2^{E(\tau)} M_\tau$ grows and decays according to $\log_2 \|T_\tau^{\mathrm{raw}}\| = 3^\tau (\log_2 \|T_0^{\mathrm{raw}}\| + \sum_{m=1}^\tau \sigma(m)/3^m)$ [R1]. Here $\sigma(m) = \log_2 \|\mathrm{Tri}(\hat T_{m-1})\|$, and the critical escape radius is given by $R_{\mathrm{crit}} = \|\mathrm{Tri}(\hat T)\|^{-1/2}$. The old method of dividing by the norm every step discarded, every step, this cumulative binary exponent $E(\tau)$ (in the base condition of Series 1C of this paper, 0, 17, 160, 319, 636 bits at $\tau = 0, 10, 100, 200, 400$, and 6,341 bits at $\tau = 4{,}000$) and the absolute scale of the critical radius.
   - By abolishing the normalization, the per-phase values of the raw scale invariant $\|\mathrm{Tri}(\hat T)\|$ and of $R_{\mathrm{crit}}$, which do not depend on phase or basis, became observable. The correspondence in the $N = 64$ system is as follows (note that the measured values of Series 1B of this paper become stationary at 512-bit at values close to $3/64$ and $1/16$ to 6 digits, but a relative difference of about $3.4 \times 10^{-7}$ remains, and whether they are exact rational values is unverified):

| State / phase | $\|\mathrm{Tri}(\hat T)\|$ | Critical escape radius $R_{\mathrm{crit}}$ | Source / correspondence in this paper |
|---|---|---|---|
| Initial $O_8 \otimes O_8$ | $9/1024 \approx 0.008789$ | $32/3 \approx 10.6667$ | [R1] |
| Background vacuum $H$; 1B of this paper ($\varepsilon \le 0.72$) | a value close to $3/64 = 0.046875$ to 6 digits (measured 0.046874984236) | $8/\sqrt{3} = 4.61880215$ (measured $4.61880293$) | [R1]; Section 3.4 of this paper |
| 1B of this paper after the strong-coupling transition ($\varepsilon \ge 0.73$) | a value close to $1/16 = 0.0625$ to 6 digits (measured 0.062499978982) | $4$ (measured $4.00000067$) | Section 3.4 of this paper ($R/t = \sqrt{3}$ agrees to 15 digits) |
| Critical collapse phase (`P4` $\varepsilon \ge 0.275$); `C2` condensed phase | $1/2 = 0.5$ | $\sqrt{2} \approx 1.4142$ | [R1] |
| Rank-1 monopole | $1$ | $1$ | [R1] |

   - The discontinuous jump of $\|\mathrm{Tri}(\hat T)\|$ that occurred over $\varepsilon = 0.72 \to 0.73$ in Series 1B of this paper corresponds, when rewritten with the critical escape radius $R_{\mathrm{crit}} = \|\mathrm{Tri}(\hat T)\|^{-1/2}$, to a jump from $4.61880293$ to $4.00000067$.

3. **Avoiding truncation of the suppressed sector ([Err, R1]) and of the non-dominant sector of this paper (`nz > dom`)**
   - As a distinction of terms, this paper calls the decayed region that has been analyzed in [Err] and [R1] down to the tropical eigen-hierarchy and the internal Bell states the "suppressed sector", and the decayed region for which this paper confirmed only the number of nonzero components `nz > dom` and the minimum exponent the "non-dominant sector".
   - With the conventional float64 + per-step normalization, components that had decayed below the smallest subnormal number $2^{-1074}$ (smallest normal number $2^{-1022}$) relative to the mainstream were all truncated to 0.0, and this was misread as "the far region of space has vanished" or "causality has been cut" [Err]. However, under the unlimited exponent the components have not vanished, and the unpublished internal examination [R1] reports that all 64 edges (`nz = 576`) of the `P4` critical collapse phase ($\tau = 60$, 512-bit) keep the exact hierarchy `0 : -E : -2E` of 1 center edge, 21 radial edges, and 42 Fano tangent edges (spread 0 bits, tropical eigenvalue $\lambda_{\mathrm{trop}} = 2$), and that maximally entangled Bell states (singular values $[1/\sqrt{2}, 1/\sqrt{2}, 0, 0]$) remain intact even inside the 42 edges that have sunk to $2^{-4.54\times 10^{17}}$.
   - A similar non-dominant survival was recorded in the experiments of this paper as well. In Series 1B at $\varepsilon \ge 0.73$, the dominant components degenerate to `dom = 256` (16 of the 64 edges), and the minimum of the remaining 48 edges appears as `0.000e+00` in the float64 readout, but inside the 512-bit unlimited-exponent engine `nz = 768` is maintained, and the 512 non-dominant components (including the 384 components of the 48 low edges of the background and the non-dominant components on the added side) survive as nonzero (the binary exponent of the smallest component at $\varepsilon = 0.73, \tau = 100$ is about $-4.8 \times 10^{26}$, a size that cannot be represented in double precision). In `R1_eps0.32` of Series 1A as well, `nz = 576` is kept against `dom = 16` throughout $\tau = 10, 40, 200$ (the binary exponent of the smallest component is about $-1.8 \times 10^{12}$ at $\tau = 40$ and about $-2.6 \times 10^{60}$ at $\tau = 200$). By abolishing per-step normalization and double precision, it became possible to distinguish strictly between the "true zeros" due to the algebraic structure of the product table (the 32 outer positions that never appear in 1C) and the "non-dominant sector (`nz > dom`)" that has sunk to an extremely small scale.

4. **Relation to the basic information for harmonic identification, winding number, and readout of spacetime $(x, y, z, t)$ (rapidity, logarithmic scale, clock)**
   - The fundamental motivation for abolishing per-step norm normalization lies in the possibility that the per-step division by `||P||` had been discarding "the very basic information needed for harmonic identification, winding number, and the readout of spacetime $(x, y, z, t)$ (rapidity, logarithmic scale, clock)", such as the logarithmic scale history $E(\tau)$ and the exponent ratios between components (Motivation, Section 1.1, [N1]).
   - What was confirmed in this paper and what is unresolved are clearly separated. In the single-state addition of this paper (1C), by saving $E(\tau)$ and the raw scale at all steps with the normalization-free engine and then performing the relative readout against the background of the same step (Eqs. (12)–(14)), we established that **the winding number can be read uniquely** (at most $4.32^\circ$ per 1 step in the base condition, at most $16.6^\circ$ over all conditions), and that the motion of the center phase is a relaxation in 4 directions (2 main directions + 2 minor directions). On the other hand, a procedure for reading out the cumulative exponent $E(\tau)$ or the exponent differences of the suppressed sector directly as "clock, rapidity, spatial distance", and the behavior for harmonic series (Report 2), for the phase difference of 2 states (Report 3), and at high resolution ($N = 512$, open issue 1), are unresolved within the scope of this paper, and are handed over to the following Report 2, Report 3, and the $N = 512$ extension experiment.

5. **Separation of the normalization-free run system from the unitization and background-relative reading at the readout stage**
   - The design principle of this paper is to remove norm division completely from the time evolution (the iteration of $\mathrm{Tri}$) (saving $E(\tau)$ and the effective norm at all steps in `trajectory.tsv`), and, as stated explicitly in Section 2.7, to apply explicit unitization and the background ratio (Eqs. (12)–(14)) **only at the readout stage**. In this way, while avoiding the 8 types of computational aliases identified by [Err] and the truncation of the suppressed sector to zero, we cancelled the influence of the inner rotation of the background and of the selection by the digits of precision (Sections 2.3, 2.8), and could compare and record a wide range of numerical experiments, 4 series and 65 conditions, on the same basis.

### 10.4 Comparison with earlier expectations and prior papers

The expectations of Section 1.9 and the results of related prior papers were compared with the results of this paper. The prior papers were not taken as premises, but were treated as comparison targets.

| # | Earlier expectation / report | Source | Result of this paper | Verdict |
|---|---|---|---|---|
| 1 | The base wave is localized covering a hemisphere (width $\pi$) around the center phase | [N1] Section 1.4 | Of the 64 outer positions $(A, C)$, it covers exactly half, 32 positions. It has not been confirmed as a width of angle on $S^3$ | Agrees in the number of positions. Undetermined in the sense of angle |
| 2 | The phase $\theta_0$ of the base wave becomes the center phase as it is | [N1] Section 1.2 | When read as a phase relative to the background, the placed phase is read to $7 \times 10^{-15}$ degrees. It cannot be read as an absolute phase with a fixed reference | Agrees as a relative quantity (revised) |
| 3 | In $\mathbb{H}$, the center phase is the pair of $\theta_0$ and an imaginary axis $\mathbf n \in S^2$ | [N1] Section 2.2 | The motion is contained in 4 real directions, 2 main directions + 2 minor directions | Possibly consistent. Undetermined |
| 4 | The winding number cannot be read from 1 number | [N1] Section 3.1 | When read against the background, the change per 1 step is at most $4.32^\circ$ in the base condition (at most $16.6^\circ$ over all conditions), and the winding number can be read uniquely. That it could not be read was due to the fixed-reference way of reading | Not possible with a single fixed reference. Resolved by continuous tracking against the background |
| 5 | With an asymmetric imaginary part, the motion is not an equally spaced back-and-forth, and turns back 1 time at $\tau = 280$ | [N2] Section 2.1 | That it is not an equally spaced back-and-forth agrees. What lies at $\tau \approx 274$ is a minimum of the ratio of the 2 background edges, and the center phase does not turn back. The reversal of direction of the center phase is at $\tau \approx 67$ (base), a different step | Difference |
| 6 | Locks at $45^\circ$ at $\tau = 340$, and $\|\mathrm{Tri}\|$ becomes 2 times | [N2] Section 2.1 | A precision-determined event ($\tau \approx 170$ at 256-bit, $\approx 330$ at 512-bit). Not related to the center phase | Difference (withdrawn as a phenomenon) |
| 7 | Thereafter it decelerates as a power of $1/(\tau + \tau_0)$ | [N2] Section 2.1 | Deceleration is confirmed. However, there is also a type that accelerates and then decelerates. No functional form was fitted | Partial agreement |
| 8 | The base wave is accompanied by an image of opposite sign on the $180^\circ$ opposite side, and appears to turn back through interaction with its own image (antipodal alias hypothesis) | [N2] Section 2.2 | The alternation of slice 0 by almost $180^\circ$ every step was observed. Whether it is "interaction with its own image" was not examined | Undetermined |
| 9 | The way localization remains is sorted by the 4 Hurwitz stages | [S6] | Even when added from outside, $R_1$ is diluted, and $C_2$, $H_4$, $O_8$ remain in the placed range at fractions 1/4, 1/2, 1. That the way of remaining differs by stage agrees | Agrees (the way of placing differs) |
| 10 | $C_2$ vanishes in 1 step, and $H_4$, $O_8$ have period 2 | [S1] (core survives in [Err]) | $C_2$ of this paper, when added into the background, does not vanish and remains with `in_sub` of about 0.25. Period 2 is also seen in this paper in the per-position length and the ratio of the background | The system differs ([S1] is self-interaction without a background). Period 2 agrees |
| 11 | Raising the amplitude causes a collapse at a critical point | [S5] (the critical collapse interval survives in [Err]) | In Series 1B, a discontinuous transition between 0.72 and 0.73 | Not treated as the same quantity because the way of placing differs. The kind of phenomenon agrees |
| 12 | A probe placed on the background is dressed (with surrounding components) | [S2] (survives in [Err]) | The added state spreads to the diagonal block in 1 step and changes the ratio of the 2 background edges | The quantities compared differ. The correspondence is not yet organized |
| 13 | A concern that adding a state from outside would break a system sensitive to initial values | Section 1.1 | It does not break up to amplitude 0.72 | The concern did not materialize (more stable than expected) |

*Table 10-1: Comparison with earlier expectations and reports*

### 10.5 Positioning of the results

This paper is an observation paper that does not reinterpret anything as spacetime or particles (Section 1.8). In the light of the working hypothesis of this research (Section 1.5), the results of this paper are positioned as follows.

- Regarding "the possibility of reading the intermediate trajectory every step", the trajectory of the center phase of 1 state could be read every step, with an accuracy at which the 2 precisions agree. The winding number could also be read uniquely.
- On the other hand, the "position" of the added state was determined in 1 step and did not move thereafter. What moved was only the phase against the background (the argument of the slice). Within the scope of this paper, no trajectory in which the state moves over the outer positions was observed.
- That the motion of the center phase stops by relaxation, and that it does not move when the imaginary part is directed to a block outside, serve as criteria for deciding what should be compared in Paper 2 (addition of harmonics) and Paper 3 (phase difference of 2 states).

### 10.6 What this paper reached with respect to the motivation of the introduction

The motivation and problem awareness of this research stated in Section 1.1 are divided into elements, and what this paper reached is matched to each.

| Element of the motivation / problem awareness | What this paper reached | Section |
|---|---|---|
| Merely letting a highly symmetric set of octonions self-interact produces complex structure | The background $H$ arises from $O_8 \times O_8$ and a seed by self-interaction alone. However, its inner direction was selected from the difference in the digits of the computational precision | 2.3 |
| In the early low-precision numerical experiments, there were cases in which computational aliases were mistaken for physics | All results of this paper were checked with the 2 precisions of 256-bit and 512-bit. "The $45^\circ$ lock at $\tau = 340$", read as a phenomenon in [N2], was a precision-determined event. Only quantities that do not depend on the precision (the center phase and length read against the background) were used for the conclusions | 2.8, 7.7 |
| Re-verified with a high-precision computing system that abolished per-step norm normalization, and corrected and cancelled existing papers | This paper is the first observation that uses, as it is, the normalization-free, unlimited-exponent engine of [Err] (which cancelled 5 papers). The cancelled papers are not used as grounds, and the cumulative exponent $E(\tau)$, the critical escape radius $R_{\mathrm{crit}}$, and the non-dominant sector (`nz > dom`), which had been discarded by per-step normalization, were explicitly recorded | 1.3, 2.7, 10.3, 14 |
| No method has been found to read out spacetime $(x, y, z, t)$ and particles from the structure | This paper does not reinterpret anything as spacetime or particles. As the stage before that, it confirmed which quantities of a state added from outside can be read independently of the precision: the phase and length read against the background, and the number of positions | 4.5, 13 |
| The approach of reading out from the state itself alone had limits | When the state itself is read with a single fixed reference, the inner angle of the background mixes in, and the phase jumped by up to $179.8^\circ$ (base condition) in 1 step. When read against the counterpart that is the background, it was at most $4.32^\circ$ in the base condition (at most $16.6^\circ$ over all conditions), and the winding number could be read uniquely | 2.6, 4.5, 7.3 |
| Relaxed the constraint and took the experimental method of adding a state from outside and tracking its motion | 65 ways of adding (4 series; 130 runs at 2 precisions and 10 long runs) were tracked every step or at key points. The added state spread to half of the outer positions in 1 step, the positions did not move thereafter, and the phase relaxed toward a constant value only when there was an imaginary part | 3–8 |
| Because the system is sensitive to initial values, there was a concern that an addition from outside would destroy the system | The sensitivity to initial values was confirmed in this paper as well. The difference in the digits of precision grows by about 3 times every step, and the difference of $2^{-61}$ from the run of [N2] became the size of the components at $\tau \approx 40$ | 2.3, 6.5 |
| The system was more stable than expected | The background did not break up to amplitude 0.72, and $\|\mathrm{Tri}(\hat T)\|$ kept a value close to $3/64$ to 6 digits regardless of the amplitude. $H_4$ became stationary keeping half of the placed shape. At 0.73 and above, it did not break but moved discontinuously to another stable state ($\|\mathrm{Tri}(\hat T)\| \approx 1/16$, $R = \sqrt{3}\, t$) | 3 |
| Because of the constraints of computing resources, the experiments are limited to $N = 64$ | All results of this paper are for $N = 64$. The saved $N = 128, 256$ stack 1 layer outside and did not raise the resolution | 9 |
| The resolution is insufficient and the approximation is not flat over a wide range | "A wave covering a hemisphere" can be confirmed at $N = 64$ only as half (32 positions) of the 64 outer positions. Whether it is a hemisphere on $S^3$, and whether the center phase is $S^1$ or $S^3$, also cannot be decided at this resolution | 4.4, 5.4 |
| Up to about $N = 512$ is considered as a target of additional tests with large-scale computers | In the computing environment of this experiment (10 threads), $N = 512$ takes 12.3 seconds per 1 step. Running the series of this paper up to $\tau = 400$ takes about 80 minutes for 1 condition. Including the construction of an initial value that makes the lattice finer, this was made open issue 1 | 9.3, 12 |

*Table 10-2: What this paper reached with respect to the motivation of the introduction*

---

## 11. Falsifiability analysis

We write what would have to be observed to show that the claims of this paper (Table 0) are wrong. We also separate the checks already performed in this paper from the checks not yet performed.

### 11.1 Conditions of falsification for each claim

| Claim | Observation that would falsify it | Checks performed in this paper | Checks not yet performed |
|---|---|---|---|
| C1 (does not break up to 0.72, moves discontinuously at 0.73) | The values disagree between the 2 precisions, or between $\tau = 40$ and $100$. An intermediate value appears between 0.72–0.73 | 2 precisions (difference 0), $\tau = 40$ and $100$ (difference $\le 2.9 \times 10^{-16}$), 25 points | Subdivision of 0.72–0.73. 1024-bit. $\tau > 100$ |
| C2 ($H_4$ is fixed at 0.707107 and 0.5) | The value changes with the amplitude. Disagreement between the 2 precisions | 3 amplitudes, 2 precisions, $\tau = 10, 40, 200$ | Amplitudes above 0.32. $\tau > 200$ |
| C3 (spreads to half of the outer positions) | The number of positions changes continuously with the condition. The fraction of the new block departs from 0.5 | 13 conditions, every step for $\tau \le 400$, identical arrays in the production run and the reproduction test | Per-position readout for $\tau > 400$. The case where the pair of the background is $\{4,5\}$ |
| C4 (freezing of the per-position phase) | The width grows in a long run | $\tau = 10$–$400$, 13 conditions | Per-position readout at $\tau = 4{,}000$ (per-position records were not taken in the long runs) |
| C5 (the motion is contained in 4 directions) | The fraction from the 5th onward grows without keeping the gap from the 4th | 13 conditions, in 2 ways: slices and all positions | $\tau > 400$. The case of larger $N$ |
| C6 (relaxation, mirror image for $\pm 90^\circ$) | $\pm 90^\circ$ are not mirror images. It keeps advancing uniformly in a long run | 13 conditions, $\tau = 4{,}000$ for 5 conditions, 2 precisions | $\tau > 4{,}000$ for weak amplitude (it is still moving) |
| C7 (at most $16.6^\circ$ per 1 step, the back-and-forth is a 2-step period) | A condition is found in which the change per 1 step approaches $180^\circ$. A motion that advances slowly and returns at the opposite phase is found | 13 conditions, $\tau \le 4{,}000$ | Between amplitudes 0.32–1.00. Subdivision of $\phi_0$ |
| C8 (the lock at $\tau = 340$ is an event of precision) | The step of the jump does not depend on the precision. The center phase disagrees between the 2 precisions before and after the event | The step of the jump shifts by about 160 steps between the 2 precisions. The center phase agrees | Confirmation of whether it shifts later by about 320 steps at 1024-bit |
| C9 (the direction of the background is selected from the digits of precision) | The same pair remains at the 2 precisions | Rerun of the background at 2 precisions | 1024-bit. The case where the size of the seed is changed |
| C10 (the state difference of the earlier run `h4_asym_imag_v1` grows, but the readout against the background agrees) | The growth departs greatly from 3 times every step. The pattern of the per-position phase changes | The state difference at 5 steps, the agreement of the readout at $\tau = 200$ | Component-by-component confirmation of whether the ratio of the states is only an overall phase |

*Table 11-1: Conditions of falsification for each claim*

### 11.2 Possibilities of falsification that concern the results as a whole

1. **Normalization at readout**: Before the readout, the state is rescaled to norm 1 (Section 2.7). The center phase does not depend on this, but the length and the fractions do. The size before normalization is kept in `trajectory.tsv`, so this can be checked.
2. **Choice of the background**: The background was made from the $\{2,3\}$ pair of the 512-bit run. Whether the same results are obtained with a background made from the $\{4,5\}$ pair of the 256-bit run has not been checked (open issue 6). If the results change with the choice of the pair, the conclusions of this paper are limited to "with this background".
3. **Values after the precision-determined event**: This paper does not use the values after the event as grounds, except for the center phase and the length (Section 2.8). Whether the center phase and the length also take the same values at 1024-bit has not been checked.
4. **$N = 64$**: All results of this paper are for $N = 64$. Even if the results change when $N$ is made larger, the observations of this paper themselves do not become wrong. However, the interpretation that reads "half of the positions" as a "hemisphere" (Section 4.4) does not hold unless the ratio of the number of positions is kept when $N$ is made larger.
5. **Specificity of the initial values**: The results of this paper hold for the specific initial values of Section 2.5. No claim is made about general initial values.

### 11.3 Falsification of the interpretations of this paper

Of what was written as [Interpretation], we list those that are in a falsifiable form.

- "The value of `in_sub` is the number of placed positions ÷ the number of positions spread to" (Section 3.3): wrong if the ratio is not kept when $N$ or the stage is changed.
- "For the center phase to move, the imaginary part must be at the same positions as the real part and mix with it" (Section 6.5): wrong if an example is found in which the phase moves even when the imaginary part is placed in a block outside.
- "The difference between B of the earlier run `h4_asym_imag_v1` and the base condition of this paper is a difference of the kind that the readout cancels" (Section 6.5): if the component-by-component ratio cannot be expressed by 1 overall phase, at least the reading "only an overall phase" is wrong.
- "The alternation of slice 0 is a half-period offset between the alternation of the added state and that of the background" (Section 7.4): wrong if the phases of the background and of slice 0 are read separately and the offset is not a half period.

---

## 12. Open issues

We list, with numbers, what could not be answered in this paper and what should be examined next. "Open issue $n$" in the text refers to these numbers.

1. **Making $N$ larger**
   - Construct an initial value that increases the number of outer positions itself (placing the same structure on a finer lattice), and run it up to about $N = 512$. The saved $N = 128, 256$ of this paper stack 1 more layer outside and did not raise the resolution (Section 9.3).
   - A large-scale computer is needed (at $N = 512$, 12.3 seconds per 1 step in the computing environment of this experiment with 10 threads).
2. **Correspondence between "half of the positions" and "a hemisphere of $S^3$"**
   - Construct a correspondence between the outer positions $(A, C)$ and angles on $S^3$, and examine which range of $S^3$ the 32 positions correspond to.
3. **Dimension of the center phase ($S^1$ or $S^3$)**
   - How the amplitude of the 2 minor directions (Section 5.3) changes with the amplitude, the steps, and $N$.
   - Whether the 2 minor directions can be read as a rotation of the imaginary axis $\mathbf n \in S^2$ of the quaternions.
4. **Content of the precision-determined event**
   - The mechanism by which the effective norm jumps by a factor of 2 (4). It cannot be explained by the overall phase alone (Section 2.8).
   - Whether the step of the jump shifts later by about 320 steps at 1024-bit.
5. **Formula for the motion of the center phase**
   - A formula that predicts the direction and amount of motion and the value at which it stops from the initial values $(\varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}, \phi_0)$.
   - The functional form of the deceleration (including $1/(\tau + \tau_0)$ of [N2]).
   - The motion for $\tau > 4{,}000$ at weak amplitude.
6. **Equivalence of the 3 pairs of the background**
   - Make a background from the $\{4, 5\}$ pair that remained in the 256-bit run, and check whether the results of this paper remain unchanged.
7. **The transition between 0.72 and 0.73**
   - Subdivision of its position, and the properties of the state moved to ($\|\mathrm{Tri}\| \approx 1/16$, $R = \sqrt3\, t$, only 16 of the 64 edges are high).
8. **The 2-step period and the half-period offset of slice 0**
   - Read separately the phases of the 2-step-period alternation of the background and of the added state.
   - Compare with the antipodal alias hypothesis of [N2].
9. **Why $H_4$ stops at half, and why the diagonal block is selected**
   - Examine algebraically how the block of $H_4$ is connected to the diagonal block within the product table of $O_8$.
10. **Formula for the response of the background** (Section 8)
    - A formula that predicts $d_{Bm}$ and $R$ from the placement direction $\boldsymbol v$. The reason why only $(1,1,0)$ stops at $\tau = 40$.
11. **Content of the difference in state between B of the earlier run `h4_asym_imag_v1` and the base condition of this paper**
    - Take the component-by-component ratio, and check whether it can be expressed by 1 overall phase.
12. **Connection to Paper 2 and Paper 3**
    - How "the spreading to half", "the freezing of the phase", and "the relaxation of the center phase" of this paper change when harmonics are added (Paper 2) and when 2 states are added with a phase difference (Paper 3).
13. **Per-position decomposition of the per-position phase freezing and the motion of the slice center phase**
    - Decompose, position by position, the amplitude and phase with which each position in the placed block ($A, C < 4$) contributes to the composite complex number $s_1$, and identify quantitatively the mechanism by which $\arg s_1$ moves under the local phase freezing (Section 4.5).

---

## 13. What this paper cannot say

The following cannot be said from the results of this paper. To avoid misreading, we write them together.

1. **Spacetime and particles**: This paper does not read the outer positions as space, does not read the 3 axes of the background as the 3 directions of space, and does not read the motion of the center phase as the motion of a particle. In accordance with the policy of Section 1.8, the behavior was recorded before such interpretation.
2. **$\tau$ is not time**: $\tau$ is the number of times the map has been applied. "Fast", "slow", and "relaxation" are expressions counted in the number of steps. The variable $t$ of the measurement script (the length of the uniform part of the background) is also not time.
3. **"Motion"**: When this paper says that the center phase "moves", it means that the argument of the slice changes. It does not mean that the state moves over the outer positions.
4. **$S^1$ or $S^3$**: Not decided (Section 5).
5. **"Hemisphere"**: What was confirmed is "half of the outer positions", not a hemisphere on $S^3$ (Section 4.4).
6. **Other than $N = 64$**: The results of this paper cannot be extended to the case of larger $N$ (Section 9).
7. **Values after the precision-determined event**: Quantities other than the center phase and the length (the effective norm, the fraction of the imaginary part, etc.) are, after the event, determined by the computational precision. They cannot be treated as physical quantities (Section 2.8).
8. **The maximum-amplitude condition**: The center phase of $(1.00, 0.20, 90^\circ)$ depends on the precision, so it is not used as grounds for the conclusions (Section 9.2).
9. **The state of the earlier run `h4_asym_imag_v1` ([N2])**: It cannot be used in place of the state of the base condition of this paper. Only the quantities read against the background may be compared (Section 6.5).
10. **General initial values**: The results of this paper are a record of what holds for the specific initial values of Section 2.5. They are not a theorem about general initial values.
11. **Mechanism**: This paper does not derive the mechanism of the observed properties (not breaking, the spreading to half, the relaxation, the 2-step period). The readings written as [Interpretation] are all unverified hypotheses.

---

## 14. Cited works and their relation to this paper

The works cited in this paper are grouped by their relation to this paper.

- **Basis**: works used as the run system and method of this paper.
- **Theory used**: works whose mathematical results were used in constructing the initial values of this paper.
- **Comparison target**: works against which the results of this paper were checked. They are not premises.
- **Relation noticed afterwards**: works whose relation to the results we noticed after the experiments of this paper had been designed. They are not used as grounds for the results of this paper.
- **Not used as grounds**: works that are withdrawn or need revision. Only the fact of withdrawal is stated, citing [Err].

| Work | Relation | Where in this paper and for what it was used |
|---|---|---|
| [Err] | Basis | The run system (engine `tri_bigexp_mp_engine`), the run that is the source of background $H$, and the verdicts on the 33 papers (Sections 1.3, 2.1, 2.3). Type 8 of the ledger is the same fact as Figure 2-2 (Section 2.3) |
| [E1] Arb, [E2] MPFR | Basis (design reference) | The engine's design of holding the significand and the unlimited exponent separately (Section 2.1) |
| [E3] GMP | Basis | The engine's multiprecision arithmetic (Section 2.1) |
| [E4] Liao (CNS) | Basis (method) | The method of running the same initial value at 2 precisions and trusting only the range where they agree (Section 2.8) |
| [E5] Bailey–Barrio–Borwein | Basis (method) | The idea of verification of dynamical systems by high-precision computation (Section 2.8) |
| [E6] Goldberg | Basis (fundamentals) | Fundamentals of float64 rounding. Explanation of the cause of the misidentifications in the 33 papers (Section 2.8) |
| [E8] Hurwitz | Theory used | That normed division algebras exist only in dimensions 1, 2, 4, 8. The grounds for choosing the 4 stages $R_1, C_2, H_4, O_8$ (Section 2.4) |
| [E9] Baez | Theory used | The octonion multiplication table $O_8$ and its subalgebras (Sections 2.3, 2.4) |
| [S6] | Comparison target | The selection among the Hurwitz 4 stages (Section 1.2, Section 3.7, item 9 of Table 10-1) |
| [RB] | Comparison target | That the triangle-loop product differs from other cubic (degree-3) self-contractions (Section 1.2) |
| [Res] | Reference only (a consistent way of thinking. Outside the 33-paper audit of [Err]) | The viewpoint of reading the observed object not alone but in relation to a reference (a counterpart) (Sections 4.5, 10.2) |
| [R1] | Comparison target (unpublished internal examination report) | The mathematical structure of the terms discarded by per-step norm normalization ($R_{\mathrm{crit}}$, the tropical hierarchy `0:-E:-2E`, preservation of the Bell state; Sections 1.1, 10.3) |
| [S1] | Comparison target (only the core that survived in [Err]) | That $C_2$ vanishes, and period 2 (item 10 of Table 10-1) |
| [S2] | Comparison target (only the part that survived in [Err]) | The dressing of the probe (item 12 of Table 10-1) |
| [S5] | Comparison target (only the part that survived in [Err]) | The collapse when the amplitude is raised (item 11 of Table 10-1) |
| [N1] | Comparison target (unpublished thought-experiment memo) | A wave covering a hemisphere, the center phase, the winding number (Section 1.9, Sections 4–7, items 1–4 of Table 10-1) |
| [N2] | Comparison target (unpublished thought-experiment memo) | The turn-back at $\tau = 280$, the lock at $\tau = 340$, the deceleration, the antipodal-alias hypothesis (Section 1.9, Sections 6–7, items 5–8 of Table 10-1) |
| [E7] Gentili–Prezelj–Vlacci | Relation noticed afterwards | A work that continues the quaternionic and octonionic logarithm along curves and defines the winding number. It can serve as a clue when the questions of Section 5 of this paper (whether $S^3$) and Section 7 (the winding number) are asked again with quaternion values instead of the complex numbers of the slices |
| [E10] Cho–Yang | Relation noticed afterwards | A work on the windings of octonion-valued processes. It can become a comparison target when the winding number of the center phase of this paper is treated as a trajectory of octonion values |
| Part II, III, V, VI, Rapid Report K | Not used as grounds (fully cancelled) | Only the fact of withdrawal is stated, citing [Err] (Sections 1.3, 1.4) |
| [Syn] (self re-review of 18 papers) | Not used as grounds (needs revision) | Not cited. Because the review before v2.0 had overlooked the float64 aliases, [Err] was used as the grounds |

*Table 14-1: Cited works and their relation to this paper*

---

## 15. What is needed for reproduction

### 15.1 Programs

The working folder is `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/`.

| Role | File | sha256 (first 16 digits) | Change |
|---|---|---|---|
| Engine (executable) | `tri_bigexp_mp_engine` | `550aab2c8f652579` | As in [Err], no change |
| Engine (source) | `tri_bigexp_mp_engine.cpp` | `41ed46647c1e2b53` | No change |
| Measurement script rev 5 (creation of initial values, runs, readout) | `run_paper1_s3_localization_precision_20261207.py` | `04d32f18875d7b46` | In rev 2–5 only records of the readout were added (Section 2.9) |
| Reproduction test | `test_repro_paper1_rev3_vs_v1_20261207.py` | `53e22ae2020e649b` | New |
| Additional readouts (rerun of the background, initial placement, spread of the trajectory, the earlier run `h4_asym_imag_v1`, large $N$, per-position reproduction) | `readout_paper1_supplement_20261207.py` | `79483ef0ea8a35ea` | New |
| The 23 figures and the `.tsv` of each figure | `plot_paper1_figures_20261207.py` | `673886cfc6ca2fbc` | New |
| Ledger of self-citations | `make_paper1_selfcitation_ledger_20261207.py` | `75db2a94f74e217b` | New |
| The earlier run `h4_asym_imag_v1` ([N2], re-read in Section 6.5) | `run_and_analyze_h4_asym_imag.py` | `633cf8c6c54c8d7d` | No change |
| The earlier benchmark at large $N$ (Section 9.3) | `bench_large_N_and_i1_pretest_20261206.py` | `e834f333b468f3f4` | No change |
| The earlier run at $N = 256$ (Section 9.3) | `run_and_analyze_n256_vacuum_control.py` | `9d7d5118af224fb7` | No change |
| Initial value for $N = 256$ | `build_n256_init.py` | `4d9cf4a7218f7b3f` | No change |

*Table 15-1: List of programs*

The inputs, outputs, sha256 of the program, and execution environment of each readout are kept in `runs/paper1_readouts_v1/manifest_<名前>.json`.

### 15.2 Procedure

```bash
cd 次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1
/usr/bin/python3 -B run_paper1_s3_localization_precision_20261207.py --series all      # runs and measurement -> runs/paper1_s3_precision_v2/ (about 10 minutes)
/usr/bin/python3 -B test_repro_paper1_rev3_vs_v1_20261207.py --series 1A 1B 1C 1D      # reproduction test against v1 (about 10 minutes)
/usr/bin/python3 -B readout_paper1_supplement_20261207.py all                          # additional readouts -> runs/paper1_readouts_v1/ (about 2 minutes)
/usr/bin/python3 -B plot_paper1_figures_20261207.py                                    # the 23 figures -> runs/paper1_s3_precision_v2/figures/
```

`readout_paper1_supplement_20261207.py block_repro` uses the output of the reproduction test, so it is run after the reproduction test. The times are values for the computing environment of this experiment (10 threads).

### 15.3 Confirmation of reproduction

- **Comparison between the measurement script rev 5 and the output of rev 2 (`runs/paper1_s3_precision_v1`)**: there were 0 discrepancies in all 4 series (`runs/repro_test_paper1_rev3_vs_v1_20261207/comparison.json`).

  | Series | Values that agreed | Files that agreed |
  |---|---|---|
  | 1A | 588 | 132 |
  | 1B | 2975 | 175 |
  | 1C | 95322 | 302 |
  | 1D | 2235 | 93 |

  The 84 items added in rev 4 and rev 5 of 1C were counted separately, outside the comparison.
- **Per-position readout (npz of the 13 conditions)**: the arrays were all identical between the production output and the output of the reproduction test (`runs/paper1_readouts_v1/block_repro.json`).
- **The run that produced the background**: it was rerun with every step saved. The `trajectory.tsv` and the 16 states that the original run had saved were identical to the original run at both 256-bit and 512-bit (`runs/paper1_readouts_v1/bg_generation.json`).

### 15.4 Data

| Content | Location (from the working folder) |
|---|---|
| Runs of the 4 series (states, `trajectory.tsv`, `run_meta.json`) | `runs/paper1_s3_precision_v2/series_1A_hurwitz/`, `series_1B_strong_coupling/`, `series_1C_asym_matrix/`, `series_1D_3axis/` |
| Summary of the measurements | `runs/paper1_s3_precision_v2/summary.json`, `report.txt` |
| The 23 figures and the numerical values of each figure | `runs/paper1_s3_precision_v2/figures/*.png`, `*.tsv` |
| Additional readouts | `runs/paper1_readouts_v1/*.json`, `*.npz` |
| Reproduction test | `runs/repro_test_paper1_rev3_vs_v1_20261207/` |
| The run that is the source of the background | `runs/n64_control_bigexp_500/I1_prec512/` ([Err]) |
| Earlier saved runs ([N2], large $N$) | `runs/h4_asym_imag_v1/`, `runs/repro_20261206_bench_large_N/`, `runs/n256_vacuum_control_tau400/`, `runs/bench_large_N/run_N512_p256/` |

The numerical values in the text were copied from the files above. The md of this paper itself was not generated by a program. The source of each copied value is stated table by table.

---

## 16. List of all runs

All the runs used in this paper, and the ways of reading that were not used, are listed here. "Adopted or not" means whether it was used as grounds for the conclusions of this paper.

| # | Run / readout | Initial value / conditions | Precision | Steps | Number of runs | Adopted or not, and reason |
|---|---|---|---|---|---|---|
| 1 | Source of the background `n64_control_bigexp_500/I1_prec512` ([Err]) | $O_8 \times O_8$ + seed $(0,1,0) = 1/10000$ | 512 | 500 | 1 | Adopted: background $H$ was made from the state at $\tau = 400$ |
| 2 | Rerun of the background (every step saved) | Same as above | 256, 512 | 500 | 2 | Adopted: Figure 2-2. Confirmed identical to the original run |
| 3 | Series 1A `series_1A_hurwitz` | Eq. (8), 4 stages × amplitudes 0.08, 0.16, 0.32 | 256, 512 | 200 | 24 | Adopted: Section 3 |
| 4 | Series 1B `series_1B_strong_coupling` | Eq. (9), 25 amplitude points | 256, 512 | 100 | 50 | Adopted: Section 3 |
| 5 | Series 1C `series_1C_asym_matrix` (12 conditions) | Eq. (10), the 12 conditions excluding the maximum amplitude | 512 (every step), 256 (cross-check) | 400 | 24 | Adopted: Sections 4–7 |
| 6 | Maximum amplitude of Series 1C `strong_phase_ref` | $(1.00, 0.20, 90^\circ)$ | 512, 256 | 400 | 2 | Record only: because the readout depends on the precision, it is not used as grounds for Sections 5–7. Recorded in Section 9 |
| 7 | Long runs of Series 1C `*_long4000_*` | Weak amplitude, base, strong amplitude, ratio 1:1, $\phi_0 = 60^\circ$ | 256, 512 | 4,000 | 10 | Adopted: Section 7.5 |
| 8 | Series 1D `series_1D_3axis` | Eq. (11), 3 amplitude sets × 5 directions | 256, 512 | 200 | 30 | Adopted: Section 8 |
| 9 | The earlier run `h4_asym_imag_v1` ([N2], re-read) | $H_4$, $(0.16, 0.08)$, 4 ways of inserting the imaginary part | 256, 512 | 200 | 8 | Reference only: only the quantities read against the background were compared. The state differs from the base condition of this paper (Section 6.5) |
| 10 | Earlier benchmark $N = 128$ | $C_2 \times O_8 \times O_8$ + seed | 256 | 400 | 1 | Reference only: Section 9.3 |
| 11 | Earlier run $N = 256$ | $H_4 \times O_8 \times O_8$ + seed | 256 | 400 (and 10) | 2 | Reference only: Section 9.3 |
| 12 | Earlier benchmark $N = 512$ | $O_8 \otimes O_8 \otimes \hat M_8$ | 256 | 2 | 1 | Reference only: Section 9.3 (time estimate only) |
| 13 | Reproduction test `repro_test_paper1_rev3_vs_v1_20261207` | Same as 3–8 | 256, 512 | Same | Same number as 3–8 | Adopted: Section 15.3. The values all agree with the production runs |
| 14 | Length and phase by a single fixed reference (`theta_q0`) | Series 1C | 512 | 400 | — | Not adopted: the inner angle of the background is mixed in, and it jumps by up to $179.8^\circ$ in 1 step in the base condition (Section 4.5, Figure 4-1) |
| 15 | Numerical values and interpretation of the initial preliminary analysis (a single fixed reference, 5-figure layout) | — | — | — | — | Not adopted: Appendix A |

*Table 16-1: List of all runs. The runs newly made for this paper are 2–8 and 13, and the total of 2–8 is 142 runs (including the 2 reruns of the background).*

---

## References

### Self-citations (published)

Titles, DOIs, dates, and versions were copied from the paper index of the repository, `PAPERS_ja.md` (generated automatically from the Zenodo records). The verdicts follow the audit ledger of [Err].

- **[Err]** N. Kihara, "Re-Verification of the 3D Cubic Triangle-Loop Product Without Per-Step Norm Normalization Using an Unlimited-Exponent Multiprecision Engine, and Erratum Audit of 33 Prior Papers," v1.0, Zenodo (2026-12-06). Version DOI: 10.5281/zenodo.24886184, Concept DOI: 10.5281/zenodo.24886183.
- **[S6]** N. Kihara, "Hurwitz Four-Stage Localized Mass Hierarchy and Exponential Nesting Scaling in the 3D Triangle-Loop Product (Sixth Rapid Communication)," Zenodo (2026-11-28). Version DOI: 10.5281/zenodo.24621454, Concept DOI: 10.5281/zenodo.24621453. (Verdict of [Err]: valid)
- **[S1]** N. Kihara, "Spontaneous Selection of Quaternionic and Octonionic Crystals, Cascade Melting, and Bimodal View-Angle Splitting under the Triangle-Loop Product on Cubic Arrays (Rapid Communication)," v1.0, Zenodo (2026-11-28). Version DOI: 10.5281/zenodo.24614041, Concept DOI: 10.5281/zenodo.24614040. (Verdict of [Err]: needs revision. The core survives)
- **[S2]** N. Kihara, "Supercooled Time-Crystal Background, Probe Selection, and Four-Stage Doubling Entanglement Phase Transitions in the 3D Triangle-Loop Product (Second Rapid Communication)," Zenodo (2026-11-28). Version DOI: 10.5281/zenodo.24618400, Concept DOI: 10.5281/zenodo.24618399. (Verdict of [Err]: needs revision. §4 Case 1/2 must be withdrawn)
- **[S5]** N. Kihara, "Spherically Symmetric Spatial Metric Distortion, Discrete Curvature Gradient, Spin-2 Clock Dragging, and Critical Mass Collapse in the 3D Triangle-Loop Product (Fifth Rapid Communication)," Zenodo (2026-11-28). Version DOI: 10.5281/zenodo.24621139, Concept DOI: 10.5281/zenodo.24621138. (Verdict of [Err]: needs revision)
- **[RB]** N. Kihara, "The Triangle-Loop Product versus Other Cubic Self-Contractions: Tetrahedral Tensor Model, Melonic Type, and 216 Triangle-Loop Variants (Rapid Report B)," Zenodo (2026-11-30). Version DOI: 10.5281/zenodo.24672930, Concept DOI: 10.5281/zenodo.24672929. (Verdict of [Err]: valid)
- **[Res]** N. Kihara, "The Observer's Resolution Is a Gauge: A Thought Experiment That Reads the Harmonic Order in Reverse, and the Prediction of a Theory Assembled from Known Symmetries," v1.0, Zenodo (2026-11-10). Version DOI: 10.5281/zenodo.24097612, Concept DOI: 10.5281/zenodo.24097611.

### Unpublished working memos and internal report (comparison targets)

- **[N1]** "Thought Experiment: Organizing Harmonics, Center Phase, and the Spread of Waves in Quaternions and Octonions" (in Japanese) (2026-12-04). `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/思考実験_四元数と八元数における倍音・中心位相・波の広がりの整理_20261204.md`
- **[N2]** "Thought Experiment: Examination of Separating the Time $t_2$ from the Localized $S^3$, the View Angle, and the Total Curvature" (in Japanese) (2026-12-06). In the same folder, `思考実験_局在S3・視野角・合計曲率からの時間t2分離の検討_20261206.md`
- **[R1]** "Examination Report: The Mathematical and Physical Structure of the Terms Discarded by Per-Step Norm Normalization (v2.0 Verification)" (in Japanese) (unpublished internal report, 2026-12-06). `次元の生成構造/四元数と八元数の倍音・中心位相・波の広がり_20261204/unified_engine_v2/bigexp_v0_1/reports/精査報告_毎歩ノルム正規化で捨てられていた項の数学的構造_v2_0.md`

### External references

- **[E1]** F. Johansson, "Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic," *IEEE Transactions on Computers* **66**(8), 1281–1292 (2017). DOI: 10.1109/TC.2017.2690633
- **[E2]** L. Fousse, G. Hanrot, V. Lefèvre, P. Pélissier, and P. Zimmermann, "MPFR: A Multiple-Precision Binary Floating-Point Library with Correct Rounding," *ACM Transactions on Mathematical Software* **33**(2), Article 13 (2007). DOI: 10.1145/1236463.1236468
- **[E3]** T. Granlund and the GMP Development Team, *GNU MP: The GNU Multiple Precision Arithmetic Library*, Version 6.3.0 (2023). https://gmplib.org/
- **[E4]** S. Liao, "On the reliability of computed chaotic solutions of non-linear differential equations," *Tellus A* **61**(4), 550–564 (2009). DOI: 10.1111/j.1600-0870.2009.00402.x
- **[E5]** D. H. Bailey, R. Barrio, and J. M. Borwein, "High-precision computation: Mathematical physics and dynamics," *Applied Mathematics and Computation* **218**(20), 10106–10121 (2012). DOI: 10.1016/j.amc.2012.03.087
- **[E6]** D. Goldberg, "What Every Computer Scientist Should Know About Floating-Point Arithmetic," *ACM Computing Surveys* **23**(1), 5–48 (1991). DOI: 10.1145/103162.103163
- **[E7]** G. Gentili, J. Prezelj, and F. Vlacci, "On a continuation of quaternionic and octonionic logarithm along curves and the winding number," arXiv:2307.14047 (2023).
- **[E8]** A. Hurwitz, "Ueber die Composition der quadratischen Formen von beliebig vielen Variabeln," *Nachrichten von der Gesellschaft der Wissenschaften zu Göttingen, Mathematisch-Physikalische Klasse*, 309–316 (1898).
- **[E9]** J. C. Baez, "The Octonions," *Bulletin of the American Mathematical Society* **39**(2), 145–205 (2002). DOI: 10.1090/S0273-0979-01-00934-X
- **[E10]** S. Cho and J. Yang, "Octonionic Brownian Windings," arXiv:2008.10116 (2020).

---

## Appendix A: Revision of the readout method and changes from the initial preliminary analysis

In the course of writing this paper, an initial preliminary draft was first prepared, based on phase readout with a single fixed reference and a layout of 5 figures. We then switched to the background-relative readout (Eqs. (12)–(14)), which removes the mixing-in of the inner rotation of the background, and rewrote the text and figures entirely from the primary data. The main changes are as follows.

| # | Initial preliminary analysis (a single fixed reference) | This paper (readout against the background) | Reason for the change |
|---|---|---|---|
| 1 | Sections arranged in the output order of the measurement script (Series 1A–1D) | Sections arranged along the 5 questions of Section 1.8, with the background response and the limits of $N = 64$ organized into separate sections | To make the correspondence between questions and evidence clear |
| 2 | The research motivation and the connection from [Err] were brief | The opening "Motivation", Section 1.1, and Section 10.3 describe in detail the research motivation and the 5 layers of effects of what per-step norm normalization had lost | To make clear the position as the direct sequel to [Err] |
| 3 | The number of nonzero components `nz` of $R_1$ was miswritten as 768 | `nz = 576`, number of dominant components `dom = 16` (Table 3-1) | Corrected to match the measured values in `summary.json` |
| 4 | The winding number and reversal were discussed from the phase read with a single fixed reference | Re-read with the center phase read against the background (Eq. (14)); the fixed reference is not adopted (item 14 of Table 16-1) | Because with the fixed reference the inner angle of the background is mixed in, and it jumps by up to $179.8^\circ$ in 1 step in the base condition (Section 4.5) |
| 5 | [Syn] (self re-review of 18 papers) was used for self-citation | [Syn] was removed from the grounds, and [Err] was adopted as the reference standard | Because [Syn] was judged as needing revision in [Err] |
| 6 | Kraußhar (2020) was listed among the external references | Deleted | Because a direct correspondence with the readout quantities of the text could not be confirmed |
| 7 | 5 figures | 23 figures (all plotted from saved data, with the numerical values saved in `.tsv`) | To cover the evidence for each question, the two-precision cross-check, the spatial distribution, and the long-term behavior |
| 8 | No description of the unnormalized scale invariant and the non-dominant sector before and after the strong-coupling transition | Added: the 6-digit closeness of $\|\mathrm{Tri}(\hat T)\|$ to $3/64$ and $1/16$, the 15-digit agreement of $R/t = \sqrt{3}$, the jump of $R_{\mathrm{crit}}$, and the non-dominant sector of `nz = 768` versus `dom = 256` | To record quantitatively the observed facts obtained by abolishing per-step normalization (Sections 3.4, 10.3) |

*Table A-1: Main changes from the initial preliminary analysis (a single fixed reference) to this paper (readout against the background)*

---

## Appendix B: Symbols and terms

| Symbol / term | Meaning |
|---|---|
| $T$ | Complex rank-3 array ($N \times N \times N$). The state of the system |
| $\mathrm{Tri}$ | Triangle-loop product (Eq. (1)) |
| $\tau$ | The number of times $\mathrm{Tri}$ has been applied (steps). It is not time |
| $A, B, C$ | Outer indices ($0$–$7$). The "position" in this paper |
| $a, b, c$ | Inner indices ($0$–$7$) |
| $O_8$ | The octonion multiplication table ($\{0, \pm1\}^{8 \times 8 \times 8}$, 64 nonzero entries) |
| $R_1, C_2, H_4, O_8$ | The $d \times d \times d$ parts of $O_8$ corresponding to the subalgebras of the real numbers, complex numbers, quaternions, and octonions (Eq. (6)) |
| $H$ | Background (Eq. (4)) |
| $\hat M_8$, $\hat M_{\mathrm{probe}}$ | The inner patterns of the background and of the added state (Eq. (5)) |
| $P_d$, $P_4^{(B=m)}$ | The outer pattern of the state to be added, and its slices (Eqs. (6), (7)) |
| $\varepsilon, \varepsilon_{\mathrm{re}}, \varepsilon_{\mathrm{im}}, \phi_0$ | The amplitudes of the state to be added, and the phase of the imaginary part (Eqs. (8)–(10)) |
| $t, R, Q$ | The lengths of the 3 parts of the unit state (Section 2.6 (a)). $t$ is not time |
| `init_ov`, `in_sub`, `E_pr`, `dom` | Readouts of Series 1A (Section 2.6 (b)) |
| $s(A,B,C)$, $\mathrm{amp}(A,B,C)$ | Per-position readout against the background (Eq. (12)) |
| $s_m$, $\mathrm{amp}_m$ | Center phase and length of slice $m$ (Eqs. (13), (14)) |
| `pr_tot` | Fraction of the energy in the added channel |
| Effective norm `eff_tri_norm` | The quantity corresponding to $\|\mathrm{Tri}(\hat T)\|$ |
| `bg_011_over_022` | Ratio of the energies of the background edge $(0,1,1)$ and edge $(0,2,2)$ |
| $d_{Bm}$ | Deviation of the background edge $(0, m, m)$ from the uniform value ($1 - \mathrm{diag}_{Bm}$) |
| Two precisions | Running the same initial value independently at 256-bit and 512-bit |
| Precision-determined event | The step at which the effective norm jumps and the fraction of the imaginary part becomes fixed at $0.5$. It shifts by about 160 steps for a precision difference of 256 bits (Section 2.8) |
| Pitch | The advance of $\arg s_1$ per 2 steps (Section 6.4) |

---

## Revision history

| Version | Date | Content |
|---|---|---|
| v0.9 | 2026-12-07 | First draft (before publication. DOI not yet obtained) |
| v1.0 | 2026-12-07 | Unified the format as the sequel to [Err]; stated explicitly, in the opening "Motivation" and Section 1.1, the research motivation and the root motivation for abolishing per-step norm normalization ([Err], [N1] §3.8); comprehensive organization in Section 10.3 of the 5 layers of effects of what per-step norm normalization had lost, and separation of the source [R1]; added the explanation of the consistency of C4 and C6 and open issue 13; examination of numerical values, sources, and notation |
