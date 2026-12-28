#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Write the English data tables of the 5 figures of the thought-experiment paper (2026-12-28).

Nothing is computed here. The rows are the English translation of the rows of
write_the_data_tables_of_the_5_figures_panel_text_timeline_events_triple_table_and_17_goals_v1_20261228.py
(same order, same number of rows; dates, thread keys and goal numbers are read from the Japanese tables
in data/ and only the text is typed in here, so that the two languages cannot drift apart in those columns).

Output: data/*_en.tsv (tab separated, UTF-8, one header line).
No random numbers. Run:  python3 <this file>   (after the Japanese table program)
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def read(name):
    with open(os.path.join(DATA, name), encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, header, rows):
    path = os.path.join(DATA, name)
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            assert len(r) == len(header), (name, r)
            w.writerow(r)
    print("written", name, len(rows), "rows")


# ---------------------------------------------------------------- figure 1: panel
PANEL = [
    ("motive", "Motive",
     "To read spacetime, particles and interactions from the relations among states alone, with no background "
     "spacetime (the 17 research goals). General relativity and the standard theory are exactly right. "
     "What is missing is the way of understanding them. "
     "The two theories are extremely accurate in the locally flat regime (first order), and yet they cannot be unified. "
     "Since April the author came close to the same wall many times and started over; "
     "on December 28 the series of the triangle-loop product was suspended."),
    ("insight", "The insight",
     "The sum Σ is not what is wrong. Expanding Σz² = 0 shows that it requires the sum of the cross terms to be zero. "
     "On self-consistent states where the cross terms cancel, Σ is right."),
    ("hyp1", "Hypothesis 1",
     "The two theories are highly accurate in the locally flat regime because they read on states where the "
     "cross terms cancel. What the sum, the conjugate and the normalization drop begins at second order."),
    ("hyp2", "Hypothesis 2",
     "They cannot be unified because the form of the update where the cross terms do not cancel has not been "
     "written yet. A self-consistent place is a place that is read correctly and, at the same time, "
     "a place where nothing happens."),
    ("hyp3", "Hypothesis 3",
     "The triangle-loop product did not work not because of the core (the action comes from the state itself) "
     "but because of the form of the operation (products joined by a sum)."),
    ("review", "What to reconsider",
     "The sum of products, which was treated as an exception. The assignment of indices. The fixed order of the "
     "product. The meaning of U^n = I (whether n is finite; whether I means a complete return). "
     "The reading of the cross term 2ab (charge, mass, local clock; listed side by side, not decided)."),
    ("direction", "Direction from here",
     "Look for an operation in which the cancellation is an event on the readout side and the update is written "
     "with exponents and phases alone. "
     "Build the product whose result depends on the order as an operation that need not be expanded into a sum "
     "of components. "
     "Connect to research goals 13 and after (α and h, mass ratios, hierarchy, unification)."),
]
ja = read("figure_1_panel_text_ja.tsv")
assert [r["box"] for r in ja] == [p[0] for p in PANEL]
write("figure_1_panel_text_en.tsv", ["box", "title", "body"], PANEL)

# ---------------------------------------------------------------- figure 2: timeline
PERIOD_LABELS = [
    "April\nfrom geometry",
    "May–June\nknown mathematics rearranged",
    "late June–July\nwaves and interference only",
    "August\naround Σx² = 0",
    "September\nassumptions removed",
    "October\nreadings checked",
    "November\noctonions and Tri",
    "December\nTri checked, suspended",
]
ja = read("figure_2_periods.tsv")
assert len(ja) == len(PERIOD_LABELS)
write("figure_2_periods_en.tsv", ["start", "end", "label"],
      [(r["start"], r["end"], lab) for r, lab in zip(ja, PERIOD_LABELS)])

THREAD_LABELS = [
    "(a) Flat at first order.\nCurvature appears only on a surface",
    "(b) The sum cancels the interior\nand leaves only the boundary",
    "(c) Expanding Σz² = 0:\nthe sum of the cross terms is zero",
    "(d) Σz² = 0 comes from self-consistency",
    "(e) Local flatness is a property\nof reading on a closed state",
    "(f) The two theories are exactly right. The problem\nis adding from outside, and dividing",
    "(g) The source of development: rebuilding\nthe action from the state itself",
    "Corrections and restarts",
]
ja = read("figure_2_threads.tsv")
assert len(ja) == len(THREAD_LABELS)
write("figure_2_threads_en.tsv", ["thread", "label"], [(r["thread"], lab) for r, lab in zip(ja, THREAD_LABELS)])

EVENT_NOTES = [
    "In the central projection a geodesic is a straight line. Curvature is only the geodesic deviation",
    "After the isotropic average only the modes of a 2-dimensional surface remain",
    "The length of a side stays 1; what is distorted is the angle and the area",
    "The cross term 2iab appears in the direction of R, orthogonal to the geodesic",
    "The radius of curvature appears after going once around a closed path that sweeps an area",
    "That a disturbance does not grow was checked in the first-order approximation",
    "The interior cancels and only the boundary remains",
    "Shared edges cancel and only the rim remains",
    "The sum being zero is not a condition but an identity of the closure",
    "Adding everything with the same weight erases the content of its own",
    "Real part Σq² = Σp², imaginary part Σqp = 0",
    "The same 2 equations. The 1 equation that says: keep R",
    "‖a‖ = ‖b‖, a ⊥ b",
    "Σz² = 0 is Σz′ = 0 of z′ = z²",
    "A crowd with zero closure alone does not expand",
    "From a self-consistent fixed point, the sum of squares is zero (theorem)",
    "The same (second version)",
    "χ = 1 is a fixed point that does not move. What moves is χ < 1",
    "A complete lock makes nothing happen",
    "The curvature had been woven into the closed wave",
    "Compared on purpose in the regime where the standard theory is highly accurate",
    "The flat section and the finite radius of curvature do not contradict each other",
    "Local flatness is not an approximation but a property of the readout",
    "Division only once",
    "The square with the conjugate is a way of reading that erases the cross term",
    "The two theories are exactly right. Normalization throws the scale away",
    "A symmetric injection breaks it at first order",
    "When the zero of the whole is split into parts, R² appears",
    "When the cancellation breaks locally, the surroundings compensate",
    "Division once, at the end. Which section to divide by is an axiom",
    "Rebuilding the generator from the state at every step makes it grow",
    "A rotation that differs from place to place changes the breakdown",
    "The action is determined by the state itself",
    "The triangle-loop product",
    "Withdrawal of putting U^n = I as an identity of operators",
    "Second version, with the hidden normalization fixed",
    "Summary of corrections (normalization at every step dropped)",
    "The engine rebuilt (handling of the mantissa)",
    "The error in the order of multiplication",
    "The series of the triangle-loop product suspended",
]
ja = read("figure_2_timeline_events.tsv")
assert len(ja) == len(EVENT_NOTES)
write("figure_2_timeline_events_en.tsv", ["thread", "date", "note"],
      [(r["thread"], r["date"], n) for r, n in zip(ja, EVENT_NOTES)])

# ---------------------------------------------------------------- figure 3: the same triple
TRIPLE = [
    ("Aug 2", "Two-grammar decomposition", "difference of the norms (magnitude term)",
     "overlap term (grammar of charge)", "sum of the diagonal (conserved quantity)"),
    ("Sep 21", "Second thought experiment", "position x", "position y", "distance r"),
    ("Oct 12", "Fourteenth thought experiment", "real part of z²", "imaginary part of z²",
     "square with the conjugate"),
    ("Oct 15", "Unification hypothesis", "momentum k", "mass m", "the whole R"),
    ("Oct 23", "Complex numbers re-examined", "—", "—", "cosh φ (what normalization drops)"),
]
ja = read("figure_3_triple_table.tsv")
assert len(ja) == len(TRIPLE)
write("figure_3_triple_table_en.tsv", ["date", "paper", "a2_minus_b2", "two_ab", "a2_plus_b2"], TRIPLE)

# ---------------------------------------------------------------- figure 5: the 17 goals
CLASS = {"導出": "Derived", "構成": "Constructed", "読み": "Reading", "仮説": "Hypothesis", "未": "Not yet"}
GOALS = [
    ("Read from relations alone", "Derived (plane, 2 bodies) + hypothesis", "Sep 21, Oct 15, Oct 23",
     "3 dimensions, 3 or more bodies. A form of update that uses no sum and no normalization"),
    ("Inflation", "Constructed", "Aug 30 (N bodies of complex numbers)",
     "The onset comes from the residual of the parent and from rounding"),
    ("End of inflation", "Constructed", "Aug 30", "Same as above"),
    ("Higgs, rest mass", "Reading (on an identity)", "Oct 15 (mass = share of the cross term)",
     "No value of the mass. Relation to the reading of Aug 2 (charge)"),
    ("Gauge particles", "Derived (algebra)", "Dec 1 Hexagon paper, Nov 20",
     "Does not claim to have derived the Yang–Mills equation"),
    ("Fermions", "Derived (algebra) + reading",
     "Rapid communications kept as valid on Dec 6; Dec 28 seed confinement (material)",
     "Spin and charge of Oct 15 are hypotheses. Numerical separation of the winding numbers not done"),
    ("The four forces", "Derived (inverse square of electromagnetism, plane) + reading", "Sep 21, Aug 2",
     "The weak and the strong force. Where in the formula the difference comes from"),
    ("Why highly accurate in the flat limit", "Derived (side of geometry)",
     "Jun 21, Apr 5, Oct 23, Nov 20, Nov 1", "Side of dynamics (why the state settles there)"),
    ("Discreteness, uncertainty, Born rule", "Reading + constructed", "Jul 18, Nov 1",
     "cos² still has to be put in by hand"),
    ("Observation = interaction", "Hypothesis + reading", "Nov 1", "Mechanism of a destructive readout"),
    ("Collapse of the wave packet", "Constructed", "Jun 29, Apr 12", "Not a proof of the mechanism"),
    ("Double slit, EPR", "Derived (on premises and readings)", "The 2 papers of Nov 1", "Where η ≠ 0 leads"),
    ("Running and values of α and h", "Not yet (near values observed)", "Apr 29, Jul 18, Oct 12",
     "Convention of the equality for 137. Gap from the observed value"),
    ("Electron–proton mass ratio", "Not yet",
     "Oct 15 (lepton mass array only; close to the Koide relation but not equal)",
     "The proton mass has not come out"),
    ("Mass hierarchy", "Derived (algebra, power law) + not yet", "Rapid communications kept as valid on Dec 6",
     "Correspondence with the measured values"),
    ("2 to 4 free parameters", "Not yet", "Dec 28 seed confinement (material)", "—"),
    ("Unification", "Not yet", "—", "Form of the update on the side of the cross terms"),
]
ja = read("figure_5_goals.tsv")
assert len(ja) == len(GOALS) == 17
write("figure_5_goals_en.tsv", ["goal", "name", "class_1", "class_text", "basis", "open"],
      [(r["goal"], g[0], CLASS[r["class_1"]], g[1], g[2], g[3]) for r, g in zip(ja, GOALS)])
