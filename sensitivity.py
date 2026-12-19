"""
sensitivity.py
==============

How much of the answer depends on the harm threshold?

Run it with:   python3 sensitivity.py

WHY THIS EXISTS
---------------
The harm metric is "the fraction of the day IGF-1 spends above normal".
"Above normal" needs a number, and I_UPPER_NORMAL_NG_PER_ML = 300 ng/mL
is ASSUMED - I picked it. Every statement this project makes about harm
therefore rests on a number I chose.

The honest way to handle that is not to pick a better number. It is to
run the whole thing at several thresholds and show how much the answer
moves. If the conclusion is the same at 250 and at 400, the choice of
300 was not load-bearing. If it flips, that is the single most important
thing to know about this project, and it should not be buried.

WHAT THE THRESHOLD CANNOT CHANGE
--------------------------------
The threshold enters the model NOWHERE except the harm metric. It does
not appear in the pharmacokinetics, the IGF-1 loop, growth speed, the
fuel tank or the puberty timer. So:

  * final height at every dose is completely unaffected
  * "benefit stops at ~3x" is completely unaffected
  * the central result - that alpha cannot make extra hormone harmful -
    is completely unaffected

Only the harm side of the trade-off moves. That is worth stating plainly
up front, because it bounds how much damage a badly chosen threshold can
do: it can make the model over- or under-state the COST of a dose, but
it cannot change what that dose does to the child's height.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import params as P
import pk_igf as M
import growth as G


SERIES = ["#257de0", "#f47230", "#00b894"]
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
ACCENT = "#6a4ce2"

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": TEXT_SECONDARY, "axes.labelcolor": TEXT_PRIMARY,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": TEXT_PRIMARY, "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY, "font.size": 10,
    "grid.color": "#e8e8e8", "grid.linewidth": 0.8, "lines.linewidth": 2.0,
})

DOSE_GRID = np.linspace(0.0, 10.0, 41)        # 0x to 10x in steps of 0.25x

# The thresholds to compare, in ng/mL. 300 is the project's current
# ASSUMED value; 250 and 400 bracket it generously. All three are
# judgement calls - that is the whole point of running all of them.
THRESHOLDS = [250.0, 300.0, 400.0]

REPORT_DOSES = [0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]


# ---------------------------------------------------------------------
# The settled daily cycle for each dose, computed once
# ---------------------------------------------------------------------
# Every threshold is scored against the SAME simulated day. Re-running
# the hormone model per threshold would be wasted work and would also
# invite tiny numerical differences between thresholds that have nothing
# to do with the threshold.

def all_cycles():
    out = {}
    for d in DOSE_GRID:
        out[d] = M.daily_steady_cycle(d * P.BASE_DOSE_MG_PER_KG_PER_DAY,
                                      P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY)
    return out


def harm_curve(cycles, threshold):
    return np.array([M.fraction_time_above(cycles[d]["I_cycle"], threshold)
                     for d in DOSE_GRID])


def first_dose_where(harm, predicate):
    """
    The smallest dose on the grid satisfying `predicate(harm)`, with the
    crossing point interpolated between grid points so the answer is not
    quantised to the 0.25x step. Returns None if it never happens.
    """
    hits = predicate(harm)
    if not hits.any():
        return None
    i = int(np.argmax(hits))
    if i == 0:
        return float(DOSE_GRID[0])
    return float(DOSE_GRID[i - 1] + (DOSE_GRID[i] - DOSE_GRID[i - 1]) * 0.5)


# ---------------------------------------------------------------------

def main():
    print("=" * 78)
    print("SENSITIVITY: how much does the answer depend on the harm "
          "threshold?")
    print("=" * 78)
    print(f"  Current ASSUMED threshold: "
          f"{P.I_UPPER_NORMAL_NG_PER_ML:.0f} ng/mL")
    print(f"  Benchmark child's mean IGF-1: ", end="")

    cycles = all_cycles()
    bench = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY)
    print(f"{bench['I_mean']:.0f} ng/mL")
    print()

    curves = {t: harm_curve(cycles, t) for t in THRESHOLDS}
    igf = np.array([cycles[d]["I_mean"] for d in DOSE_GRID])
    heights = np.array([G.simulate_growth(cycles[d]["I_cycle"],
                                          cycles[d]["I_mean"],
                                          alpha=P.ALPHA_ZERO)["final_height"]
                        for d in DOSE_GRID])

    # -----------------------------------------------------------------
    print("-" * 78)
    print("THE HARM METRIC AT EACH THRESHOLD")
    print("-" * 78)
    hdr = f"{'dose':>6}{'mg/day':>9}{'IGF-1':>7}{'height':>9}"
    for t in THRESHOLDS:
        hdr += f"{'h@' + str(int(t)):>8}"
    print(hdr)
    print(" " * 31 + "".join(f"{'':>8}" for _ in THRESHOLDS))
    for d in REPORT_DOSES:
        i = int(np.argmin(np.abs(DOSE_GRID - d)))
        mg = d * P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG
        row = (f"{d:>5.0f}x{mg:>9.3f}{igf[i]:>7.0f}"
               f"{heights[i]:>8.1f}cm")
        for t in THRESHOLDS:
            row += f"{curves[t][i]:>8.2f}"
        print(row)
    print()
    print("  The height column is the same for all three thresholds,")
    print("  because the threshold is not an input to the growth model.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("WHERE THE LANDMARKS MOVE")
    print("-" * 78)
    print(f"{'threshold':>11}{'harm starts':>14}{'harm = 0.5':>13}"
          f"{'harm = 1.0':>13}{'free window':>14}")
    landmarks = {}
    for t in THRESHOLDS:
        h = curves[t]
        starts = first_dose_where(h, lambda a: a > 0.0)
        half = first_dose_where(h, lambda a: a >= 0.5)
        total = first_dose_where(h, lambda a: a >= 0.999)
        landmarks[t] = (starts, half, total)
        window = "none" if starts is None or starts <= 1.0 \
            else f"1x to {starts:.2f}x"
        print(f"{t:>9.0f}  "
              f"{('never' if starts is None else f'{starts:.2f}x'):>13}"
              f"{('never' if half is None else f'{half:.2f}x'):>13}"
              f"{('never' if total is None else f'{total:.2f}x'):>13}"
              f"{window:>14}")
    print()
    print("  'harm starts' = the first dose scoring any harm at all.")
    print("  'free window' = doses above replacement that still score zero,")
    print("  i.e. where extra height is bought at no cost BY THIS METRIC.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("WHAT THIS DOES AND DOES NOT CHANGE")
    print("-" * 78)

    d95 = None
    gains = heights - heights[0]
    if gains.max() > 0:
        d95 = float(DOSE_GRID[int(np.argmax(gains >= 0.95 * gains.max()))])
    print(f"  UNCHANGED at every threshold:")
    print(f"    - final height at every dose (same column above)")
    print(f"    - benefit stops at {d95:.2f}x")
    print(f"    - extra hormone never lowers final height")
    print()

    starts = {t: landmarks[t][0] for t in THRESHOLDS}
    live = [t for t in THRESHOLDS if starts[t] is not None]
    dead = [t for t in THRESHOLDS if starts[t] is None]

    # The peak IGF-1 the model can reach anywhere in the sweep. A
    # threshold above this can never be crossed, so the harm metric is
    # not merely insensitive there - it is identically zero and carries
    # no information at all.
    peak_igf = max(float(cycles[d]["I_cycle"].max()) for d in DOSE_GRID)

    i95 = int(np.argmin(np.abs(DOSE_GRID - d95)))
    print(f"  MOVES with the threshold:")
    if len(live) > 1:
        lo, hi = min(starts[t] for t in live), max(starts[t] for t in live)
        print(f"    - harm starts anywhere from {lo:.2f}x to {hi:.2f}x "
              f"(a spread of {hi - lo:.2f}x)")
    for t in THRESHOLDS:
        if starts[t] is None:
            print(f"    - at threshold {t:.0f} harm NEVER registers, at any "
                  f"dose")
        else:
            print(f"    - harm at the {d95:.2f}x 'stops helping' dose is "
                  f"{curves[t][i95]:.2f} at threshold {t:.0f}")
    print()

    if dead:
        print("  !! A THRESHOLD THAT THE MODEL CANNOT REACH")
        print(f"     The highest IGF-1 this model ever produces, at any dose")
        print(f"     up to 10x and at any moment of the day, is "
              f"{peak_igf:.0f} ng/mL.")
        for t in dead:
            print(f"     A threshold of {t:.0f} is above that, so it can "
                  f"never be")
            print(f"     crossed. The metric is not just conservative there "
                  f"- it is")
            print(f"     identically zero and measures nothing.")
        print()
        print("     This is the most useful thing the sweep turned up. It")
        print("     puts a hard ceiling on how high the threshold can go")
        print("     before the harm metric stops being a metric, and that")
        print("     ceiling is a property of the hormone half of the model")
        print("     (EC50 above all), not of the threshold.")
        print()

    # The verdict, stated as a rule rather than a feeling.
    i1 = int(np.argmin(np.abs(DOSE_GRID - 1.0)))
    replacement_clean = all(curves[t][i1] < 0.01 for t in THRESHOLDS)
    costly_at_95 = all(curves[t][i95] > 0.0 for t in live)

    print("  VERDICT")
    print("    The replacement dose scores zero harm at every threshold"
          if replacement_clean else
          "    Whether the replacement dose scores as harmful DEPENDS on"
          "\n    the threshold, which makes the metric unreliable")
    if replacement_clean:
        print("    tested, so 'replacement is free' is not an artefact of")
        print("    picking 300.")
    print()
    if len(live) > 1 and costly_at_95:
        lo, hi = min(starts[t] for t in live), max(starts[t] for t in live)
        print(f"    But WHERE harm begins moves a lot: {lo:.2f}x at "
              f"{min(live):.0f} ng/mL")
        print(f"    versus {hi:.2f}x at {max(live):.0f}. That is a factor of "
              f"{hi / lo:.1f}.")
        print("    So the sentence 'harm begins at about 2.5x' is only true")
        print("    at 300 ng/mL, and it has to be quoted with its threshold.")
        print("    The README now does that.")
    print()
    print("    Net: the HEIGHT side of the answer is solid and the HARM")
    print("    side is soft. That asymmetry is worth knowing, and it points")
    print("    at the same culprit as everything else in this project -")
    print("    the hormone half, where every constant is still ASSUMED.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("SANITY CHECKS")
    print("-" * 78)
    ok = True

    def check(name, passed, detail=""):
        nonlocal ok
        print(f"  [{'PASS' if passed else 'FAIL'}] {name}"
              + (f"  -- {detail}" if detail else ""))
        ok = ok and bool(passed)
        return passed

    # A lower bar is easier to clear, so it can only ever be scored as
    # harmful for at least as much of the day.
    monotone = all(
        bool(np.all(curves[THRESHOLDS[k]] >= curves[THRESHOLDS[k + 1]] - 1e-12))
        for k in range(len(THRESHOLDS) - 1))
    check("a lower threshold never scores less harm than a higher one",
          monotone)

    check("every harm curve still rises with dose",
          all(bool(np.all(np.diff(curves[t]) >= -1e-12)) for t in THRESHOLDS))

    check("every harm value is a fraction between 0 and 1",
          all(bool(np.all((curves[t] >= 0.0) & (curves[t] <= 1.0)))
              for t in THRESHOLDS))

    check("dose 0x scores zero harm at every threshold",
          all(curves[t][0] == 0.0 for t in THRESHOLDS),
          f"untreated IGF-1 is {igf[0]:.0f} ng/mL")

    # The threshold must not have leaked into the growth model. Re-running
    # the height sweep with the parameter changed has to give the same
    # heights back, to the last decimal place.
    saved = P.I_UPPER_NORMAL_NG_PER_ML
    try:
        P.I_UPPER_NORMAL_NG_PER_ML = 1000.0
        again = np.array([G.simulate_growth(cycles[d]["I_cycle"],
                                            cycles[d]["I_mean"],
                                            alpha=P.ALPHA_ZERO)["final_height"]
                          for d in DOSE_GRID])
    finally:
        P.I_UPPER_NORMAL_NG_PER_ML = saved
    check("the threshold has no effect on final height",
          bool(np.allclose(again, heights, rtol=0, atol=1e-12)),
          f"largest difference {np.abs(again - heights).max():.2e} cm")

    # The default curve here must match what Stage 3 reports, or the two
    # scripts are measuring different things.
    stage3 = np.array([cycles[d]["harm"] for d in DOSE_GRID])
    check("the 300 ng/mL curve matches the harm Stage 3 reports",
          bool(np.allclose(stage3, curves[300.0], rtol=0, atol=1e-12)))

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    make_plot(curves, heights, landmarks, d95)
    print("Figure written to figures/sensitivity.png")
    return ok


# ---------------------------------------------------------------------

def make_plot(curves, heights, landmarks, d95):
    fig, (ax_h, ax_s) = plt.subplots(2, 1, figsize=(9, 8), sharex=True,
                                     gridspec_kw={"height_ratios": [1, 1.4]})

    # --- panel 1: the height curve, to show it does not move ----------
    ax_h.plot(DOSE_GRID, heights, color=TEXT_SECONDARY)
    ax_h.set_ylabel("final adult height (cm)")
    ax_h.set_title("Final height - identical at every threshold, because the "
                   "threshold\nis not an input to the growth model",
                   loc="left", fontsize=12, pad=10)
    ax_h.annotate(f"benefit stops at {d95:.1f}x", xy=(d95, np.interp(
        d95, DOSE_GRID, heights)), xytext=(10, -28),
        textcoords="offset points", fontsize=9, color=TEXT_SECONDARY,
        arrowprops=dict(arrowstyle="-", color=TEXT_SECONDARY, linewidth=0.8))

    # --- panel 2: one harm curve per threshold ------------------------
    for slot, t in enumerate(THRESHOLDS):
        ax_s.plot(DOSE_GRID, curves[t], color=SERIES[slot],
                  label=f"threshold {t:.0f} ng/mL"
                        + ("  (the project's ASSUMED value)"
                           if t == P.I_UPPER_NORMAL_NG_PER_ML else ""))
        starts = landmarks[t][0]
        if starts is not None:
            ax_s.plot([starts], [0.0], marker="o", markersize=7,
                      color=SERIES[slot], markeredgecolor="white",
                      markeredgewidth=1.5, zorder=5)

    ax_s.legend(loc="upper left", frameon=False, fontsize=9,
                handlelength=1.6, borderaxespad=1.0)
    ax_s.set_ylabel("fraction of the day\nIGF-1 is above the threshold")
    ax_s.set_xlabel("dose (multiples of the 1x replacement dose)")
    ax_s.set_ylim(-0.05, 1.12)
    ax_s.set_title("Harm metric - this is the only thing the threshold "
                   "changes.\nDots mark where harm first appears",
                   loc="left", fontsize=12, pad=10)

    for ax in (ax_h, ax_s):
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)
        ax.axvline(1.0, color=TEXT_SECONDARY, linewidth=1.0, linestyle=":")
    ax_s.annotate("1x replacement", xy=(1.15, 0.30), fontsize=9,
                  color=TEXT_SECONDARY)
    ax_s.set_xlim(-0.3, 10.4)

    # The flat line is the finding, not a bug, so it gets said out loud.
    if any(landmarks[t][0] is None for t in THRESHOLDS):
        ax_s.annotate("flat at zero because the model never\n"
                      "reaches 400 ng/mL at any dose -\n"
                      "at that threshold the metric measures nothing",
                      xy=(6.2, 0.0), xytext=(0, 14),
                      textcoords="offset points", fontsize=9,
                      color=SERIES[2], ha="center")

    fig.suptitle("Sensitivity of the harm metric to its ASSUMED threshold\n"
                 "Subject: a GH-deficient 11-year-old boy. Not medical "
                 "advice.",
                 fontsize=12, color=TEXT_SECONDARY, y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig("figures/sensitivity.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    import sys
    sys.exit(0 if main() else 1)
