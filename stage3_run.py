"""
stage3_run.py
=============

Stage 3: sweep the dose from 0x to 10x and ask the research question
directly - at what dose does extra hormone stop adding height, and does
it ever start subtracting it?

Run it with:   python3 stage3_run.py

A NOTE ON THE CHART
-------------------
The brief asked for final height and the harm metric "on the same chart".
They are drawn as two panels stacked on a shared x-axis rather than as
one panel with two y-axes. Two y-axes on one plot let you slide the
scales around until the curves cross wherever you like, which invents a
relationship that is not in the data. Stacked panels on a shared axis
read the same way - look straight down from a point in one to the same
dose in the other - without that distortion.

A FINDING THAT SIMPLIFIES THE CHART
-----------------------------------
The harm metric does not depend on alpha at all. Harm is the fraction of
the day IGF-1 spends above the threshold, and IGF-1 is set by dose and
body weight alone - the growth plates have no influence on it. So the
harm panel is a single line, not three.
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
WARN = "#ec4647"

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": TEXT_SECONDARY, "axes.labelcolor": TEXT_PRIMARY,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": TEXT_PRIMARY, "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY, "font.size": 10,
    "grid.color": "#e8e8e8", "grid.linewidth": 0.8, "lines.linewidth": 2.0,
})

DOSE_GRID = np.linspace(0.0, 10.0, 41)        # 0x to 10x in steps of 0.25x
ALPHAS = [P.ALPHA_ZERO, P.ALPHA_MEDIUM, P.ALPHA_HIGH]
BETA_SCAN = [0.0, 0.1, 0.25, 0.5, 1.0]

# Cache of settled daily cycles, keyed by dose multiplier. The fast model
# is by far the slowest part of a run, and its result depends only on the
# dose and the body weight - not on alpha. So each dose is computed once
# and reused across every alpha. This turns 123 fast-model runs into 41.
_CYCLE_CACHE = {}


def cycle_for(dose_multiplier):
    if dose_multiplier not in _CYCLE_CACHE:
        _CYCLE_CACHE[dose_multiplier] = M.daily_steady_cycle(
            dose_multiplier * P.BASE_DOSE_MG_PER_KG_PER_DAY,
            P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY)
    return _CYCLE_CACHE[dose_multiplier]


def final_height(dose_multiplier, alpha, beta=P.BETA_PUBERTY_ACCEL):
    c = cycle_for(dose_multiplier)
    return G.simulate_growth(c["I_cycle"], c["I_mean"], alpha=alpha, beta=beta)


def stops_helping_dose(doses, heights, fraction=0.95):
    """
    The dose at which extra hormone has stopped meaningfully helping.

    Defined as the SMALLEST dose that achieves `fraction` of the total
    height gain the whole sweep ever achieves. At 95%, it is the point
    past which all remaining dose buys the last 5% of the benefit.

    This needs a definition because "stops helping" is not a sharp event -
    the curve flattens, it does not stop. Any threshold is a judgement
    call, so the number is reported WITH the definition attached.
    """
    gains = heights - heights[0]
    best = gains.max()
    if best <= 0:
        return None
    idx = int(np.argmax(gains >= fraction * best))
    return float(doses[idx])


def main():
    print("=" * 78)
    print("STAGE 3: dose sweep, 0x to 10x")
    print("=" * 78)
    print(f"Subject: GH-deficient boy, age {P.AGE0_YEARS:.0f}, "
          f"{P.H0_CM:.1f} cm, {P.W0_KG:.2f} kg")
    print(f"1x = {P.BASE_DOSE_MG_PER_KG_PER_DAY:.5f} mg/kg/day "
          f"= {P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG:.3f} mg/day "
          f"(the replacement dose)")
    clin_x = (P.CLINICAL_REFERENCE_DOSE_MG_PER_KG_PER_DAY
              / P.BASE_DOSE_MG_PER_KG_PER_DAY)
    print(f"The commonly quoted clinical figure "
          f"({P.CLINICAL_REFERENCE_DOSE_MG_PER_KG_PER_DAY} mg/kg/day, "
          f"ASSUMED) sits at {clin_x:.2f}x on this scale.")
    print()

    # --- run the sweep ------------------------------------------------
    results = {a: np.array([final_height(d, a)["final_height"]
                            for d in DOSE_GRID]) for a in ALPHAS}
    harm = np.array([cycle_for(d)["harm"] for d in DOSE_GRID])
    igf = np.array([cycle_for(d)["I_mean"] for d in DOSE_GRID])
    closure = {a: np.array([final_height(d, a)["closure_age"]
                            for d in DOSE_GRID]) for a in ALPHAS}

    # --- the headline table -------------------------------------------
    print("-" * 78)
    print("THE SWEEP (every 1x shown; the model ran every 0.25x)")
    print("-" * 78)
    hdr = f"{'dose':>6}{'mg/day':>9}{'IGF-1':>7}{'harm':>7}"
    for a in ALPHAS:
        hdr += f"{'ht @a=' + f'{a:g}':>17}"
    print(hdr)
    for d in range(0, 11):
        i = int(np.argmin(np.abs(DOSE_GRID - d)))
        row = (f"{DOSE_GRID[i]:>5.0f}x"
               f"{DOSE_GRID[i] * P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG:>9.3f}"
               f"{igf[i]:>7.0f}{harm[i]:>7.2f}")
        for a in ALPHAS:
            row += f"{results[a][i]:>14.1f} cm"
        print(row)
    print()

    # --- where does it stop helping? ----------------------------------
    print("-" * 78)
    print("WHERE DOES EXTRA HORMONE STOP HELPING?")
    print("-" * 78)
    print("Definition: the smallest dose reaching 95% of the total height")
    print("gain the whole 0-10x sweep ever achieves.")
    print()
    for a in ALPHAS:
        d95 = stops_helping_dose(DOSE_GRID, results[a])
        peak_i = int(np.argmax(results[a]))
        print(f"  alpha = {a:<8g}  stops helping at {d95:.2f}x"
              f"   (= {d95 * P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG:.2f} mg/day)"
              f"   harm there = {harm[int(np.argmin(np.abs(DOSE_GRID - d95)))]:.2f}")
        print(f"{'':<20}tallest at {DOSE_GRID[peak_i]:.2f}x "
              f"({results[a][peak_i]:.2f} cm)")
    print()

    # --- the direct question ------------------------------------------
    print("-" * 78)
    print("DOES EXTRA HORMONE EVER LOWER FINAL HEIGHT?")
    print("-" * 78)
    any_downturn = False
    for a in ALPHAS:
        drops = np.diff(results[a])
        worst = drops.min()
        if worst < -1e-6:
            any_downturn = True
            where = DOSE_GRID[int(np.argmin(drops))]
            print(f"  alpha = {a:<8g}  YES - falls by {-worst:.3f} cm "
                  f"around {where:.2f}x")
        else:
            print(f"  alpha = {a:<8g}  No. Final height rises across the "
                  f"whole sweep.")
            print(f"{'':<20}Smallest step up: {worst:+.4f} cm per 0.25x "
                  f"near {DOSE_GRID[int(np.argmin(drops))]:.2f}x")
    print()

    # --- how far would alpha have to go? ------------------------------
    # If none of the three alphas produces a downturn, the honest next
    # question is whether ANY alpha does. Scan a wide range and look for
    # the first one whose final-height curve turns over inside the sweep.
    print("-" * 78)
    print("SCANNING ALPHA FOR ANY DOWNTURN AT ALL")
    print("-" * 78)
    alpha_scan = np.linspace(0.0, 0.08, 33)
    first_downturn = None
    print(f"{'alpha':>9}{'peak at':>10}{'peak ht':>10}{'ht at 10x':>11}"
          f"{'closes at':>11}")
    for a in alpha_scan:
        hs = np.array([final_height(d, a)["final_height"] for d in DOSE_GRID])
        peak_i = int(np.argmax(hs))
        turns = peak_i < len(DOSE_GRID) - 1
        if turns and first_downturn is None:
            first_downturn = a
        if abs(a * 1000 % 10) < 1e-9 or turns:
            cl = final_height(DOSE_GRID[peak_i], a)["closure_age"]
            print(f"{a:>9.4f}{DOSE_GRID[peak_i]:>9.2f}x{hs[peak_i]:>10.2f}"
                  f"{hs[-1]:>11.2f}{cl:>11.2f}"
                  + ("   <- turns over" if turns else ""))
    print()
    if first_downturn is None:
        print("  RESULT: no alpha up to 0.08 makes extra hormone lower final")
        print("  height. The final-height curve flattens but never turns down.")
    else:
        print(f"  RESULT: the curve first turns over at alpha = "
              f"{first_downturn:.4f}.")
    print()

    # --- WHY alpha can never do it -------------------------------------
    print("-" * 78)
    print("WHY ALPHA CAN NEVER PRODUCE A DOWNTURN - this is algebra, not luck")
    print("-" * 78)
    print("  When the tank is what closes the plates, it is empty at closure:")
    print()
    print("      c0 * T  +  alpha * (height gained)  =  B0")
    print()
    print("  (the steady drain over T years, plus the speed-dependent drain,")
    print("  which integrates to alpha times the total height gained.)")
    print("  Rearranged:")
    print()
    print("      height gained = (B0 - c0 * T) / alpha")
    print()
    print("  T only appears as a PENALTY. A bigger dose grows the child")
    print("  faster, so the tank hits empty sooner, so T is SMALLER, so less")
    print("  of the tank leaked away on the time-based c0 drain - and the")
    print("  height gained goes UP. And when the timer closes the plates")
    print("  instead, T is fixed and a faster child is simply taller.")
    print()
    print("  So in BOTH regimes more dose means more height. No value of")
    print("  alpha can change that. Checking the identity numerically:")
    print()
    a_demo = 0.03
    print(f"{'dose':>7}{'T (years)':>11}{'gain (cm)':>11}"
          f"{'c0*T + alpha*gain':>20}")
    for d in (1.0, 4.0, 10.0):
        r = final_height(d, a_demo)
        T = r["closure_age"] - P.AGE0_YEARS
        gain = r["final_height"] - P.H0_CM
        print(f"{d:>6.0f}x{T:>11.4f}{gain:>11.3f}"
              f"{P.C0_PER_YEAR * T + a_demo * gain:>20.6f}")
    print(f"{'':>29}{'B0 = ':>15}{P.B0_FUEL:.6f}")
    print()

    # --- the beta dial, which CAN do it --------------------------------
    print("-" * 78)
    print("THE BETA DIAL - the one mechanism in the model that CAN")
    print("-" * 78)
    print("  beta is the optional second dial: high IGF-1 makes the puberty")
    print("  clock run fast, so the plates close early.")
    print("      dPhi/dt = 1 + beta * (IGF-1 / I_fb)")
    print()
    print("  This is different in kind from alpha. Alpha's penalty is paid")
    print("  in TIME, which a faster-growing child spends less of. Beta's")
    print("  penalty is paid in IGF-1, which keeps climbing with dose long")
    print("  after growth speed has saturated. So beta can overtake.")
    print()
    print("  BETA STAYS AT 0 BY DEFAULT. This is an exploration of what the")
    print("  model is capable of, not a change to its settings.")
    print()
    print(f"{'beta':>8}{'peaks at':>11}{'peak ht':>10}{'ht at 10x':>11}"
          f"{'lost by 10x':>13}")
    beta_curves = {}
    for b in BETA_SCAN:
        hs = np.array([final_height(d, P.ALPHA_ZERO, beta=b)["final_height"]
                       for d in DOSE_GRID])
        beta_curves[b] = hs
        pk = int(np.argmax(hs))
        print(f"{b:>8.2f}{DOSE_GRID[pk]:>10.2f}x{hs[pk]:>10.2f}{hs[-1]:>11.2f}"
              f"{hs[pk] - hs[-1]:>13.2f}"
              + ("   <- turns over" if pk < len(DOSE_GRID) - 1 else ""))
    print()
    turning = [b for b in BETA_SCAN
               if int(np.argmax(beta_curves[b])) < len(DOSE_GRID) - 1]
    if turning:
        b0 = min(turning)
        hs = beta_curves[b0]
        pk = int(np.argmax(hs))
        print(f"  ANSWER: with beta at or above {b0:g}, extra hormone does")
        print(f"  start taking height away. At beta = {b0:g} the best dose is")
        print(f"  {DOSE_GRID[pk]:.2f}x, and pushing on to 10x costs "
              f"{hs[pk] - hs[-1]:.2f} cm.")
    else:
        print("  No beta in the scanned range produces a downturn either.")
    print()

    # --- sanity checks -------------------------------------------------
    print("-" * 78)
    print("SANITY CHECKS")
    print("-" * 78)

    def check(name, passed, detail=""):
        print(f"  [{'PASS' if passed else 'FAIL'}] {name}"
              + (f"  -- {detail}" if detail else ""))
        return passed

    ok = True
    untreated = final_height(0.0, P.ALPHA_ZERO)["final_height"]
    ok &= check("dose 0x reproduces the untreated baseline at every alpha",
                all(abs(results[a][0] - untreated) < 1e-9 for a in ALPHAS),
                f"{untreated:.2f} cm")
    ok &= check("harm never falls as dose rises",
                bool(np.all(np.diff(harm) >= -1e-12)))
    ok &= check("IGF-1 never falls as dose rises",
                bool(np.all(np.diff(igf) >= -1e-9)))
    ok &= check("a bigger alpha never gives a taller adult, at any dose",
                bool(np.all(results[ALPHAS[0]] >= results[ALPHAS[1]] - 1e-9)
                     and np.all(results[ALPHAS[1]] >= results[ALPHAS[2]] - 1e-9)))
    ok &= check("the plates never close after the puberty timer",
                all(bool(np.all(closure[a] <= P.T_PUBERTY_YEARS + 1e-9))
                    for a in ALPHAS))
    # Cross-stage consistency: the 1x point of this sweep must agree with
    # running the 1x scenario on its own, the way Stage 2 does. Computed
    # live rather than compared against a frozen number - a literal here
    # goes stale the moment any parameter is refitted, and then reports a
    # failure that is really just an out-of-date expectation.
    i1 = int(np.argmin(np.abs(DOSE_GRID - 1.0)))
    standalone = M.daily_steady_cycle(P.BASE_DOSE_MG_PER_KG_PER_DAY, P.W0_KG,
                                      P.S0_DEFICIENT_UG_PER_DAY)
    stage2_value = G.simulate_growth(standalone["I_cycle"],
                                     standalone["I_mean"],
                                     alpha=P.ALPHA_ZERO)["final_height"]
    ok &= check("the 1x point on the sweep matches a standalone Stage 2 run",
                abs(results[P.ALPHA_ZERO][i1] - stage2_value) < 0.01,
                f"sweep {results[P.ALPHA_ZERO][i1]:.3f} cm vs "
                f"standalone {stage2_value:.3f} cm")

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    make_plots(results, harm, igf, closure, clin_x)
    make_beta_plot(beta_curves, clin_x)
    print("Figures written to figures/stage3_dose_sweep.png")
    print("                  and figures/stage3_beta.png")


def make_plots(results, harm, igf, closure, clin_x):
    fig, axes = plt.subplots(3, 1, figsize=(9, 11), sharex=True)
    ax_h, ax_harm, ax_c = axes

    # --- panel 1: final height vs dose --------------------------------
    for slot, a in enumerate(ALPHAS):
        # A legend, not end-labels: the alpha = 0 and alpha = ALPHA_MEDIUM
        # curves finish 0.1 cm apart, which is less than the height of the
        # text, so end-labels would sit on top of each other.
        ax_h.plot(DOSE_GRID, results[a], color=SERIES[slot],
                  label=f"alpha = {a:g}")
        d95 = stops_helping_dose(DOSE_GRID, results[a])
        if d95 is not None:
            ax_h.plot([d95], [np.interp(d95, DOSE_GRID, results[a])],
                      marker="o", markersize=7, color=SERIES[slot],
                      markeredgecolor="white", markeredgewidth=1.5)
    ax_h.legend(loc="lower right", frameon=False, fontsize=9,
                handlelength=1.6, borderaxespad=1.2)
    ax_h.set_ylabel("final adult height (cm)")
    ax_h.set_title("Final height vs dose - the curve flattens, it never turns down",
                   loc="left", fontsize=12, pad=10)
    ax_h.annotate("dots mark where 95% of the\ntotal benefit has been reached",
                  xy=(3.1, 150), fontsize=9, color=TEXT_SECONDARY)

    # --- panel 2: the harm metric -------------------------------------
    ax_harm.plot(DOSE_GRID, harm, color=WARN)
    ax_harm.fill_between(DOSE_GRID, 0, harm, color=WARN, alpha=0.10)
    ax_harm.set_ylabel("fraction of the day\nIGF-1 is above normal")
    ax_harm.set_ylim(-0.03, 1.08)
    ax_harm.set_title(f"Harm metric vs dose - the same for every alpha, because "
                      f"the plates\ndo not affect IGF-1 "
                      f"(threshold {P.I_UPPER_NORMAL_NG_PER_ML:.0f} ng/mL, ASSUMED)",
                      loc="left", fontsize=12, pad=10)

    # --- panel 3: when the plates close -------------------------------
    for slot, a in enumerate(ALPHAS):
        ax_c.plot(DOSE_GRID, closure[a], color=SERIES[slot])
        ax_c.annotate(f"alpha = {a:g}", color=SERIES[slot], fontsize=9,
                      fontweight="bold",
                      xy=(DOSE_GRID[-1], closure[a][-1]),
                      xytext=(6, 0), textcoords="offset points", va="center")
    ax_c.set_ylabel("age the plates close (years)")
    ax_c.set_xlabel("dose (multiples of the 1x replacement dose)")
    ax_c.set_title("Age at plate closure - higher doses do close the plates "
                   "earlier,\njust not earlier enough to cost height",
                   loc="left", fontsize=12, pad=10)

    # --- shared annotations -------------------------------------------
    for ax in axes:
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)
        ax.axvline(1.0, color=TEXT_SECONDARY, linewidth=1.0, linestyle=":")
        ax.axvline(clin_x, color=ACCENT, linewidth=1.0, linestyle=":")
    ax_h.annotate("1x\nreplacement", xy=(1.15, 139), fontsize=9,
                  color=TEXT_SECONDARY)
    ax_h.annotate(f"{clin_x:.1f}x = the commonly\nquoted clinical figure",
                  xy=(clin_x + 0.15, 143), fontsize=9, color=ACCENT)
    ax_h.set_xlim(-0.3, 11.4)

    fig.suptitle("Stage 3 - does extra growth hormone ever stop helping?\n"
                 "Subject: a GH-deficient 11-year-old boy. Experimental "
                 "curiosity. The hormone half is entirely ASSUMED. Not medical advice.",
                 fontsize=11, color=TEXT_SECONDARY, y=0.997)
    fig.tight_layout(rect=(0, 0, 0.9, 0.95))
    fig.savefig("figures/stage3_dose_sweep.png", dpi=150)
    plt.close(fig)


def make_beta_plot(beta_curves, clin_x):
    """
    The one chart that shows extra hormone actively costing height.

    Five beta values, so five lines - the categorical palette is used in
    fixed slot order, and each line is named at its own end.
    """
    palette = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
    fig, ax = plt.subplots(figsize=(9, 5.6))

    for slot, (b, hs) in enumerate(sorted(beta_curves.items())):
        ax.plot(DOSE_GRID, hs, color=palette[slot])
        ax.annotate(f"beta = {b:g}", color=palette[slot], fontsize=9,
                    fontweight="bold", xy=(DOSE_GRID[-1], hs[-1]),
                    xytext=(6, 0), textcoords="offset points", va="center")
        pk = int(np.argmax(hs))
        if pk < len(DOSE_GRID) - 1:
            ax.plot([DOSE_GRID[pk]], [hs[pk]], marker="v", markersize=8,
                    color=palette[slot], markeredgecolor="white",
                    markeredgewidth=1.5)

    ax.axvline(1.0, color=TEXT_SECONDARY, linewidth=1.0, linestyle=":")
    ax.annotate("1x replacement", xy=(1.15, ax.get_ylim()[0] + 1.2),
                fontsize=9, color=TEXT_SECONDARY)
    ax.grid(axis="y", alpha=0.9)
    ax.set_axisbelow(True)
    ax.set_xlim(-0.3, 11.6)
    ax.set_xlabel("dose (multiples of the 1x replacement dose)")
    ax.set_ylabel("final adult height (cm)")
    ax.set_title("Turning on beta: now extra hormone DOES take height away\n"
                 "Triangles mark the best dose. Beta is OFF (0) by default - "
                 "this is an exploration.",
                 loc="left", fontsize=12, pad=10)
    fig.tight_layout(rect=(0, 0, 0.9, 1))
    fig.savefig("figures/stage3_beta.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
