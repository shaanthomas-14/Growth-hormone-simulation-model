"""
stage2_run.py
=============

Stage 2: adds growth speed and growth-plate closure to the Stage 1 model,
and plots height against age for the scenarios.

The subject is a GH-DEFICIENT child. The "typical child" curve is the
BENCHMARK - the height we are trying to reach - not a second patient.

Run it with:   python3 stage2_run.py
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import params as P
import pk_igf as M
import growth as G


SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
BENCHMARK = "#6a4ce2"
GRID = "#e8e8e8"

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.edgecolor": TEXT_SECONDARY,
    "axes.labelcolor": TEXT_PRIMARY,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "text.color": TEXT_PRIMARY,
    "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY,
    "font.size": 10,
    "grid.color": GRID,
    "grid.linewidth": 0.8,
    "lines.linewidth": 2.0,
})

DOSE_MULTIPLIERS = [0, 1, 2, 4, 8]


def run_scenario(dose_multiplier, s0_ug_per_day, alpha, beta=P.BETA_PUBERTY_ACCEL):
    """Fast model to its daily cycle, then the slow growth model."""
    cycle = M.daily_steady_cycle(
        dose_mg_per_kg_per_day=dose_multiplier * P.BASE_DOSE_MG_PER_KG_PER_DAY,
        weight_kg=P.W0_KG,
        s0_ug_per_day=s0_ug_per_day,
    )
    result = G.simulate_growth(cycle["I_cycle"], cycle["I_mean"],
                               alpha=alpha, beta=beta)
    result.update(igf_mean=cycle["I_mean"], gh_mean=cycle["G_mean"],
                  harm=cycle["harm"])
    return result


def main():
    print("=" * 74)
    print("STAGE 2: growth speed and growth-plate closure")
    print("=" * 74)
    print("Subject:   a GH-DEFICIENT child "
          f"(age {P.AGE0_YEARS:.0f}, {P.W0_KG:.1f} kg, {P.H0_CM:.1f} cm)")
    print("Benchmark: a typical child, untreated - the height we are aiming at")
    print(f"Puberty timer closes the plates at age {P.T_PUBERTY_YEARS:g}.")
    print()

    # -----------------------------------------------------------------
    # Main run: alpha = 0, so the puberty timer alone closes the plates
    # -----------------------------------------------------------------
    scenarios = {m: run_scenario(m, P.S0_DEFICIENT_UG_PER_DAY, P.ALPHA_ZERO)
                 for m in DOSE_MULTIPLIERS}
    benchmark = run_scenario(0, P.S0_TYPICAL_UG_PER_DAY, P.ALPHA_ZERO)

    bench_h = benchmark["final_height"]

    print("-" * 74)
    print(f"RESULTS WITH alpha = 0 (the 'faster growth burns the plate' "
          f"hypothesis OFF)")
    print("-" * 74)
    print(f"{'scenario':<26}{'IGF-1':>8}{'f(I)':>8}{'final ht':>10}"
          f"{'vs bench':>10}{'closed at':>11}{'harm':>7}")
    print(f"{'':<26}{'ng/mL':>8}{'':>8}{'cm':>10}{'cm':>10}{'age':>11}{'frac':>7}")

    rows = [("BENCHMARK typical, 0x", benchmark)] + \
           [(f"GH-deficient, {m}x", scenarios[m]) for m in DOSE_MULTIPLIERS]
    for label, r in rows:
        print(f"{label:<26}{r['igf_mean']:>8.0f}{r['f_eff']:>8.3f}"
              f"{r['final_height']:>10.1f}{r['final_height'] - bench_h:>+10.1f}"
              f"{r['closure_age']:>11.2f}{r['harm']:>7.2f}")
    print()

    # --- the diminishing-returns story, in numbers -------------------
    print("-" * 74)
    print("WHAT EACH DOSE DOUBLING BUYS (alpha = 0)")
    print("-" * 74)
    prev = scenarios[0]["final_height"]
    for m in DOSE_MULTIPLIERS[1:]:
        h = scenarios[m]["final_height"]
        print(f"  going to {m}x:  +{h - prev:5.2f} cm   "
              f"(final height {h:.1f} cm, harm {scenarios[m]['harm']:.2f})")
        prev = h
    print()

    # -----------------------------------------------------------------
    # Does the fuel tank actually do anything? Check all three alphas.
    # -----------------------------------------------------------------
    print("-" * 74)
    print("TURNING THE ALPHA DIAL (full sweep comes in Stage 3)")
    print("-" * 74)
    print(f"{'':<26}" + "".join(f"{'alpha=' + f'{a:g}':>22}"
          for a in (P.ALPHA_ZERO, P.ALPHA_MEDIUM, P.ALPHA_HIGH)))
    print(f"{'scenario':<26}" + "".join(f"{'ht / closed at':>22}" for _ in range(3)))

    alpha_results = {}
    for m in DOSE_MULTIPLIERS:
        cells = []
        for a in (P.ALPHA_ZERO, P.ALPHA_MEDIUM, P.ALPHA_HIGH):
            r = run_scenario(m, P.S0_DEFICIENT_UG_PER_DAY, a)
            alpha_results[(m, a)] = r
            cells.append(f"{r['final_height']:.1f} cm / {r['closure_age']:.2f}")
        print(f"{'GH-deficient, ' + str(m) + 'x':<26}"
              + "".join(f"{c:>22}" for c in cells))
    print()

    # -----------------------------------------------------------------
    # Sanity checks
    # -----------------------------------------------------------------
    print("-" * 74)
    print("SANITY CHECKS")
    print("-" * 74)

    def check(name, passed, detail=""):
        print(f"  [{'PASS' if passed else 'FAIL'}] {name}"
              + (f"  -- {detail}" if detail else ""))
        return passed

    ok = True

    ok &= check(
        "height never decreases, in any scenario",
        all(np.all(np.diff(r["height"]) >= -1e-12)
            for r in list(scenarios.values()) + [benchmark]),
    )

    ok &= check(
        "the plates never close after the puberty timer",
        all(r["closure_age"] <= P.T_PUBERTY_YEARS + 1e-9
            for r in alpha_results.values()),
        f"latest closure seen: "
        f"{max(r['closure_age'] for r in alpha_results.values()):.3f}",
    )

    ok &= check(
        "with alpha = 0 the timer always closes the plates",
        all(alpha_results[(m, P.ALPHA_ZERO)]["closure_reason"] == "puberty timer"
            for m in DOSE_MULTIPLIERS),
    )

    ok &= check(
        "treating the deficient child beats not treating them",
        scenarios[1]["final_height"] > scenarios[0]["final_height"],
        f"{scenarios[0]['final_height']:.1f} -> "
        f"{scenarios[1]['final_height']:.1f} cm",
    )

    ok &= check(
        "a bigger alpha never gives a taller adult",
        all(alpha_results[(m, P.ALPHA_ZERO)]["final_height"]
            >= alpha_results[(m, P.ALPHA_MEDIUM)]["final_height"]
            >= alpha_results[(m, P.ALPHA_HIGH)]["final_height"] - 1e-9
            for m in DOSE_MULTIPLIERS),
    )

    ok &= check(
        "fuel never goes negative",
        all(r["fuel"].min() >= -1e-9 for r in alpha_results.values()),
        f"lowest fuel seen: "
        f"{min(r['fuel'].min() for r in alpha_results.values()):.2e}",
    )

    ok &= check(
        "beta = 0 leaves the puberty timer exactly where it was",
        abs(run_scenario(4, P.S0_DEFICIENT_UG_PER_DAY, P.ALPHA_ZERO,
                         beta=0.0)["closure_age"] - P.T_PUBERTY_YEARS) < 1e-6,
    )

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    make_plots(scenarios, benchmark, alpha_results)
    print("Figure written to figures/stage2_growth.png")


def make_plots(scenarios, benchmark, alpha_results):
    fig, axes = plt.subplots(3, 1, figsize=(9, 11))
    ax_h, ax_v, ax_i = axes

    labels = {0: "0x (untreated)", 1: "1x", 2: "2x", 4: "4x", 8: "8x"}

    # --- panel 1: height vs age --------------------------------------
    # The treated curves land within about 2 cm of each other, which is the
    # headline result but makes end-labels collide. A legend is clearer.
    ax_h.plot(benchmark["age"], benchmark["height"], color=BENCHMARK,
              linewidth=2.0, linestyle="--", label="BENCHMARK typical child")
    for slot, m in enumerate(DOSE_MULTIPLIERS):
        r = scenarios[m]
        ax_h.plot(r["age"], r["height"], color=SERIES[slot], label=labels[m])

    ax_h.axvline(P.T_PUBERTY_YEARS, color=TEXT_SECONDARY, linewidth=1.0,
                 linestyle=":")
    ax_h.annotate(f"puberty timer closes\nthe plates at {P.T_PUBERTY_YEARS:g}",
                  xy=(P.T_PUBERTY_YEARS - 0.2, P.H0_CM + 9), fontsize=9,
                  color=TEXT_SECONDARY, ha="right")
    ax_h.legend(frameon=False, fontsize=9, loc="upper left",
                labelcolor=TEXT_PRIMARY, ncol=2, columnspacing=1.4)
    ax_h.set_title("Height vs age, GH-deficient boy (alpha = 0)",
                   loc="left", fontsize=12, pad=10)
    ax_h.set_ylabel("height (cm)")
    ax_h.set_xlabel("age (years)")

    # --- panel 2: growth speed vs age --------------------------------
    for slot, m in enumerate(DOSE_MULTIPLIERS):
        r = scenarios[m]
        ax_v.plot(r["age"], r["speed"], color=SERIES[slot], label=labels[m])
    ax_v.plot(benchmark["age"], benchmark["speed"], color=BENCHMARK,
              linewidth=2.0, linestyle="--", label="BENCHMARK typical child")
    ax_v.legend(frameon=False, fontsize=9, loc="upper right",
                labelcolor=TEXT_PRIMARY, ncol=2, columnspacing=1.4)
    ax_v.set_title("Growth speed vs age (the curves stop where the plates close)",
                   loc="left", fontsize=12, pad=10)
    ax_v.set_ylabel("growth speed (cm/year)")
    ax_v.set_xlabel("age (years)")

    # --- panel 3: final height vs dose, for the three alphas ---------
    # This is the panel that answers "does extra hormone ever LOWER final
    # height?" - a line that turns downward would mean yes.
    # alpha = 0 and alpha = 0.010 land within half a cm of each other, so
    # their end-labels are nudged apart by hand.
    alpha_styles = [(P.ALPHA_ZERO, f"alpha = {P.ALPHA_ZERO:g}", "#257de0", 9),
                    (P.ALPHA_MEDIUM, f"alpha = {P.ALPHA_MEDIUM:g}", "#f47230", -9),
                    (P.ALPHA_HIGH, f"alpha = {P.ALPHA_HIGH:g}", "#00b894", 0)]
    for a, lab, colour, y_nudge in alpha_styles:
        hs = [alpha_results[(m, a)]["final_height"] for m in DOSE_MULTIPLIERS]
        ax_i.plot(DOSE_MULTIPLIERS, hs, color=colour,
                  marker="o", markersize=5)
        ax_i.annotate(lab, color=colour, fontsize=9, fontweight="bold",
                      xy=(DOSE_MULTIPLIERS[-1], hs[-1]),
                      xytext=(8, y_nudge), textcoords="offset points",
                      va="center")
    ax_i.axhline(benchmark["final_height"], color=BENCHMARK, linewidth=1.5,
                 linestyle="--")
    ax_i.annotate("benchmark adult height", color=BENCHMARK, fontsize=9,
                  xy=(4.0, benchmark["final_height"] + 0.7), va="bottom",
                  ha="center")
    ax_i.set_title("Final height vs dose - a preview of Stage 3",
                   loc="left", fontsize=12, pad=10)
    ax_i.set_ylabel("final height (cm)")
    ax_i.set_xlabel("dose (multiples of the ASSUMED base mg/kg/day)")
    ax_i.set_xticks(DOSE_MULTIPLIERS)

    for ax in axes:
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)
    for ax in (ax_h, ax_v):
        ax.set_xlim(P.AGE0_YEARS, P.T_PUBERTY_YEARS + 0.9)
    ax_i.set_xlim(-0.4, 9.2)

    fig.suptitle("Stage 2 - growth speed and growth-plate closure\n"
                 "Subject: a GH-deficient 11-year-old boy. Experimental curiosity, "
                 "all parameters ASSUMED. Not medical advice.",
                 fontsize=11, color=TEXT_SECONDARY, y=0.996)
    fig.tight_layout(rect=(0, 0, 0.9, 0.955))
    fig.savefig("figures/stage2_growth.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
