"""
stage1_run.py
=============

Runs Stage 1 and answers one question: does the GH -> IGF-1 feedback loop
settle down to a steady state, and does it behave sensibly?

Run it with:   python3 stage1_run.py
"""

import matplotlib
matplotlib.use("Agg")          # draw to files, not to a screen window
import matplotlib.pyplot as plt
import numpy as np

import params as P
import pk_igf as M


# ---------------------------------------------------------------------
# Plot styling
# ---------------------------------------------------------------------
# Categorical colours, used in fixed slot order. These four are a
# validated colourblind-safe set for line charts.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]   # blue, orange, aqua, yellow
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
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


DOSE_MULTIPLIERS = [0, 1, 2, 4]
N_DAYS = 30.0


def main():
    print("=" * 70)
    print("STAGE 1: GH dosing + IGF-1 feedback loop")
    print("=" * 70)
    print(f"Child (ASSUMED placeholders): age {P.AGE0_YEARS:.0f} y, "
          f"{P.W0_KG:.0f} kg, {P.H0_CM:.0f} cm")
    print(f"Volume of distribution Vd = {P.VD_PER_KG_L} L/kg x {P.W0_KG} kg "
          f"= {P.VD_PER_KG_L * P.W0_KG:.2f} L")
    print(f"Base dose (1x) = {P.BASE_DOSE_MG_PER_KG_PER_DAY} mg/kg/day "
          f"= {P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG:.2f} mg/day")
    print()

    # -----------------------------------------------------------------
    # Run: a GH-deficient child at several doses
    # -----------------------------------------------------------------
    runs = {}
    for mult in DOSE_MULTIPLIERS:
        runs[mult] = M.simulate(
            dose_mg_per_kg_per_day=mult * P.BASE_DOSE_MG_PER_KG_PER_DAY,
            weight_kg=P.W0_KG,
            s0_ug_per_day=P.S0_DEFICIENT_UG_PER_DAY,
            n_days=N_DAYS,
        )

    # A typical (non-deficient) untreated child, for reference
    typical = M.simulate(
        dose_mg_per_kg_per_day=0.0,
        weight_kg=P.W0_KG,
        s0_ug_per_day=P.S0_TYPICAL_UG_PER_DAY,
        n_days=N_DAYS,
    )

    # -----------------------------------------------------------------
    # Steady state check
    # -----------------------------------------------------------------
    # "Steady state" for a daily-dosed system does not mean a flat line -
    # it means the daily cycle repeats identically. So the test is:
    # compare the last full day with the day before it.
    print("-" * 70)
    print("STEADY-STATE CHECK (does day 29 look like day 30?)")
    print("-" * 70)
    print(f"{'scenario':<28}{'IGF-1 day29':>13}{'IGF-1 day30':>13}{'change':>10}")

    def day_window(run, day):
        """Boolean mask selecting one 24-hour window from a run."""
        return (run["t"] >= day) & (run["t"] < day + 1)

    all_settled = True
    for label, run in [("typical, untreated", typical)] + \
                      [(f"GHD, {m}x dose", runs[m]) for m in DOSE_MULTIPLIERS]:
        m29 = run["I"][day_window(run, 28)].mean()
        m30 = run["I"][day_window(run, 29)].mean()
        pct = 100.0 * abs(m30 - m29) / max(m30, 1e-9)
        if pct > 1.0:
            all_settled = False
        print(f"{label:<28}{m29:>13.1f}{m30:>13.1f}{pct:>9.2f}%")

    print()
    print("SETTLED." if all_settled else "NOT yet settled - needs longer.")
    print("(Criterion: mean IGF-1 changes by less than 1% from one day to the next.)")
    print()

    # -----------------------------------------------------------------
    # Final-day summary table
    # -----------------------------------------------------------------
    print("-" * 70)
    print("FINAL-DAY VALUES (day 29 to 30, once settled)")
    print("-" * 70)
    print(f"{'scenario':<28}{'mean GH':>10}{'mean IGF-1':>13}"
          f"{'peak IGF-1':>13}{'harm':>8}")
    print(f"{'':<28}{'(ng/mL)':>10}{'(ng/mL)':>13}{'(ng/mL)':>13}{'frac':>8}")

    for label, run in [("typical, untreated", typical)] + \
                      [(f"GHD, {m}x dose", runs[m]) for m in DOSE_MULTIPLIERS]:
        w = day_window(run, 29)
        harm = M.fraction_time_above(run["I"][w])
        print(f"{label:<28}{run['G'][w].mean():>10.2f}"
              f"{run['I'][w].mean():>13.1f}{run['I'][w].max():>13.1f}"
              f"{harm:>8.2f}")
    print()
    print(f"'harm' = fraction of the day with IGF-1 above "
          f"{P.I_UPPER_NORMAL_NG_PER_ML:.0f} ng/mL (ASSUMED threshold).")
    print()

    # -----------------------------------------------------------------
    # Sanity checks
    # -----------------------------------------------------------------
    print("-" * 70)
    print("SANITY CHECKS")
    print("-" * 70)

    def check(name, passed, detail=""):
        print(f"  [{'PASS' if passed else 'FAIL'}] {name}" +
              (f"  -- {detail}" if detail else ""))
        return passed

    ok = True

    # 1. Dose 0 must reproduce the untreated baseline.
    untreated = M.simulate(0.0, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY, N_DAYS)
    ok &= check(
        "dose 0x equals the untreated baseline",
        np.allclose(runs[0]["I"], untreated["I"]),
        f"final IGF-1 {runs[0]['I'][-1]:.3f} vs {untreated['I'][-1]:.3f}",
    )

    # 2. Nothing may go negative.
    worst = min(r[k].min() for r in list(runs.values()) + [typical]
                for k in ("D", "A", "I"))
    ok &= check("no negative hormone levels anywhere",
                worst >= -1e-9, f"most negative value seen: {worst:.3e}")

    # 3. Doubling body weight at the SAME TOTAL dose must dilute the blood
    #    concentration. This is the weight-scaling claim, tested directly.
    total_dose_mg = P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG
    light = M.simulate(total_dose_mg / P.W0_KG,
                       P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY, N_DAYS)
    heavy = M.simulate(total_dose_mg / (2 * P.W0_KG),
                       2 * P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY, N_DAYS)
    wl = day_window(light, 29)
    wh = day_window(heavy, 29)
    g_light = light["G"][wl].mean()
    g_heavy = heavy["G"][wh].mean()
    ok &= check(
        "doubling weight at the same total dose lowers blood GH",
        g_heavy < g_light,
        f"{g_light:.2f} -> {g_heavy:.2f} ng/mL "
        f"(ratio {g_heavy / g_light:.2f}, expect about 0.5)",
    )

    # 4. More dose must mean more IGF-1 (monotonic), even if only barely.
    means = [runs[m]["I"][day_window(runs[m], 29)].mean()
             for m in DOSE_MULTIPLIERS]
    ok &= check("IGF-1 rises monotonically with dose",
                all(b >= a for a, b in zip(means, means[1:])),
                " -> ".join(f"{v:.0f}" for v in means))

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    # -----------------------------------------------------------------
    # Plots
    # -----------------------------------------------------------------
    make_plots(runs, typical)
    print("Figures written to figures/stage1_gh_igf.png")


def make_plots(runs, typical):
    fig, axes = plt.subplots(3, 1, figsize=(9, 10.5))
    ax_gh, ax_zoom, ax_igf = axes

    labels = {0: "0x (untreated)", 1: "1x", 2: "2x", 4: "4x"}

    # --- panel 1: blood GH over the whole run ------------------------
    for slot, m in enumerate(DOSE_MULTIPLIERS):
        r = runs[m]
        ax_gh.plot(r["t"], r["G"], color=SERIES[slot], label=labels[m])
    ax_gh.set_title("Blood GH concentration, GH-deficient child",
                    loc="left", fontsize=12, color=TEXT_PRIMARY, pad=10)
    ax_gh.set_ylabel("GH (ng/mL)")
    ax_gh.set_xlabel("days")
    ax_gh.set_xlim(0, N_DAYS * 1.02)

    # --- panel 2: the last three days, zoomed ------------------------
    # The 30-day view squeezes 30 daily spikes together. Zooming in on the
    # settled part is the only way to actually see the shape of one day.
    for slot, m in enumerate(DOSE_MULTIPLIERS):
        r = runs[m]
        w = r["t"] >= N_DAYS - 3
        ax_zoom.plot(r["t"][w], r["G"][w], color=SERIES[slot], label=labels[m])
    ax_zoom.set_title("Same thing, zoomed to the last 3 days "
                      "(one spike per injection)",
                      loc="left", fontsize=12, color=TEXT_PRIMARY, pad=10)
    ax_zoom.set_ylabel("GH (ng/mL)")
    ax_zoom.set_xlabel("days")
    ax_zoom.set_xlim(N_DAYS - 3, N_DAYS)

    # --- panel 3: IGF-1 ----------------------------------------------
    for slot, m in enumerate(DOSE_MULTIPLIERS):
        r = runs[m]
        ax_igf.plot(r["t"], r["I"], color=SERIES[slot], label=labels[m])
    ax_igf.plot(typical["t"], typical["I"], color=TEXT_SECONDARY,
                linewidth=1.5, linestyle="--",
                label="typical child, untreated")
    ax_igf.axhline(P.I_UPPER_NORMAL_NG_PER_ML, color="#ec4647",
                   linewidth=1.2, linestyle=":")
    ax_igf.annotate(f"upper normal, {P.I_UPPER_NORMAL_NG_PER_ML:.0f} ng/mL\n"
                    f"(ASSUMED threshold)",
                    xy=(5.0, P.I_UPPER_NORMAL_NG_PER_ML),
                    xytext=(6.5, 108.0),
                    color="#ec4647", fontsize=9, va="center",
                    arrowprops=dict(arrowstyle="-", color="#ec4647",
                                    linewidth=0.8))
    ax_igf.set_title("IGF-1 response", loc="left", fontsize=12,
                     color=TEXT_PRIMARY, pad=10)
    ax_igf.set_ylabel("IGF-1 (ng/mL)")
    ax_igf.set_xlabel("days")
    ax_igf.set_xlim(0, N_DAYS * 1.02)
    ax_igf.set_ylim(0, 460)

    # --- direct labels at the right-hand end of each line ------------
    # Colour alone should never be the only way to tell series apart, so
    # each line is also named where it ends. In the GH panel the lines all
    # decay to near zero between injections, so they are labelled at the
    # height of their last PEAK, where they are well separated.
    for slot, m in enumerate(DOSE_MULTIPLIERS):
        last_day = runs[m]["t"] >= N_DAYS - 1
        ax_gh.annotate(labels[m], xy=(N_DAYS, runs[m]["G"][last_day].max()),
                       xytext=(6, 0), textcoords="offset points",
                       color=SERIES[slot], fontsize=9, va="center",
                       fontweight="bold")
        ax_igf.annotate(labels[m], xy=(N_DAYS, runs[m]["I"][-1]),
                        xytext=(6, 0), textcoords="offset points",
                        color=SERIES[slot], fontsize=9, va="center",
                        fontweight="bold")
    # Labelled on the line rather than at the right edge: the benchmark
    # settles at almost exactly the 2x trough, so an end-label would land
    # on top of the "2x" one.
    ax_igf.annotate("typical child, untreated (the benchmark)",
                    xy=(23.0, typical["I"][-1]), xytext=(0, -13),
                    textcoords="offset points",
                    color=TEXT_SECONDARY, fontsize=9, ha="center",
                    va="top")

    for ax in axes:
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)

    # Only the zoom panel keeps a legend: there the lines all converge to
    # near zero at the right edge, so end-labels would pile up. In the
    # other two panels the end-labels do the job on their own.
    ax_zoom.legend(frameon=False, fontsize=9, loc="upper right",
                   labelcolor=TEXT_PRIMARY)

    fig.suptitle("Stage 1 - GH dosing and the IGF-1 feedback loop\n"
                 "Experimental curiosity. Every hormone parameter is ASSUMED. "
                 "Not medical advice.",
                 fontsize=11, color=TEXT_SECONDARY, y=0.995, ha="center")
    fig.tight_layout(rect=(0, 0, 0.94, 0.955))
    fig.savefig("figures/stage1_gh_igf.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
