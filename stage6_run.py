"""
stage6_run.py
=============

Stage 6: the model sweet spot, reported from the command line.

Run it with:   python3 stage6_run.py

The app shows the sweet spot for one child at a time. This script runs
it across a grid of children, which is the only way to see something
the single-child view hides: WHICH OF THE TWO RULES fires depends
strongly on age, and the two rules mean completely different things.

  rule (a), "height"  extra hormone has stopped buying height
  rule (b), "igf1"    IGF-1 has left the assumed normal range

Reaching the sweet spot by rule (a) means you have run out of benefit.
Reaching it by rule (b) means you have run into a safety edge while
benefit was still available. Those are not interchangeable, which is
why the app always says which one fired.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import params as P
import subject as S
import simulation as SIM
import sweetspot as SS


SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT_PRIMARY, TEXT_SECONDARY = "#191919", "#666666"
ACCENT, WARN = "#6a4ce2", "#ec4647"

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": TEXT_SECONDARY, "axes.labelcolor": TEXT_PRIMARY,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": TEXT_PRIMARY, "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY, "font.size": 10,
    "grid.color": "#e8e8e8", "grid.linewidth": 0.8, "lines.linewidth": 2.0,
})

AGES = [7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0]
SEXES = ["male", "female"]

RULE_COLOUR = {"height": SERIES[0], "igf1": SERIES[1], None: "#c8c8c8"}


def main():
    print("=" * 78)
    print("STAGE 6: the model sweet spot")
    print("=" * 78)
    print("  The dose at which EITHER a further 10% of dose adds less than")
    print(f"  {SS.SWEET_SPOT_HEIGHT_GAIN_CM:.2f} cm of predicted final "
          f"height, OR IGF-1 first rises above")
    print("  the ASSUMED upper-normal range for that age and sex -")
    print("  whichever comes first.")
    print()
    print("  NOT a recommendation and NOT a dosing instruction. It is a")
    print("  landmark on a curve from a model whose hormone constants are")
    print("  invented. The IGF-1 limit in rule (b) is itself ASSUMED: no")
    print("  real reference table was available, so its shape is invented")
    print("  and anchored on this project's own threshold.")
    print()

    results = {}
    for sex in SEXES:
        for age in AGES:
            subj = S.Subject(age_years=age, sex=sex)
            sweep = SIM.run_sweep(subj)
            results[(sex, age)] = (SS.sweet_spot(sweep, subj), subj, sweep)

    # -----------------------------------------------------------------
    for sex in SEXES:
        print("-" * 78)
        print(f"{sex.upper()}")
        print("-" * 78)
        print(f"{'age':>5}{'sweet spot':>13}{'mg/day':>9}{'rule':>9}"
              f"{'IGF-1 limit':>13}{'height rule':>13}{'IGF-1 rule':>12}")
        for age in AGES:
            s, subj, _ = results[(sex, age)]
            dose = "none" if s["dose"] is None else f"{s['dose']:.4f}"
            mg = ("-" if s["dose"] is None
                  else f"{SIM.daily_mg(subj, s['dose']):.2f}")
            a = "-" if s["dose_height_rule"] is None \
                else f"{s['dose_height_rule']:.4f}"
            b = "-" if s["dose_igf1_rule"] is None \
                else f"{s['dose_igf1_rule']:.4f}"
            print(f"{age:>5.0f}{dose:>13}{mg:>9}{str(s['rule']):>9}"
                  f"{s['igf1_limit']:>13.0f}{a:>13}{b:>12}")
        print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("WHICH RULE DECIDES, AND WHY IT MATTERS")
    print("-" * 78)
    counts = {}
    for key, (s, _, _) in results.items():
        counts[s["rule"]] = counts.get(s["rule"], 0) + 1
    for rule in ("height", "igf1", None):
        if rule in counts:
            print(f"  {str(rule):<8} decides in {counts[rule]:>2} of "
                  f"{len(results)} cases")
    print()
    print("  The IGF-1 rule tends to bind for YOUNGER children, because")
    print("  the assumed normal range is lowest before puberty, so a given")
    print("  IGF-1 level leaves it sooner. Around the pubertal peak the")
    print("  assumed range is widest and this model cannot reach it at any")
    print("  dose on the slider, so the height rule decides instead.")
    print()
    print("  That difference is the point of reporting which rule fired.")
    print("  'Stop, there is no more height to buy' and 'stop, this is")
    print("  outside the normal range' are different statements, and the")
    print("  second one leaves benefit on the table.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("HOW MUCH RESTS ON THE 0.25 cm THRESHOLD IN RULE (a)")
    print("-" * 78)
    subj = S.DEFAULT
    sweep = SIM.run_sweep(subj)
    print(f"  For the reference child ({subj.describe()}):")
    print(f"{'threshold':>12}{'sweet spot':>13}{'rule':>9}")
    for g in (0.05, 0.1, 0.25, 0.5, 1.0):
        s = SS.sweet_spot(sweep, subj, height_gain_cm=g)
        dose = "none" if s["dose"] is None else f"{s['dose']:.4f}"
        print(f"{g:>10.2f}cm{dose:>13}{str(s['rule']):>9}")
    print()
    print("  Like every threshold in this project, it is a judgement call,")
    print("  so it is reported rather than buried. A stricter threshold")
    print("  (demanding more height per 10% of dose) moves the sweet spot")
    print("  down; there is a test that this can never move it up.")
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

    check("every case reports which rule fired",
          all(s["rule"] in ("height", "igf1", None)
              for s, _, _ in results.values()))

    check("when both rules fire, the earlier one is the one reported",
          all(s["dose"] == min(s["dose_height_rule"], s["dose_igf1_rule"])
              for s, _, _ in results.values()
              if s["dose_height_rule"] is not None
              and s["dose_igf1_rule"] is not None))

    check("the sweet spot is always inside the slider's range",
          all(SIM.DOSE_MIN <= s["dose"] <= SIM.DOSE_MAX
              for s, _, _ in results.values() if s["dose"] is not None))

    check("both rules decide somewhere in the grid",
          {"height", "igf1"} <= set(counts),
          f"rules seen: {sorted(str(k) for k in counts)}")

    check("the sweet spot never exceeds the dose that maximises height",
          all(s["dose"] <= sweep_["doses"][int(np.argmax(
              sweep_["final_height"]))] + 1e-12
              for s, _, sweep_ in results.values() if s["dose"] is not None))

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    make_plot(results)
    print("Figure written to figures/stage6_sweet_spot.png")
    return ok


# ---------------------------------------------------------------------

def make_plot(results):
    fig, (ax_d, ax_l) = plt.subplots(1, 2, figsize=(12, 4.6))

    for si, sex in enumerate(SEXES):
        doses = [results[(sex, a)][0]["dose"] for a in AGES]
        rules = [results[(sex, a)][0]["rule"] for a in AGES]
        style = "-" if sex == "male" else "--"
        ax_d.plot(AGES, doses, style, color=TEXT_SECONDARY, linewidth=1.2,
                  zorder=1)
        for a, d, r in zip(AGES, doses, rules):
            if d is not None:
                ax_d.plot([a], [d], marker="o" if sex == "male" else "s",
                          markersize=8, color=RULE_COLOUR[r],
                          markeredgecolor="white", markeredgewidth=1.4,
                          zorder=3)
        ax_d.annotate(sex, xy=(AGES[-1], doses[-1]), xytext=(6, 0),
                      textcoords="offset points", fontsize=9, va="center",
                      color=TEXT_SECONDARY)

    ax_d.plot([], [], marker="o", linestyle="none", color=RULE_COLOUR["height"],
              label="height rule decides")
    ax_d.plot([], [], marker="o", linestyle="none", color=RULE_COLOUR["igf1"],
              label="IGF-1 rule decides")
    ax_d.legend(loc="upper left", frameon=False, fontsize=9)
    ax_d.set_xlabel("age at the start of treatment (years)")
    ax_d.set_ylabel("sweet spot dose (mg/kg/day)")
    ax_d.set_xlim(AGES[0] - 0.4, AGES[-1] + 1.4)
    ax_d.set_title("The model sweet spot, and which rule produced it",
                   loc="left", fontsize=12, pad=10)

    ages = np.linspace(6.0, 19.0, 300)
    for si, sex in enumerate(SEXES):
        ax_l.plot(ages, SS.igf1_upper_normal(ages, sex), color=SERIES[si])
        peak = ages[int(np.argmax(SS.igf1_upper_normal(ages, sex)))]
        ax_l.annotate(sex, xy=(peak, SS.igf1_upper_normal(peak, sex)),
                      xytext=(0, 7), textcoords="offset points",
                      ha="center", fontsize=9, fontweight="bold",
                      color=SERIES[si])

    subj = S.DEFAULT
    reach = SIM.run_sweep(subj)["I_cycles"].max()
    ax_l.axhline(reach, color=WARN, linewidth=1.2, linestyle=":")
    ax_l.annotate(f"highest IGF-1 this model reaches\nat any dose ({reach:.0f})",
                  xy=(6.2, reach), xytext=(0, -8), va="top",
                  textcoords="offset points", fontsize=9, color=WARN)
    ax_l.set_xlabel("age (years)")
    ax_l.set_ylabel("IGF-1 (ng/mL)")
    ax_l.set_title("The ASSUMED upper-normal IGF-1 range\n"
                   "Invented shape, not from a source",
                   loc="left", fontsize=12, pad=10)

    for ax in (ax_d, ax_l):
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)

    fig.suptitle("Stage 6 — the model sweet spot. A landmark on a curve, "
                 "not a recommendation. Not medical advice.",
                 fontsize=12, color=TEXT_SECONDARY, y=0.99)
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    fig.savefig("figures/stage6_sweet_spot.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    import sys
    sys.exit(0 if main() else 1)
