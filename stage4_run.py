"""
stage4_run.py
=============

Stage 4: the child's body weight is no longer frozen. He gets heavier as
he grows, and the dose - set in mg per kg per day - follows that
weight upward. Then the whole question is re-asked across a grid of
different starting weights and heights.

Run it with:   python3 stage4_run.py     (takes a couple of minutes)

THE WEIGHT EQUATION, AND WHY
----------------------------
    W(t) = W0 * (H(t) / H0) ** 3

Weight is volume-like, height is a length. A child who grew while keeping
the same body shape would gain weight as the cube of height - geometric
similarity. The obvious alternative, holding BMI constant, is an exponent
of 2, and that is wrong: BMI rises through childhood, which requires an
exponent above 2. For this boy, an exponent of 3 takes BMI from 16.4 at
132 cm to about 20.3 at 164 cm, which is a believable path. Full
reasoning in growth.weight_from_height.

HOW THE DOSE FOLLOWS THE WEIGHT
-------------------------------
The dose is set in mg/kg/day, so the milligrams actually injected rise
as the child gets heavier. Two effects then nearly cancel: a heavier
child gets more hormone, but it is diluted into a proportionally bigger
volume. What does not cancel is the body's OWN GH output, which is an
absolute amount per day and so becomes more dilute as he grows. The net
result is a slight downward drift in IGF-1 over the years at a fixed
mg/kg dose - strongest in the untreated child, who has nothing else.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import params as P
import pk_igf as M
import growth as G


TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
ACCENT = "#6a4ce2"
WARN = "#ec4647"
# Single-hue sequential ramp for the heat maps (light -> dark = low -> high).
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": TEXT_SECONDARY, "axes.labelcolor": TEXT_PRIMARY,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": TEXT_PRIMARY, "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY, "font.size": 10,
    "grid.color": "#e8e8e8", "grid.linewidth": 0.8, "lines.linewidth": 2.0,
})

DOSE_GRID = np.linspace(0.0, 10.0, 21)       # 0x to 10x in steps of 0.5x
WEIGHT_GRID = np.linspace(15.0, 105.0, 19)   # kg, spans every child in the grid

START_HEIGHTS_CM = [125.0, P.H0_CM, 140.0, 148.0]
START_WEIGHTS_KG = [22.0, P.W0_KG, 36.0, 44.0]


# ---------------------------------------------------------------------
# The lookup table
# ---------------------------------------------------------------------

def build_lookup(dose_multiplier):
    """
    Run the fast GH/IGF-1 model at one mg/kg dose across a range of body
    weights, and return what the slow model needs as arrays.

    This is the Stage 2 timescale trick extended by one dimension. There
    the settled daily cycle depended on dose alone; now it depends on
    dose AND weight, so we tabulate it over weight once and interpolate.
    Every (starting weight, starting height) cell in the grid reuses the
    same table, which is what makes the grid affordable.
    """
    dose = dose_multiplier * P.BASE_DOSE_MG_PER_KG_PER_DAY
    f, i, h = [], [], []
    for w in WEIGHT_GRID:
        c = M.daily_steady_cycle(dose, w, P.S0_DEFICIENT_UG_PER_DAY,
                                 spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                                 dt=P.STAGE4_FAST_DT_DAYS)
        f.append(G.effective_f(c["I_cycle"]))
        i.append(c["I_mean"])
        h.append(c["harm"])
    return np.array(f), np.array(i), np.array(h)


_LOOKUPS = {}


def lookup_for(dose_multiplier):
    if dose_multiplier not in _LOOKUPS:
        _LOOKUPS[dose_multiplier] = build_lookup(dose_multiplier)
    return _LOOKUPS[dose_multiplier]


def run(dose_multiplier, h0, w0, alpha=P.ALPHA_ZERO, beta=P.BETA_PUBERTY_ACCEL):
    f, i, h = lookup_for(dose_multiplier)
    return G.simulate_growth_dynamic(WEIGHT_GRID, f, i, h,
                                     alpha=alpha, beta=beta, h0=h0, w0=w0)


def stops_helping(doses, heights, fraction=0.95):
    """
    The dose reaching `fraction` of the sweep's total height gain, found
    by INTERPOLATING between grid points rather than snapping to one.

    Snapping to the nearest sampled dose quantises the answer to the grid
    spacing, which here is 0.5x - coarse enough to make genuinely
    different children report an identical "3.00x" and hide the variation
    we are trying to measure. Interpolating recovers it.
    """
    gains = heights - heights[0]
    if gains.max() <= 0:
        return None
    target = fraction * gains.max()
    k = int(np.argmax(gains >= target))
    if k == 0:
        return float(doses[0])
    # Straight-line interpolation between the last point below the target
    # and the first point at or above it.
    g0, g1 = gains[k - 1], gains[k]
    frac = 0.0 if g1 == g0 else (target - g0) / (g1 - g0)
    return float(doses[k - 1] + frac * (doses[k] - doses[k - 1]))


# ---------------------------------------------------------------------

def main():
    print("=" * 78)
    print("STAGE 4: weight grows with the child, and the dose follows it")
    print("=" * 78)
    print("Weight equation:  W(t) = W0 * (H(t)/H0)**"
          f"{P.WEIGHT_HEIGHT_EXPONENT:g}   (geometric similarity)")
    print(f"Real subject: boy, age {P.AGE0_YEARS:.0f}, {P.H0_CM:.2f} cm, "
          f"{P.W0_KG:.2f} kg")
    print()
    print("Building the IGF-1 lookup table over body weight "
          f"({len(DOSE_GRID)} doses x {len(WEIGHT_GRID)} weights)...")

    # --- the real child, treated at 1x --------------------------------
    real = run(1.0, P.H0_CM, P.W0_KG)
    untreated = run(0.0, P.H0_CM, P.W0_KG)

    print()
    print("-" * 78)
    print("THE REAL CHILD AT 1x, WITH THE DOSE TRACKING HIS WEIGHT")
    print("-" * 78)
    print(f"{'age':>6}{'height':>9}{'weight':>9}{'BMI':>7}"
          f"{'mg/day':>9}{'mg/week':>9}{'IGF-1':>8}")
    for target_age in [11, 12, 13, 14, 15, 16, 17, 17.5]:
        k = int(np.argmin(np.abs(real["age"] - target_age)))
        if real["age"][k] > real["closure_age"] + 1e-9:
            continue
        w = real["weight"][k]
        hgt = real["height"][k]
        mgd = P.BASE_DOSE_MG_PER_KG_PER_DAY * w
        print(f"{real['age'][k]:>6.1f}{hgt:>9.1f}{w:>9.1f}"
              f"{w / (hgt / 100) ** 2:>7.1f}{mgd:>9.3f}{mgd * 7:>9.2f}"
              f"{real['igf'][k]:>8.0f}")
    print()
    print(f"  Dose rises from {P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG:.3f} "
          f"to {P.BASE_DOSE_MG_PER_KG_PER_DAY * real['final_weight']:.3f} mg/day "
          f"as he grows - a "
          f"{real['final_weight'] / P.W0_KG:.2f}x increase, tracking weight.")
    print(f"  IGF-1 drifts from {real['igf'][0]:.0f} to "
          f"{real['igf'][-1]:.0f} ng/mL over the same period.")
    print(f"  Final: {real['final_height']:.1f} cm, "
          f"{real['final_weight']:.1f} kg at age {real['closure_age']:.2f}.")
    print(f"  Untreated, for comparison: {untreated['final_height']:.1f} cm, "
          f"{untreated['final_weight']:.1f} kg.")
    print()

    # --- does the growing weight change the answer? --------------------
    print("-" * 78)
    print("DOES LETTING WEIGHT GROW CHANGE THE ANSWER? (vs frozen weight)")
    print("-" * 78)
    heights_dyn = np.array([run(d, P.H0_CM, P.W0_KG)["final_height"]
                            for d in DOSE_GRID])
    static = []
    for d in DOSE_GRID:
        c = M.daily_steady_cycle(d * P.BASE_DOSE_MG_PER_KG_PER_DAY, P.W0_KG,
                                 P.S0_DEFICIENT_UG_PER_DAY,
                                 spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                                 dt=P.STAGE4_FAST_DT_DAYS)
        static.append(G.simulate_growth(c["I_cycle"], c["I_mean"],
                                        alpha=P.ALPHA_ZERO)["final_height"])
    static = np.array(static)
    print(f"{'dose':>6}{'frozen W':>11}{'growing W':>12}{'difference':>12}")
    for d in (0, 1, 2, 4, 8, 10):
        k = int(np.argmin(np.abs(DOSE_GRID - d)))
        print(f"{DOSE_GRID[k]:>5.0f}x{static[k]:>10.1f}cm"
              f"{heights_dyn[k]:>11.1f}cm{heights_dyn[k] - static[k]:>+11.2f}cm")
    print()
    print(f"  'Stops helping' dose: {stops_helping(DOSE_GRID, static):.2f}x "
          f"with frozen weight, "
          f"{stops_helping(DOSE_GRID, heights_dyn):.2f}x with growing weight.")
    print("  Letting weight grow makes every treated child slightly SHORTER,")
    print("  because his own GH output is spread through a bigger body while")
    print("  the mg/kg dose only keeps pace - it never gets ahead.")
    print()

    # --- the grid ------------------------------------------------------
    print("-" * 78)
    print("GRID OF STARTING WEIGHTS AND HEIGHTS")
    print("-" * 78)
    print("'Stops helping' dose (multiples of 1x), by where the child starts:")
    print()
    grid_stop = np.zeros((len(START_WEIGHTS_KG), len(START_HEIGHTS_CM)))
    grid_final = np.zeros_like(grid_stop)
    grid_gain = np.zeros_like(grid_stop)

    for iw, w0 in enumerate(START_WEIGHTS_KG):
        for ih, h0 in enumerate(START_HEIGHTS_CM):
            hs = np.array([run(d, h0, w0)["final_height"] for d in DOSE_GRID])
            grid_stop[iw, ih] = stops_helping(DOSE_GRID, hs)
            k = int(np.argmin(np.abs(DOSE_GRID - grid_stop[iw, ih])))
            grid_final[iw, ih] = hs[k]
            grid_gain[iw, ih] = hs[k] - hs[0]

    hdr = f"{'W0 \\ H0':>10}" + "".join(f"{h:>11.1f}cm"
                                        for h in START_HEIGHTS_CM)
    print(hdr)
    for iw, w0 in enumerate(START_WEIGHTS_KG):
        print(f"{w0:>8.1f}kg" + "".join(f"{grid_stop[iw, ih]:>12.2f}x"
                                        for ih in range(len(START_HEIGHTS_CM))))
    print()
    print("Height GAINED by treating at that dose (cm) - gain, not final")
    print("height, because final height is dominated by where he started:")
    print(hdr)
    for iw, w0 in enumerate(START_WEIGHTS_KG):
        print(f"{w0:>8.1f}kg" + "".join(f"{grid_gain[iw, ih]:>12.1f} "
                                        for ih in range(len(START_HEIGHTS_CM))))
    print()

    spread = grid_stop.max() - grid_stop.min()
    print(f"  The 'stops helping' dose ranges from {grid_stop.min():.3f}x to "
          f"{grid_stop.max():.3f}x across the grid "
          f"(a spread of {spread:.3f}x).")
    print()
    if spread < 0.3:
        print("  That spread is TINY, and that is the finding. Because the")
        print("  dose is already set in mg per kg, a heavier child")
        print("  automatically receives proportionally more hormone, so the")
        print("  dose multiple at which the benefit saturates is almost the")
        print("  same for every body in the grid. Weight-based dosing is")
        print("  doing exactly the job it exists to do.")
        print()
        print("  Starting HEIGHT also barely moves the dose - but it moves")
        print("  final height almost one-for-one, because growth speed in")
        print("  this model does not depend on how tall the child already")
        print("  is. A child who starts 7 cm shorter finishes about 7 cm")
        print("  shorter. In this model the starting deficit is never")
        print("  recovered; treatment restores the RATE, not the lost")
        print("  ground. That is a real limitation worth being explicit")
        print("  about - real catch-up growth is faster than normal for a")
        print("  while, and nothing here reproduces that.")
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
    ok &= check("height never decreases",
                bool(np.all(np.diff(real["height"]) >= -1e-12)))
    ok &= check("weight never decreases",
                bool(np.all(np.diff(real["weight"]) >= -1e-12)))
    ok &= check("weight grows faster than height, so BMI rises",
                (real["final_weight"] / P.W0_KG)
                > (real["final_height"] / P.H0_CM),
                f"weight x{real['final_weight'] / P.W0_KG:.2f} vs "
                f"height x{real['final_height'] / P.H0_CM:.2f}")
    ok &= check("the daily dose in mg rises as the child gets heavier",
                real["final_weight"] > P.W0_KG,
                f"{P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG:.3f} -> "
                f"{P.BASE_DOSE_MG_PER_KG_PER_DAY * real['final_weight']:.3f} mg/day")

    # The regression test that matters: pinning the exponent to 0 freezes
    # weight, and the dynamic model must then reproduce the static one.
    f, i, h = lookup_for(2.0)
    # exponent=0.0 is a real argument now, not a monkeypatch of the module
    # constant: the growth code reads the exponent off the Subject.
    frozen = G.simulate_growth_dynamic(WEIGHT_GRID, f, i, h,
                                       alpha=P.ALPHA_ZERO,
                                       h0=P.H0_CM, w0=P.W0_KG,
                                       exponent=0.0)
    c = M.daily_steady_cycle(2.0 * P.BASE_DOSE_MG_PER_KG_PER_DAY, P.W0_KG,
                             P.S0_DEFICIENT_UG_PER_DAY,
                             spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                             dt=P.STAGE4_FAST_DT_DAYS)
    ref = G.simulate_growth(c["I_cycle"], c["I_mean"], alpha=P.ALPHA_ZERO)
    ok &= check("with the exponent set to 0 (frozen weight) it reproduces "
                "Stage 2",
                abs(frozen["final_height"] - ref["final_height"]) < 0.05,
                f"{frozen['final_height']:.3f} vs {ref['final_height']:.3f} cm")

    ok &= check("a heavier child has lower IGF-1 at the same mg/kg dose",
                run(1.0, P.H0_CM, 44.0)["igf"][0] < run(1.0, P.H0_CM, 22.0)["igf"][0],
                f"{run(1.0, P.H0_CM, 44.0)['igf'][0]:.1f} vs "
                f"{run(1.0, P.H0_CM, 22.0)['igf'][0]:.1f} ng/mL at the start")

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    make_plots(real, untreated, static, heights_dyn, grid_stop, grid_final)
    print("Figure written to figures/stage4_variable_weight.png")


def make_plots(real, untreated, static, heights_dyn, grid_stop, grid_final):
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))
    ax_w, ax_d, ax_cmp, ax_grid = axes.ravel()

    # --- weight and height together, as a BMI story -------------------
    ax_w.plot(real["age"], real["weight"], color=SERIES[0])
    ax_w.annotate("treated at 1x", color=SERIES[0], fontsize=9,
                  fontweight="bold",
                  xy=(real["age"][-1], real["weight"][-1]),
                  xytext=(6, 0), textcoords="offset points", va="center")
    ax_w.plot(untreated["age"], untreated["weight"], color=SERIES[1])
    ax_w.annotate("untreated", color=SERIES[1], fontsize=9, fontweight="bold",
                  xy=(untreated["age"][-1], untreated["weight"][-1]),
                  xytext=(6, 0), textcoords="offset points", va="center")
    ax_w.set_xlabel("age (years)")
    ax_w.set_ylabel("body weight (kg)")
    ax_w.set_title(f"Weight follows height: W = W0 (H/H0)^{P.WEIGHT_HEIGHT_EXPONENT:g}",
                   loc="left", fontsize=11, pad=10)

    # --- the dose tracking weight -------------------------------------
    ax_d.plot(real["age"],
              P.BASE_DOSE_MG_PER_KG_PER_DAY * real["weight"] * 7,
              color=SERIES[0])
    ax_d.annotate("mg per week at 1x", color=SERIES[0], fontsize=9,
                  fontweight="bold",
                  xy=(real["age"][-1],
                      P.BASE_DOSE_MG_PER_KG_PER_DAY * real["weight"][-1] * 7),
                  xytext=(6, 0), textcoords="offset points", va="center")
    ax_d.set_xlabel("age (years)")
    ax_d.set_ylabel("dose given (mg/week)")
    ax_d.set_title("The dose rises with him, because it is mg per kg",
                   loc="left", fontsize=11, pad=10)

    # --- frozen vs growing weight -------------------------------------
    ax_cmp.plot(DOSE_GRID, static, color=SERIES[0])
    ax_cmp.annotate("weight frozen\n(Stages 1-3)", color=SERIES[0], fontsize=9,
                    fontweight="bold", xy=(DOSE_GRID[-1], static[-1]),
                    xytext=(6, 14), textcoords="offset points", va="center")
    ax_cmp.plot(DOSE_GRID, heights_dyn, color=SERIES[1])
    ax_cmp.annotate("weight grows\n(Stage 4)", color=SERIES[1], fontsize=9,
                    fontweight="bold", xy=(DOSE_GRID[-1], heights_dyn[-1]),
                    xytext=(6, -16), textcoords="offset points", va="center")
    ax_cmp.set_xlabel("dose (multiples of 1x)")
    ax_cmp.set_ylabel("final adult height (cm)")
    ax_cmp.set_title("Growing weight costs a little height at every dose",
                     loc="left", fontsize=11, pad=10)
    ax_cmp.set_xlim(-0.3, 11.8)

    # --- the grid, as a heat map --------------------------------------
    lo, hi = grid_stop.min(), grid_stop.max()
    rng = max(hi - lo, 1e-9)
    im = ax_grid.imshow(grid_stop, cmap=_ramp(), vmin=lo - 0.15 * rng,
                        vmax=hi + 0.05 * rng, aspect="auto", origin="lower")
    ax_grid.set_xticks(range(len(START_HEIGHTS_CM)),
                       [f"{h:.0f}" for h in START_HEIGHTS_CM])
    ax_grid.set_yticks(range(len(START_WEIGHTS_KG)),
                       [f"{w:.0f}" for w in START_WEIGHTS_KG])
    ax_grid.set_xlabel("starting height (cm)")
    ax_grid.set_ylabel("starting weight (kg)")
    ax_grid.set_title("'Stops helping' dose across starting bodies\n"
                      "(value in each cell; the real child is circled)",
                      loc="left", fontsize=11, pad=10)
    for iw in range(len(START_WEIGHTS_KG)):
        for ih in range(len(START_HEIGHTS_CM)):
            shade = (grid_stop[iw, ih] - lo) / rng
            ax_grid.text(ih, iw, f"{grid_stop[iw, ih]:.2f}x",
                         ha="center", va="center", fontsize=11,
                         color="white" if shade > 0.55 else TEXT_PRIMARY)
    ax_grid.plot([1], [1], marker="o", markersize=34, markerfacecolor="none",
                 markeredgecolor=WARN, markeredgewidth=2.0)
    ax_grid.grid(False)
    fig.colorbar(im, ax=ax_grid, label="dose multiple", shrink=0.85)

    for ax in (ax_w, ax_d, ax_cmp):
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)

    fig.suptitle("Stage 4 - body weight grows with the child, and the dose "
                 "follows it\nSubject: a GH-deficient 11-year-old boy. "
                 "Experimental curiosity, hormone half ASSUMED. "
                 "Not medical advice.",
                 fontsize=11, color=TEXT_SECONDARY, y=0.995)
    fig.tight_layout(rect=(0, 0, 0.97, 0.93))
    fig.savefig("figures/stage4_variable_weight.png", dpi=150)
    plt.close(fig)


def _ramp():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seq", SEQ)


if __name__ == "__main__":
    main()
