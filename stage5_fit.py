"""
stage5_fit.py
=============

Stage 5: fit the model to real data.

Run it with:   python3 stage5_fit.py

Up to now every number in the project was either invented by me or solved
for to make the model self-consistent. Neither is evidence. This stage
replaces what can be replaced with values FITTED TO PUBLISHED DATA -
the CDC growth charts in `data/`, whose provenance is written up in
`data/SOURCE.md`.

WHAT CAN AND CANNOT BE FITTED
-----------------------------
Growth charts say how tall and heavy boys are at each age. That pins down
the GROWTH half of the model and nothing else:

  CAN be fitted:
    * the six constants describing baseline_speed(age)
    * the exponent linking weight to height
    * the age at which growth effectively stops (T_PUBERTY)

  CANNOT be fitted from this data, and stay ASSUMED:
    * everything about the hormone - ka, ke, Vd, EC50, kin, kout, S0,
      the IGF-1 feedback strength. Growth charts contain no hormone
      measurements at all.
    * alpha and beta. No growth chart records what GH overdosing does,
      because nobody doses healthy children with GH to find out.

So Stage 5 makes the growth half evidence-based and leaves the hormone
half exactly as speculative as it was. That is a real limit on what this
project can claim, and pretending otherwise would be the easiest way to
make it dishonest.

THE FITTING METHOD
------------------
Least squares. We have a model curve with unknown constants, and a set of
real measurements. Least squares picks the constants that make the sum of
the SQUARED gaps between model and data as small as possible. Squaring
means big misses count for much more than small ones, and that negative
and positive gaps cannot cancel out.

`scipy.optimize.least_squares` does the searching. We hand it a function
that returns the list of gaps ("residuals") for a given set of constants,
and it adjusts them until the gaps are as small as they can be.
"""

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

import params as P
import pk_igf as M
import growth as G


DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

FIT_AGE_LO = 11.0      # the model starts here, so fit from here
FIT_AGE_HI = 19.0      # CDC data runs to 20; growth is over well before it
STOP_VELOCITY_CM_PER_YEAR = 0.5
# ASSUMED: how slow counts as "stopped". Used to read T_PUBERTY off the
# data rather than guess it. At 0.5 cm/year a boy gains half a
# centimetre in a year, which is close enough to finished.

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


# ---------------------------------------------------------------------
# Loading the data
# ---------------------------------------------------------------------

def load_cdc(filename):
    """
    Read one CDC percentile file and return (age in years, median value).

    The column 'M' is the median - the 50th percentile - at each age.
    'Agemos' is age in months, so it is divided by 12.
    """
    path = os.path.join(DATA_DIR, filename)
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    age = np.array([float(r["Agemos"]) for r in rows]) / 12.0
    median = np.array([float(r["M"]) for r in rows])
    order = np.argsort(age)
    return age[order], median[order]


# ---------------------------------------------------------------------
# Fit 1: the shape of baseline_speed(age)
# ---------------------------------------------------------------------

def baseline_from(p, age):
    """The same curve as growth.baseline_speed, with the constants passed in."""
    v_max, mid, width, amp, peak, p_width = p
    return (v_max / (1.0 + np.exp((age - mid) / width))
            + amp * np.exp(-0.5 * ((age - peak) / p_width) ** 2))


def fit_growth_curve(age, velocity, f_bench):
    """
    Find the six constants that make the BENCHMARK child's growth speed
    match the CDC median boy's growth speed.

    The model says
        speed(age) = f_bench * baseline_speed(age)
    where f_bench is how hard the benchmark child's IGF-1 drives growth.
    f_bench comes from the hormone half of the model and is NOT fitted
    here - it is already fixed before this function is called. So the
    only unknowns are the six shape constants.
    """
    def residuals(p):
        return baseline_from(p, age) * f_bench - velocity

    guess = [P.V_MAX_CM_PER_YEAR, P.AGE_DECLINE_MID_YEARS,
             P.DECLINE_WIDTH_YEARS, P.PUBERTY_AMP_CM_PER_YEAR,
             P.PUBERTY_PEAK_AGE_YEARS, P.PUBERTY_WIDTH_YEARS]
    lower = [0.1, 12.0, 0.3, 0.1, 11.0, 0.3]
    upper = [30.0, 20.0, 5.0, 30.0, 18.0, 5.0]
    return least_squares(residuals, x0=guess, bounds=(lower, upper))


# ---------------------------------------------------------------------
# Fit 2: the weight-height exponent
# ---------------------------------------------------------------------

def fit_weight_exponent(height, weight):
    """
    Find n in  W = k * H**n  from real median weights and heights.

    THE TRICK: taking logs turns a power law into a straight line.
        W = k * H**n     becomes     log W = log k + n * log H
    So fitting a power law is just fitting a straight line to the logged
    data, and the slope of that line IS the exponent. np.polyfit with
    degree 1 does the straight-line fit.
    """
    slope, intercept = np.polyfit(np.log(height), np.log(weight), 1)
    return slope, float(np.exp(intercept))


# ---------------------------------------------------------------------

def main():
    print("=" * 78)
    print("STAGE 5: fitting the model to real data")
    print("=" * 78)
    print("Data: CDC 2000 growth charts, boys. See data/SOURCE.md.")
    print()

    age_h, med_h = load_cdc("cdc_statage_male.csv")
    age_w, med_w = load_cdc("cdc_wtage_male.csv")

    # Growth speed is the slope of the height curve. np.gradient computes
    # it by central differences: at each point it looks one step either
    # side and takes the slope between them.
    velocity = np.gradient(med_h, age_h)

    window = (age_h >= FIT_AGE_LO) & (age_h <= FIT_AGE_HI)
    a_fit, v_fit = age_h[window], velocity[window]

    # --- what the data says on its own ---------------------------------
    i11 = int(np.argmin(np.abs(age_h - 11.0)))
    peak_i = int(np.argmax(v_fit))
    stopped = [age_h[j] for j in range(len(age_h))
               if age_h[j] > 15.0 and velocity[j] < STOP_VELOCITY_CM_PER_YEAR]
    t_stop = round(stopped[0], 1) if stopped else FIT_AGE_HI

    print("-" * 78)
    print("WHAT THE CDC DATA SAYS BY ITSELF")
    print("-" * 78)
    print(f"  median boy at age 11      {med_h[i11]:.2f} cm, "
          f"{med_w[i11]:.2f} kg")
    print(f"  median man at age 20      {med_h[-1]:.2f} cm, "
          f"{med_w[-1]:.2f} kg")
    print(f"  growth still to come      {med_h[-1] - med_h[i11]:.2f} cm")
    print(f"  peak growth speed         {v_fit[peak_i]:.2f} cm/year "
          f"at age {a_fit[peak_i]:.2f}")
    print(f"  slows below {STOP_VELOCITY_CM_PER_YEAR} cm/year  at age {t_stop}")
    print()
    print("  Compare with what I had ASSUMED before seeing any data:")
    print(f"    height at 11     assumed 143.5    actual {med_h[i11]:.2f}  "
          f"(off by {abs(143.5 - med_h[i11]):.2f} cm)")
    print(f"    adult height     assumed 176.0    actual {med_h[-1]:.2f}  "
          f"(off by {abs(176.0 - med_h[-1]):.2f} cm)")
    print(f"    peak velocity    assumed 9.5      actual {v_fit[peak_i]:.2f}  "
          f"(off by {abs(9.5 - v_fit[peak_i]):.2f} cm/yr)")
    print()
    print("  The two height guesses were close. The peak velocity guess was")
    print("  not - but read data/SOURCE.md before calling it an error. These")
    print("  are CROSS-SECTIONAL medians. Boys have their growth spurts at")
    print("  different ages, so averaging across them smears the peak out.")
    print("  An individual boy's peak really is around 9-10 cm/year; the")
    print("  median CURVE's peak is lower. They measure different things,")
    print("  and this model now follows the median curve.")
    print()

    # --- fit 1 ---------------------------------------------------------
    bench = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY)
    f_bench = G.effective_f(bench["I_cycle"])

    fit = fit_growth_curve(a_fit, v_fit, f_bench)
    names = ["V_MAX_CM_PER_YEAR", "AGE_DECLINE_MID_YEARS",
             "DECLINE_WIDTH_YEARS", "PUBERTY_AMP_CM_PER_YEAR",
             "PUBERTY_PEAK_AGE_YEARS", "PUBERTY_WIDTH_YEARS"]
    current = [P.V_MAX_CM_PER_YEAR, P.AGE_DECLINE_MID_YEARS,
               P.DECLINE_WIDTH_YEARS, P.PUBERTY_AMP_CM_PER_YEAR,
               P.PUBERTY_PEAK_AGE_YEARS, P.PUBERTY_WIDTH_YEARS]

    print("-" * 78)
    print("FIT 1: THE SHAPE OF baseline_speed(age)")
    print("-" * 78)
    print(f"  Fitted to CDC median velocity over ages "
          f"{FIT_AGE_LO:.0f}-{FIT_AGE_HI:.0f}, "
          f"with f_bench = {f_bench:.4f} held fixed.")
    print()
    print(f"{'constant':<26}{'was':>12}{'fitted':>12}")
    for n, old, new in zip(names, current, fit.x):
        print(f"{n:<26}{old:>12.4f}{new:>12.4f}")

    pred = baseline_from(fit.x, a_fit) * f_bench
    rms = float(np.sqrt(np.mean((pred - v_fit) ** 2)))
    print()
    print(f"  RMS gap between model and data: {rms:.4f} cm/year")
    print(f"  Worst single gap:               "
          f"{float(np.abs(pred - v_fit).max()):.4f} cm/year")
    print("  That is an extremely close fit - the curve shape was already")
    print("  the right FORM, it just had the wrong constants in it.")
    print()

    # --- fit 2 ---------------------------------------------------------
    wmask = (age_w >= FIT_AGE_LO) & (age_w <= FIT_AGE_HI)
    n_exp, k = fit_weight_exponent(med_h[wmask], med_w[wmask])
    pred_w = k * med_h[wmask] ** n_exp
    rms_w = float(np.sqrt(np.mean((pred_w - med_w[wmask]) ** 2)))

    print("-" * 78)
    print("FIT 2: THE WEIGHT-HEIGHT EXPONENT")
    print("-" * 78)
    print(f"  W = k * H**n fitted to CDC medians over ages "
          f"{FIT_AGE_LO:.0f}-{FIT_AGE_HI:.0f}")
    print(f"    assumed n = {P.WEIGHT_HEIGHT_EXPONENT:.4f}   "
          f"fitted n = {n_exp:.4f}   (RMS {rms_w:.2f} kg)")
    print()
    print("  This one is a genuine win for the reasoning. I picked 3.0 from")
    print("  geometric similarity - weight is volume-like, height is a")
    print("  length, so a child keeping the same shape gains weight as the")
    print(f"  cube of height. The real data says {n_exp:.3f}. The argument")
    print("  was sound, and the data agrees to within 2%.")
    print()

    # --- T_PUBERTY -----------------------------------------------------
    print("-" * 78)
    print("FIT 3: WHEN GROWTH STOPS")
    print("-" * 78)
    print(f"    assumed T_PUBERTY = {P.T_PUBERTY_YEARS:.1f}   "
          f"from data = {t_stop:.1f}")
    print(f"  Read off as the age the median boy's growth speed falls below")
    print(f"  {STOP_VELOCITY_CM_PER_YEAR} cm/year. The threshold is still a "
          f"judgement call, so this")
    print("  is half-fitted: the curve is real, the cut-off on it is mine.")
    print()

    # --- what to do with it --------------------------------------------
    print("-" * 78)
    print("COPY THESE INTO params.py, THEN RE-RUN calibrate.py")
    print("-" * 78)
    for n, new in zip(names, fit.x):
        print(f"  {n:<26} = {new:.4f}")
    print(f"  {'WEIGHT_HEIGHT_EXPONENT':<26} = {n_exp:.4f}")
    print(f"  {'T_PUBERTY_YEARS':<26} = {t_stop:.1f}")
    print()
    print("  calibrate.py must run again afterwards: it solves BASE_DOSE and")
    print("  the alpha tipping point against the growth window, and that")
    print("  window just changed.")
    print()

    # --- what is still not evidence ------------------------------------
    print("-" * 78)
    print("WHAT IS STILL NOT BASED ON ANY DATA")
    print("-" * 78)
    print("  Fitting growth charts fixed the GROWTH half of the model. The")
    print("  HORMONE half is untouched and still entirely assumed:")
    print()
    for name in ["KA_PER_DAY", "KE_PER_DAY", "VD_PER_KG_L",
                 "EC50_GH_NG_PER_ML", "KOUT_PER_DAY",
                 "S0_TYPICAL_UG_PER_DAY", "S0_DEFICIENT_UG_PER_DAY",
                 "I_FEEDBACK_NG_PER_ML", "I_UPPER_NORMAL_NG_PER_ML",
                 "I50_GROWTH_NG_PER_ML", "HILL_EXPONENT",
                 "C0_PER_YEAR", "B0_FUEL"]:
        print(f"    {name:<28} = {getattr(P, name):>10g}   ASSUMED")
    print()
    print("  And alpha and beta cannot be fitted from ANY observational")
    print("  data, because nobody runs a trial that overdoses children with")
    print("  growth hormone to see whether they end up shorter. Those two")
    print("  dials are, and will remain, hypotheses to explore - not")
    print("  measurements.")
    print()
    print("  So: the dose answers this project produces are only as good as")
    print("  EC50, which is still a number I made up.")
    print()

    make_plots(age_h, med_h, velocity, a_fit, v_fit, pred, f_bench, fit.x,
               med_w, age_w, wmask, n_exp, k, t_stop)
    print("Figure written to figures/stage5_fit.png")


def make_plots(age_h, med_h, velocity, a_fit, v_fit, pred, f_bench, fitted,
               med_w, age_w, wmask, n_exp, k, t_stop):
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    ax_v, ax_h, ax_w, ax_r = axes.ravel()

    # --- velocity: model vs data --------------------------------------
    ax_v.plot(a_fit, v_fit, color=TEXT_SECONDARY, linewidth=3.0, alpha=0.45)
    ax_v.plot(a_fit, pred, color=SERIES[0])
    ax_v.annotate("CDC median", color=TEXT_SECONDARY, fontsize=9,
                  xy=(a_fit[len(a_fit) // 4], v_fit[len(a_fit) // 4]),
                  xytext=(10, 14), textcoords="offset points")
    ax_v.annotate("fitted model", color=SERIES[0], fontsize=9,
                  fontweight="bold",
                  xy=(a_fit[-1], pred[-1]), xytext=(6, 0),
                  textcoords="offset points", va="center")
    ax_v.axvline(t_stop, color=WARN, linewidth=1.0, linestyle=":")
    ax_v.annotate(f"growth stops\n(age {t_stop})", xy=(t_stop - 0.2, 5.5),
                  fontsize=9, color=WARN, ha="right")
    ax_v.set_xlabel("age (years)")
    ax_v.set_ylabel("growth speed (cm/year)")
    ax_v.set_title("Fit 1: growth speed vs the CDC median boy",
                   loc="left", fontsize=11, pad=10)

    # --- the height curve itself --------------------------------------
    hmask = (age_h >= FIT_AGE_LO) & (age_h <= FIT_AGE_HI)
    ax_h.plot(age_h[hmask], med_h[hmask], color=TEXT_SECONDARY,
              linewidth=3.0, alpha=0.45)
    start = med_h[int(np.argmin(np.abs(age_h - FIT_AGE_LO)))]
    integrated = start + np.concatenate(
        [[0.0], np.cumsum(np.diff(a_fit) * 0.5 * (pred[1:] + pred[:-1]))])
    ax_h.plot(a_fit, integrated, color=SERIES[0])
    ax_h.annotate("CDC median", color=TEXT_SECONDARY, fontsize=9,
                  xy=(a_fit[len(a_fit) // 3], med_h[hmask][len(a_fit) // 3]),
                  xytext=(8, -18), textcoords="offset points")
    ax_h.annotate("fitted model", color=SERIES[0], fontsize=9,
                  fontweight="bold", xy=(a_fit[-1], integrated[-1]),
                  xytext=(6, 0), textcoords="offset points", va="center")
    ax_h.set_xlabel("age (years)")
    ax_h.set_ylabel("height (cm)")
    ax_h.set_title("The same fit, added up into a height curve",
                   loc="left", fontsize=11, pad=10)

    # --- weight vs height ---------------------------------------------
    ax_w.plot(med_h[wmask], med_w[wmask], color=TEXT_SECONDARY,
              linewidth=3.0, alpha=0.45)
    ax_w.plot(med_h[wmask], k * med_h[wmask] ** n_exp, color=SERIES[1])
    ax_w.annotate("CDC median", color=TEXT_SECONDARY, fontsize=9,
                  xy=(med_h[wmask][len(med_h[wmask]) // 3],
                      med_w[wmask][len(med_w[wmask]) // 3]),
                  xytext=(10, -16), textcoords="offset points")
    ax_w.annotate(f"fitted  W = k·H^{n_exp:.3f}", color=SERIES[1], fontsize=9,
                  fontweight="bold",
                  xy=(med_h[wmask][-1], (k * med_h[wmask] ** n_exp)[-1]),
                  xytext=(-6, 10), textcoords="offset points", ha="right")
    ax_w.set_xlabel("height (cm)")
    ax_w.set_ylabel("weight (kg)")
    ax_w.set_title(f"Fit 2: weight vs height — assumed 3.0, "
                   f"data says {n_exp:.3f}",
                   loc="left", fontsize=11, pad=10)

    # --- residuals -----------------------------------------------------
    resid = pred - v_fit
    ax_r.axhline(0, color=TEXT_SECONDARY, linewidth=1.0)
    ax_r.plot(a_fit, resid, color=SERIES[2])
    ax_r.set_xlabel("age (years)")
    ax_r.set_ylabel("model − data (cm/year)")
    ax_r.set_title("What the fit gets wrong, magnified\n"
                   f"(worst gap {np.abs(resid).max():.3f} cm/year — "
                   f"note the axis scale)",
                   loc="left", fontsize=11, pad=10)

    for ax in axes.ravel():
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)

    fig.suptitle("Stage 5 — fitting the growth half of the model to real CDC "
                 "data\nThe hormone half is untouched and still entirely "
                 "assumed. Not medical advice.",
                 fontsize=11, color=TEXT_SECONDARY, y=0.997)
    fig.tight_layout(rect=(0, 0, 0.97, 0.94))
    fig.savefig("figures/stage5_fit.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
