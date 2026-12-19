"""
stage7_fit.py
=============

Stage 7: fit the growth half of the model to real reference data, for
BOTH sexes.

Run it with:   python3 stage7_fit.py

WHAT CAN AND CANNOT BE FITTED HERE
----------------------------------
Growth charts record how tall children of each age actually are. They
say nothing whatsoever about growth hormone doses, because the children
measured were not being dosed with anything. So this script can fit:

  * the SHAPE of baseline_speed(age) - how fast an unimpeded child of
    each age grows, including the pubertal spurt
  * the weight-height power law
  * the age at which growth effectively stops

and it cannot fit, and does not try to fit:

  * anything in the hormone half - ka, ke, Vd, EC50, kin, kout, S0,
    the feedback level, the IGF-1 thresholds
  * alpha and beta, which no observational data could ever pin down,
    because nobody runs a trial that overdoses children with growth
    hormone to see whether they end up shorter

So Stage 7 makes the growth half evidence-based and leaves the hormone
half exactly as assumed as it was. That split is reported explicitly at
the end of the run, because it is the honest summary of what this stage
achieved.

BOTH SEXES
----------
Sex is an input to the app, so every constant here is fitted twice,
once per sex, and stored in a per-sex table. The two fits are entirely
independent - nothing about the girls' curve is derived from the boys'.

A GOOD VALIDITY SIGNAL
----------------------
Nothing in this script tells it that girls enter puberty earlier than
boys. The fit is free to put the pubertal bump wherever the data wants
it. It lands about 1.7 years earlier for girls, which is roughly the
real difference. That was not built in, so it is evidence the fitted
shape is tracking something real rather than absorbing noise.

THE FIT WINDOW
--------------
Ages 6 to 19. The window used to start at 11, because the model only
ever described one 11-year-old. Age is now an input, so the curve has
to be honest over a range of starting ages. Widening it from 11 to 6
costs accuracy - RMS goes from about 0.014 to about 0.055 cm/year - but
0.055 cm/year against speeds of 5-9 cm/year is still well under 1%, and
a model that only works for one age is not much use in an app.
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

FIT_AGE_LO = 6.0       # the youngest age the app will accept
FIT_AGE_HI = 19.0      # CDC data runs to 20; growth is over well before it
STOP_VELOCITY_CM_PER_YEAR = 0.5
# ASSUMED: how slow counts as "stopped". Used to read T_PUBERTY off the
# data rather than guess it. At 0.5 cm/year a child gains half a
# centimetre in a year, which is close enough to finished.

SEXES = ("male", "female")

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


def fit_growth_curve(age, velocity, f_bench, peak_guess):
    """
    Find the six constants that make the BENCHMARK child's growth speed
    match the CDC median child's growth speed.

    The model says
        speed(age) = f_bench * baseline_speed(age)
    where f_bench is how hard the benchmark child's IGF-1 drives growth.
    f_bench comes from the hormone half of the model and is NOT fitted
    here - it is already fixed before this function is called. So the
    only unknowns are the six shape constants.

    `peak_guess` is only a STARTING point for the optimiser, read off
    the data itself. The bounds are wide enough (8 to 18) that the fit
    is free to disagree with it, which matters: the earlier female
    pubertal peak has to be something the data produces, not something
    this function assumes.
    """
    def residuals(p):
        return baseline_from(p, age) * f_bench - velocity

    guess = [max(velocity) / max(f_bench, 1e-9), 15.0, 1.2,
             4.0, peak_guess, 1.2]
    # Bounds exist only to keep the optimiser out of nonsense (negative
    # widths, a spurt at age 40). They must NOT be tight enough to do
    # the fitting themselves: a fitted value sitting exactly on a bound
    # means the bound chose it, not the data. Checked for below.
    lower = [0.1, 4.0, 0.3, 0.1, 7.0, 0.3]
    upper = [60.0, 30.0, 12.0, 60.0, 19.0, 8.0]
    fit = least_squares(residuals, x0=guess, bounds=(lower, upper))
    fit.at_bound = [bool(abs(v - lo) < 1e-6 or abs(v - hi) < 1e-6)
                    for v, lo, hi in zip(fit.x, lower, upper)]
    return fit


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
# One sex, end to end
# ---------------------------------------------------------------------

def fit_one_sex(sex, f_bench):
    age_h, med_h = load_cdc(f"cdc_statage_{sex}.csv")
    age_w, med_w = load_cdc(f"cdc_wtage_{sex}.csv")

    # Growth speed is the slope of the height curve. np.gradient computes
    # it by central differences: at each point it looks one step either
    # side and takes the slope between them.
    velocity = np.gradient(med_h, age_h)

    window = (age_h >= FIT_AGE_LO) & (age_h <= FIT_AGE_HI)
    a_fit, v_fit = age_h[window], velocity[window]

    peak_i = int(np.argmax(v_fit))
    stopped = [age_h[j] for j in range(len(age_h))
               if age_h[j] > 14.0 and velocity[j] < STOP_VELOCITY_CM_PER_YEAR]
    t_stop = round(stopped[0], 1) if stopped else FIT_AGE_HI

    fit = fit_growth_curve(a_fit, v_fit, f_bench, a_fit[peak_i])
    pred = baseline_from(fit.x, a_fit) * f_bench
    rms = float(np.sqrt(np.mean((pred - v_fit) ** 2)))
    worst = float(np.abs(pred - v_fit).max())

    wmask = (age_w >= FIT_AGE_LO) & (age_w <= FIT_AGE_HI)
    n_exp, k = fit_weight_exponent(med_h[wmask], med_w[wmask])
    pred_w = k * med_h[wmask] ** n_exp
    rms_w = float(np.sqrt(np.mean((pred_w - med_w[wmask]) ** 2)))

    return {
        "sex": sex,
        "age_h": age_h, "med_h": med_h, "med_w": med_w,
        "velocity": velocity, "a_fit": a_fit, "v_fit": v_fit,
        "pred": pred, "params": fit.x, "rms": rms, "worst": worst,
        "peak_v": float(v_fit[peak_i]), "peak_age": float(a_fit[peak_i]),
        "t_stop": t_stop, "n_exp": float(n_exp), "k": k, "rms_w": rms_w,
        "wmask": wmask, "age_w": age_w, "at_bound": fit.at_bound,
    }


# ---------------------------------------------------------------------

def main():
    print("=" * 78)
    print("STAGE 7: fitting the growth half to real data, both sexes")
    print("=" * 78)
    print("Data: CDC 2000 growth charts, boys and girls. See data/SOURCE.md.")
    print(f"Fit window: ages {FIT_AGE_LO:.0f} to {FIT_AGE_HI:.0f}.")
    print()

    # f_bench is how hard the benchmark (non-deficient) child's IGF-1
    # drives growth. It comes from the hormone half and is fixed before
    # any fitting happens, so the growth fit cannot quietly absorb it.
    bench = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY)
    f_bench = G.effective_f(bench["I_cycle"])
    print(f"  benchmark IGF-1 {bench['I_mean']:.0f} ng/mL  ->  "
          f"f_bench = {f_bench:.4f}")
    print("  (from the hormone half, held fixed through every fit below)")
    print()

    results = {s: fit_one_sex(s, f_bench) for s in SEXES}

    # -----------------------------------------------------------------
    print("-" * 78)
    print("WHAT THE CDC DATA SAYS BY ITSELF")
    print("-" * 78)
    print(f"{'':12}{'ht @11':>9}{'wt @11':>9}{'adult ht':>10}"
          f"{'peak speed':>12}{'at age':>9}{'stops':>8}")
    for s in SEXES:
        r = results[s]
        i11 = int(np.argmin(np.abs(r["age_h"] - 11.0)))
        print(f"  {s:<10}{r['med_h'][i11]:>8.1f}c{r['med_w'][i11]:>8.1f}k"
              f"{r['med_h'][-1]:>9.1f}c{r['peak_v']:>11.2f}"
              f"{r['peak_age']:>9.2f}{r['t_stop']:>8.1f}")
    print()

    m, f = results["male"], results["female"]
    print(f"  The girls' pubertal peak lands "
          f"{m['peak_age'] - f['peak_age']:.2f} years earlier than the")
    print("  boys'. NOTHING in the fit told it to do that - the peak age")
    print("  was free to land anywhere between 8 and 18 for both sexes.")
    print("  Real female puberty does run roughly 1-2 years ahead, so the")
    print("  fit recovering it unprompted is a point in its favour.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("FIT 1: THE SHAPE OF baseline_speed(age)")
    print("-" * 78)
    for s in SEXES:
        r = results[s]
        print(f"  {s}:  RMS gap {r['rms']:.4f} cm/year, "
              f"worst {r['worst']:.4f} cm/year")
    print()
    print("  Against speeds of 5-9 cm/year that is well under 1%. The")
    print("  functional form - a logistic decline plus one Gaussian bump -")
    print("  was already the right SHAPE; it just had the wrong constants.")
    print()

    print("-" * 78)
    print("FIT 2: THE WEIGHT-HEIGHT EXPONENT")
    print("-" * 78)
    for s in SEXES:
        r = results[s]
        print(f"  {s}:  n = {r['n_exp']:.4f}   (RMS {r['rms_w']:.2f} kg)")
    print()
    print("  Both sit just under 3.0, which was the ASSUMED value, picked")
    print("  from geometric similarity: weight is volume-like and height is")
    print("  a length, so a child keeping the same shape gains weight as the")
    print("  cube of height. The reasoning was sound to within a few percent")
    print("  for both sexes, which is a better result than the number alone.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("COPY THIS INTO params.py, THEN RE-RUN calibrate.py")
    print("-" * 78)
    print("GROWTH_CURVE = {")
    for s in SEXES:
        r = results[s]
        v_max, mid, width, amp, peak, p_width = r["params"]
        print(f'    "{s}": dict(')
        print(f"        v_max={v_max:.4f}, decline_mid={mid:.4f}, "
              f"decline_width={width:.4f},")
        print(f"        puberty_amp={amp:.4f}, puberty_peak={peak:.4f}, "
              f"puberty_width={p_width:.4f},")
        print(f"        t_puberty={r['t_stop']:.1f}, "
              f"weight_exponent={r['n_exp']:.4f},")
        print(f"    ),")
    print("}")
    print()
    print("  calibrate.py must run again afterwards: it solves BASE_DOSE and")
    print("  the alpha tipping point against the growth window, and that")
    print("  window just changed.")
    print()

    # -----------------------------------------------------------------
    print("-" * 78)
    print("WHAT IS STILL NOT BASED ON ANY DATA")
    print("-" * 78)
    print("  Fitting growth charts fixed the GROWTH half of the model. The")
    print("  HORMONE half is untouched and still entirely assumed:")
    print()
    for name in ("KA_PER_DAY", "KE_PER_DAY", "VD_PER_KG_L",
                 "EC50_GH_NG_PER_ML", "KOUT_PER_DAY",
                 "S0_TYPICAL_UG_PER_DAY", "S0_DEFICIENT_UG_PER_DAY",
                 "I_FEEDBACK_NG_PER_ML", "I_UPPER_NORMAL_NG_PER_ML",
                 "I50_GROWTH_NG_PER_ML", "HILL_EXPONENT",
                 "C0_PER_YEAR", "B0_FUEL"):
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

    check("both sexes fit to better than 0.1 cm/year RMS",
          all(results[s]["rms"] < 0.1 for s in SEXES),
          ", ".join(f"{s} {results[s]['rms']:.4f}" for s in SEXES))

    check("the female pubertal peak comes earlier than the male one",
          f["peak_age"] < m["peak_age"],
          f"female {f['peak_age']:.2f} vs male {m['peak_age']:.2f}")

    check("girls finish growing before boys",
          f["t_stop"] < m["t_stop"],
          f"female {f['t_stop']} vs male {m['t_stop']}")

    check("both weight exponents are between 2 and 3.5",
          all(2.0 < results[s]["n_exp"] < 3.5 for s in SEXES),
          ", ".join(f"{s} {results[s]['n_exp']:.3f}" for s in SEXES))

    # A fitted value resting exactly on a bound means the bound picked it
    # rather than the data, which would make the "fit" partly a guess.
    check("no fitted constant is pinned against its bound",
          not any(any(results[s]["at_bound"]) for s in SEXES),
          ", ".join(f"{s} {sum(results[s]['at_bound'])} pinned"
                    for s in SEXES))

    check("boys end up taller than girls, as the data has it",
          m["med_h"][-1] > f["med_h"][-1],
          f"{m['med_h'][-1]:.1f} vs {f['med_h'][-1]:.1f} cm")

    print()
    print("ALL SANITY CHECKS PASSED." if ok else "SOME CHECKS FAILED.")
    print()

    make_plots(results, f_bench)
    print("Figure written to figures/stage7_fit.png")
    return ok


# ---------------------------------------------------------------------

def make_plots(results, f_bench):
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    (ax_v, ax_h), (ax_w, ax_r) = axes

    colours = {"male": SERIES[0], "female": SERIES[4 - 3]}

    # --- fitted velocity vs data --------------------------------------
    for s in SEXES:
        r = results[s]
        ax_v.plot(r["a_fit"], r["v_fit"], color="#c8c8c8", linewidth=3.5)
        ax_v.plot(r["a_fit"], r["pred"], color=colours[s], linewidth=2.0,
                  label=f"{s} - fitted model")
        ax_v.annotate(s, xy=(r["peak_age"], r["peak_v"]), xytext=(0, 8),
                      textcoords="offset points", ha="center", fontsize=9,
                      fontweight="bold", color=colours[s])
    ax_v.annotate("thick grey = CDC median", xy=(16.5, 6.0), fontsize=9,
                  color=TEXT_SECONDARY)
    ax_v.set_xlabel("age (years)")
    ax_v.set_ylabel("growth speed (cm/year)")
    ax_v.set_title("Fit 1: growth speed, fitted separately per sex",
                   loc="left", fontsize=12, pad=10)

    # --- height curves -------------------------------------------------
    for s in SEXES:
        r = results[s]
        w = (r["age_h"] >= FIT_AGE_LO) & (r["age_h"] <= FIT_AGE_HI)
        ax_h.plot(r["age_h"][w], r["med_h"][w], color=colours[s],
                  label=f"{s}")
        ax_h.annotate(s, xy=(r["age_h"][w][-1], r["med_h"][w][-1]),
                      xytext=(6, 0), textcoords="offset points",
                      fontsize=9, fontweight="bold", color=colours[s],
                      va="center")
    ax_h.set_xlabel("age (years)")
    ax_h.set_ylabel("height (cm)")
    ax_h.set_xlim(FIT_AGE_LO - 0.3, FIT_AGE_HI + 1.6)
    ax_h.set_title("CDC median height - the curve the fit reproduces",
                   loc="left", fontsize=12, pad=10)

    # --- weight vs height ----------------------------------------------
    for s in SEXES:
        r = results[s]
        wm = r["wmask"]
        ax_w.plot(r["med_h"][wm], r["med_w"][wm], color="#c8c8c8",
                  linewidth=3.5)
        ax_w.plot(r["med_h"][wm], r["k"] * r["med_h"][wm] ** r["n_exp"],
                  color=colours[s], linewidth=2.0)
        ax_w.annotate(f"{s}  n = {r['n_exp']:.3f}",
                      xy=(r["med_h"][wm][-1], r["k"] *
                          r["med_h"][wm][-1] ** r["n_exp"]),
                      xytext=(-4, 8), textcoords="offset points",
                      ha="right", fontsize=9, fontweight="bold",
                      color=colours[s])
    ax_w.set_xlabel("height (cm)")
    ax_w.set_ylabel("weight (kg)")
    ax_w.set_title("Fit 2: weight vs height - assumed 3.0 from geometry",
                   loc="left", fontsize=12, pad=10)

    # --- residuals ------------------------------------------------------
    for s in SEXES:
        r = results[s]
        ax_r.plot(r["a_fit"], r["pred"] - r["v_fit"], color=colours[s])
        ax_r.annotate(s, xy=(r["a_fit"][-1], (r["pred"] - r["v_fit"])[-1]),
                      xytext=(6, 0), textcoords="offset points",
                      fontsize=9, fontweight="bold", color=colours[s],
                      va="center")
    ax_r.axhline(0.0, color=TEXT_PRIMARY, linewidth=1.0)
    ax_r.set_xlim(FIT_AGE_LO - 0.3, FIT_AGE_HI + 1.4)
    ax_r.set_xlabel("age (years)")
    ax_r.set_ylabel("model - data (cm/year)")
    worst = max(results[s]["worst"] for s in SEXES)
    ax_r.set_title(f"What the fit gets wrong, magnified\n"
                   f"(worst gap {worst:.3f} cm/year - note the axis scale)",
                   loc="left", fontsize=12, pad=10)

    for ax in (ax_v, ax_h, ax_w, ax_r):
        ax.grid(axis="y", alpha=0.9)
        ax.set_axisbelow(True)

    fig.suptitle("Stage 7 — fitting the growth half of the model to real CDC "
                 "data, both sexes\n"
                 "The hormone half is untouched and still entirely assumed. "
                 "Not medical advice.",
                 fontsize=12, color=TEXT_SECONDARY, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig("figures/stage7_fit.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    import sys
    sys.exit(0 if main() else 1)
