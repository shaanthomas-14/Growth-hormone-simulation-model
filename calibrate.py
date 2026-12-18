"""
calibrate.py
============

Works out four constants by solving for them, instead of me guessing and
nudging until the plots looked right.

Run it with:   python3 calibrate.py

It PRINTS the values. It does not write to params.py - the numbers are
copied across by hand so that params.py stays the one honest record of
what every constant is and where it came from.

WHAT IT SOLVES FOR
------------------
  1. V_MAX_CM_PER_YEAR and PUBERTY_AMP_CM_PER_YEAR
        so that a typical boy has a realistic pubertal peak velocity AND
        gains a realistic amount of height between AGE0 and plate closure.

  2. BASE_DOSE_MG_PER_KG_PER_DAY
        so that the 1x dose brings the GH-deficient child's IGF-1 up to
        the level a typical boy sits at. That is what "replacement" means:
        put the missing hormone back, no more. Everything above 1x is then
        genuine excess, which is what the research question is about.

  3. ALPHA_MEDIUM
        the exact tipping point: the alpha at which the fuel tank runs out
        at precisely the moment the puberty timer would have fired. Below
        it the timer decides; above it the tank decides.

CALIBRATION TARGETS (all ASSUMED - see params.py)
-------------------------------------------------
These are the numbers being aimed at. They are placeholders chosen from
general knowledge of how boys grow, not values read off a growth chart in
a source I checked.
"""

import numpy as np

import params as P
import pk_igf as M
import growth as G


# --- the targets --------------------------------------------------------
TARGET_PEAK_VELOCITY_CM_PER_YEAR = 9.5
# ASSUMED. Peak height velocity for a typical boy in mid-puberty.

TARGET_TYPICAL_HEIGHT_AT_AGE0_CM = 143.5
# ASSUMED. Height of a typical 11-year-old boy. Used only to work out how
# much growth is left, so it never enters the patient's own simulation.

TARGET_TYPICAL_ADULT_HEIGHT_CM = 176.0
# ASSUMED. Adult height of a typical man.

TARGET_GAIN_CM = TARGET_TYPICAL_ADULT_HEIGHT_CM - TARGET_TYPICAL_HEIGHT_AT_AGE0_CM


# ---------------------------------------------------------------------
# shapes
# ---------------------------------------------------------------------

def decline_shape(age):
    """The S-shaped slowdown, scaled to peak at 1."""
    return 1.0 / (1.0 + np.exp((age - P.AGE_DECLINE_MID_YEARS)
                               / P.DECLINE_WIDTH_YEARS))


def bump_shape(age):
    """The bell-shaped puberty spurt, scaled to peak at 1."""
    return np.exp(-0.5 * ((age - P.PUBERTY_PEAK_AGE_YEARS)
                          / P.PUBERTY_WIDTH_YEARS) ** 2)


def benchmark_f():
    """
    The fraction of growth potential a TYPICAL boy runs at.

    The benchmark child is this same child with working GH glands: same
    body weight, no injections, normal endogenous output. Only the hormone
    differs, so the comparison isolates the hormone.
    """
    cycle = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY)
    return G.effective_f(cycle["I_cycle"]), cycle["I_mean"]


# ---------------------------------------------------------------------
# 1. the growth curve
# ---------------------------------------------------------------------

def solve_growth_curve(f_bench, n_iter=30):
    """
    Find V_MAX and PUBERTY_AMP that hit both growth targets at once.

    THE TRICK: growth speed is
        velocity(age) = f_bench * ( V * decline_shape(age)
                                  + A * bump_shape(age) )
    which is LINEAR in V and A. Both targets are linear in velocity too:

        peak:  velocity(a*)                  = TARGET_PEAK
        gain:  integral of velocity over age = TARGET_GAIN

    So this is just two linear equations in two unknowns - no optimiser
    needed. The only wrinkle is that a*, the age of peak speed, depends a
    little on V and A themselves. So we guess a*, solve, recompute a*, and
    repeat. It settles in a handful of rounds.
    """
    ages = np.linspace(P.AGE0_YEARS, P.T_PUBERTY_YEARS, 4001)
    d = decline_shape(ages)
    b = bump_shape(ages)

    # The integral of each shape over the growth window, by the trapezium
    # rule: the area under a curve, approximated by thin trapezium strips.
    d_int = np.trapezoid(d, ages)
    b_int = np.trapezoid(b, ages)

    peak_age = P.PUBERTY_PEAK_AGE_YEARS          # starting guess
    V = A = 0.0

    for _ in range(n_iter):
        d_pk = decline_shape(peak_age)
        b_pk = bump_shape(peak_age)

        # [ d_pk   b_pk  ] [V]   [ TARGET_PEAK / f_bench ]
        # [ d_int  b_int ] [A] = [ TARGET_GAIN / f_bench ]
        lhs = np.array([[d_pk, b_pk], [d_int, b_int]])
        rhs = np.array([TARGET_PEAK_VELOCITY_CM_PER_YEAR / f_bench,
                        TARGET_GAIN_CM / f_bench])
        V, A = np.linalg.solve(lhs, rhs)

        new_peak_age = ages[np.argmax(V * d + A * b)]
        if abs(new_peak_age - peak_age) < 1e-6:
            peak_age = new_peak_age
            break
        peak_age = new_peak_age

    return V, A, peak_age


# ---------------------------------------------------------------------
# 2. the replacement dose
# ---------------------------------------------------------------------

def solve_base_dose(target_igf, lo=0.0001, hi=0.2, tol=0.01):
    """
    Find the dose whose settled IGF-1 equals `target_igf`, by BISECTION.

    Bisection is the simplest reliable root-finder. We know the answer
    lies between `lo` and `hi`. Check the midpoint: if it overshoots, the
    answer is in the lower half; if it undershoots, the upper half. Halve
    the bracket and repeat. Each round doubles the precision.

    It works here because IGF-1 rises steadily with dose - no wiggles for
    it to get lost in.
    """
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        igf = M.daily_steady_cycle(mid, P.W0_KG,
                                   P.S0_DEFICIENT_UG_PER_DAY)["I_mean"]
        if abs(igf - target_igf) < tol:
            return mid
        if igf > target_igf:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------
# 3. the alpha tipping point
# ---------------------------------------------------------------------

def solve_alpha_tipping_point(i_cycle, i_mean, lo=0.0, hi=0.2):
    """
    Find the alpha at which the fuel tank empties at exactly the moment
    the puberty timer would have fired.

    Below this alpha the timer closes the plates; above it the tank does.
    Bisection again: too small an alpha leaves fuel to spare at the timer,
    too large an alpha runs out early.
    """
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        r = G.simulate_growth(i_cycle, i_mean, alpha=mid)
        if r["closure_reason"] == "puberty timer":
            lo = mid          # tank still had slack: alpha can go higher
        else:
            hi = mid          # tank ran out first: alpha too high
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------

def main():
    print("=" * 72)
    print("CALIBRATION")
    print("=" * 72)
    print(f"Child: boy, age {P.AGE0_YEARS:.0f}, {P.H0_CM:.2f} cm, "
          f"{P.W0_KG:.2f} kg")
    print(f"Growth window: age {P.AGE0_YEARS:.0f} to "
          f"{P.T_PUBERTY_YEARS:.1f} "
          f"({P.T_PUBERTY_YEARS - P.AGE0_YEARS:.1f} years)")
    print()

    f_bench, igf_bench = benchmark_f()
    print(f"Benchmark (typical GH, same body): IGF-1 {igf_bench:.0f} ng/mL, "
          f"f = {f_bench:.4f}")
    print()

    # --- 1. growth curve ---------------------------------------------
    V, A, peak_age = solve_growth_curve(f_bench)
    print("-" * 72)
    print("1. GROWTH CURVE")
    print("-" * 72)
    print(f"  targets: peak {TARGET_PEAK_VELOCITY_CM_PER_YEAR} cm/yr, "
          f"gain {TARGET_GAIN_CM:.1f} cm over the window")
    print(f"  V_MAX_CM_PER_YEAR       = {V:.4f}")
    print(f"  PUBERTY_AMP_CM_PER_YEAR = {A:.4f}")
    print(f"  (peak speed lands at age {peak_age:.2f})")
    print()

    # --- 2. replacement dose ------------------------------------------
    dose = solve_base_dose(igf_bench)
    print("-" * 72)
    print("2. REPLACEMENT DOSE (the new 1x)")
    print("-" * 72)
    check = M.daily_steady_cycle(dose, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY)
    print(f"  target IGF-1 = {igf_bench:.0f} ng/mL (the benchmark boy's level)")
    print(f"  BASE_DOSE_MG_PER_KG_PER_DAY = {dose:.5f}")
    print(f"    = {dose * P.W0_KG:.3f} mg/day "
          f"= {dose * P.W0_KG * 7:.2f} mg/week "
          f"= {dose * 7:.4f} mg/kg/week")
    print(f"  achieved IGF-1 = {check['I_mean']:.1f} ng/mL, "
          f"harm = {check['harm']:.2f}")
    print()

    # --- 3. alpha ------------------------------------------------------
    # Solved on the BENCHMARK child, so the dial is defined by normal
    # growth rather than by whatever dose we happen to be testing.
    bench_cycle = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY)
    alpha_tip = solve_alpha_tipping_point(bench_cycle["I_cycle"],
                                          bench_cycle["I_mean"])
    print("-" * 72)
    print("3. ALPHA DIAL")
    print("-" * 72)
    print(f"  c0 = {P.C0_PER_YEAR} /year uses "
          f"{P.C0_PER_YEAR * (P.T_PUBERTY_YEARS - P.AGE0_YEARS):.3f} "
          f"of the tank over the window, leaving "
          f"{P.B0_FUEL - P.C0_PER_YEAR * (P.T_PUBERTY_YEARS - P.AGE0_YEARS):.3f}")
    print(f"  ALPHA_MEDIUM (tipping point) = {alpha_tip:.5f}")
    print(f"  ALPHA_HIGH   (2x that)       = {2 * alpha_tip:.5f}")
    print()
    print("Copy these into params.py by hand.")


if __name__ == "__main__":
    main()
