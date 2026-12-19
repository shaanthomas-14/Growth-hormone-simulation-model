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
  1. BASE_DOSE_MG_PER_KG_PER_DAY
        so that the 1x dose brings the GH-deficient child's IGF-1 up to
        the level a typical boy sits at. That is what "replacement" means:
        put the missing hormone back, no more. Everything above 1x is then
        genuine excess, which is what the research question is about.

  2. ALPHA_MEDIUM
        the exact tipping point: the alpha at which the fuel tank runs out
        at precisely the moment the puberty timer would have fired. Below
        it the timer decides; above it the tank decides.

IT NO LONGER SOLVES THE GROWTH CURVE
------------------------------------
V_MAX and PUBERTY_AMP used to be solved here, against targets I had made
up. Since the CDC fit (Stage 7) they are FITTED TO REAL CDC DATA by stage7_fit.py, so
solving them here would throw that away. The division of labour is now:

    stage7_fit.py   constants that real data can pin down
    calibrate.py    constants that only make sense relative to the
                    model's own internals, like "the dose that
                    normalises IGF-1" or "the alpha at the tipping
                    point". No dataset can supply those.

RUN ORDER after changing anything: stage7_fit.py first, then copy its
values into params.py, then this, then copy these values in too.
"""

import params as P
import pk_igf as M
import growth as G


# ---------------------------------------------------------------------
# shapes
# ---------------------------------------------------------------------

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
# 1. the replacement dose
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
# 2. the alpha tipping point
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

    # --- 1. replacement dose ------------------------------------------
    dose = solve_base_dose(igf_bench)
    print("-" * 72)
    print("1. REPLACEMENT DOSE (the 1x reference)")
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

    # --- 2. alpha ------------------------------------------------------
    # Solved on the BENCHMARK child, so the dial is defined by normal
    # growth rather than by whatever dose we happen to be testing.
    bench_cycle = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY)
    alpha_tip = solve_alpha_tipping_point(bench_cycle["I_cycle"],
                                          bench_cycle["I_mean"])
    print("-" * 72)
    print("2. ALPHA DIAL")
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
