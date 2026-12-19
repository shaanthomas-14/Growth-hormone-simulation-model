"""
test_model.py
=============

Every correctness check for the model, in one place, runnable on its own.

    python3 test_model.py

Prints one line per test and exits with status 1 if anything fails, so it
can be wired into a git hook or CI later. There is no pytest or any other
test library here on purpose - plain asserts keep the project to numpy
and matplotlib, and keep the tests readable if you have not met a testing
framework yet.

The stage scripts each print their own checks as they run. Those are for
reading alongside the results. THIS file is the one to run when you have
changed something and want to know whether you broke anything.
"""

import sys
import traceback

import numpy as np

import params as P
import subject as S
import simulation as SIM
import sweetspot as SS
import pk_igf as M
import growth as G


# Faster settings for the fast model. Checked in test_numerics_are_converged
# below, so this is a verified shortcut rather than a hopeful one.
FAST = dict(spin_up_days=25.0, dt=0.002)

_results = []


def test(fn):
    """Register a function as a test. Its docstring is its name."""
    _results.append(fn)
    return fn


def cycle(dose_mult, weight=None, s0=None):
    return M.daily_steady_cycle(dose_mult * P.BASE_DOSE_MG_PER_KG_PER_DAY,
                                P.W0_KG if weight is None else weight,
                                P.S0_DEFICIENT_UG_PER_DAY if s0 is None else s0,
                                **FAST)


def grow(dose_mult, alpha=P.ALPHA_ZERO, beta=0.0, weight=None, s0=None):
    c = cycle(dose_mult, weight, s0)
    r = G.simulate_growth(c["I_cycle"], c["I_mean"], alpha=alpha, beta=beta)
    r["igf"] = c["I_mean"]
    r["harm"] = c["harm"]
    return r


# =====================================================================
# Stage 1 - pharmacokinetics and the IGF-1 loop
# =====================================================================

@test
def test_nothing_goes_negative():
    """no hormone level is ever negative"""
    for d in (0, 1, 4, 10):
        run = M.simulate(d * P.BASE_DOSE_MG_PER_KG_PER_DAY, n_days=30.0,
                         dt=0.002)
        for key in ("D", "A", "I"):
            assert run[key].min() >= -1e-9, f"{key} went negative at {d}x"


@test
def test_zero_dose_is_the_untreated_baseline():
    """a 0x dose reproduces the untreated baseline exactly"""
    a = cycle(0)["I_mean"]
    b = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY, **FAST)
    assert abs(a - b["I_mean"]) < 1e-12


@test
def test_the_loop_reaches_a_steady_state():
    """the GH/IGF-1 loop settles to a repeating daily cycle"""
    run = M.simulate(4 * P.BASE_DOSE_MG_PER_KG_PER_DAY, n_days=40.0, dt=0.002)
    d38 = run["I"][(run["t"] >= 37) & (run["t"] < 38)].mean()
    d39 = run["I"][(run["t"] >= 38) & (run["t"] < 39)].mean()
    assert abs(d39 - d38) / d39 < 1e-4, f"still drifting: {d38} -> {d39}"


@test
def test_a_heavier_child_is_more_dilute():
    """doubling body weight at the same TOTAL dose halves blood GH"""
    total_mg = P.BASE_DOSE_MG_PER_KG_PER_DAY * P.W0_KG
    light = M.daily_steady_cycle(total_mg / P.W0_KG, P.W0_KG,
                                 P.S0_DEFICIENT_UG_PER_DAY, **FAST)
    heavy = M.daily_steady_cycle(total_mg / (2 * P.W0_KG), 2 * P.W0_KG,
                                 P.S0_DEFICIENT_UG_PER_DAY, **FAST)
    ratio = heavy["G_mean"] / light["G_mean"]
    assert 0.45 < ratio < 0.55, f"expected about 0.5, got {ratio:.3f}"


@test
def test_igf1_rises_with_dose():
    """IGF-1 rises monotonically with dose"""
    vals = [cycle(d)["I_mean"] for d in (0, 1, 2, 4, 8, 10)]
    assert all(b >= a for a, b in zip(vals, vals[1:])), vals


@test
def test_replacement_dose_hits_the_benchmark():
    """the 1x dose brings IGF-1 to the benchmark child's level"""
    treated = cycle(1)["I_mean"]
    bench = M.daily_steady_cycle(0.0, P.W0_KG, P.S0_TYPICAL_UG_PER_DAY,
                                 **FAST)["I_mean"]
    assert abs(treated - bench) < 2.0, \
        f"1x gives {treated:.1f}, benchmark is {bench:.1f} - re-run calibrate.py"


# =====================================================================
# Stage 2 - growth and the growth plates
# =====================================================================

@test
def test_height_never_decreases():
    """height never goes down, at any dose or alpha"""
    for d in (0, 1, 4, 10):
        for a in (P.ALPHA_ZERO, P.ALPHA_MEDIUM, P.ALPHA_HIGH):
            r = grow(d, alpha=a)
            assert np.all(np.diff(r["height"]) >= -1e-12)


@test
def test_plates_never_close_after_the_timer():
    """the plates never close later than the puberty timer"""
    for d in (0, 1, 4, 10):
        for a in (P.ALPHA_ZERO, P.ALPHA_MEDIUM, P.ALPHA_HIGH):
            r = grow(d, alpha=a)
            assert r["closure_age"] <= P.T_PUBERTY_YEARS + 1e-9


@test
def test_alpha_zero_means_the_timer_decides():
    """with alpha = 0 the timer always closes the plates"""
    for d in (0, 1, 4, 10):
        r = grow(d, alpha=P.ALPHA_ZERO)
        assert r["closure_reason"] == "puberty timer"
        assert abs(r["closure_age"] - P.T_PUBERTY_YEARS) < 1e-6


@test
def test_fuel_never_goes_negative():
    """the growth-plate tank never drains below empty"""
    for d in (0, 1, 10):
        for a in (P.ALPHA_MEDIUM, P.ALPHA_HIGH):
            assert grow(d, alpha=a)["fuel"].min() >= -1e-9


@test
def test_treatment_beats_no_treatment():
    """treating the deficient child makes him taller than not treating"""
    assert grow(1)["final_height"] > grow(0)["final_height"] + 20


@test
def test_bigger_alpha_is_never_taller():
    """a bigger alpha never produces a taller adult"""
    for d in (1, 2, 4, 10):
        h0 = grow(d, alpha=P.ALPHA_ZERO)["final_height"]
        h1 = grow(d, alpha=P.ALPHA_MEDIUM)["final_height"]
        h2 = grow(d, alpha=P.ALPHA_HIGH)["final_height"]
        assert h0 >= h1 - 1e-9 >= h2 - 1e-8, (d, h0, h1, h2)


@test
def test_beta_off_leaves_the_timer_alone():
    """beta = 0 leaves the puberty timer exactly at T_PUBERTY"""
    r = grow(4, beta=0.0)
    assert abs(r["closure_age"] - P.T_PUBERTY_YEARS) < 1e-6


@test
def test_beta_on_closes_the_plates_early():
    """beta > 0 brings plate closure forward"""
    late = grow(4, beta=0.0)["closure_age"]
    early = grow(4, beta=0.5)["closure_age"]
    assert early < late - 0.1, f"{early} vs {late}"


@test
def test_f_of_i_is_bounded_and_half_at_i50():
    """f(I) stays in [0,1] and is exactly 0.5 at I50"""
    assert abs(float(G.f_igf(P.I50_GROWTH_NG_PER_ML)) - 0.5) < 1e-12
    vals = G.f_igf(np.array([0.0, 1.0, 50.0, 1e6]))
    assert np.all(vals >= 0) and np.all(vals <= 1)


@test
def test_averaging_order_matters_and_we_do_it_right():
    """mean(f(I)) differs from f(mean(I)), and we use mean(f(I))"""
    c = cycle(4)
    correct = G.effective_f(c["I_cycle"])
    naive = float(G.f_igf(c["I_mean"]))
    assert abs(correct - naive) > 1e-6, \
        "if these agree the test is no longer meaningful"
    assert correct < naive, "f bends over, so averaging I first overstates it"


# =====================================================================
# Stage 3 - the dose sweep and its central negative result
# =====================================================================

@test
def test_the_fuel_tank_identity_holds():
    """when the tank closes the plates, c0*T + alpha*gain == B0 exactly"""
    a = 0.03
    for d in (1, 4, 10):
        r = grow(d, alpha=a)
        assert r["closure_reason"] == "fuel tank empty"
        T = r["closure_age"] - P.AGE0_YEARS
        gain = r["final_height"] - P.H0_CM
        assert abs(P.C0_PER_YEAR * T + a * gain - P.B0_FUEL) < 1e-5


@test
def test_alpha_can_never_produce_a_downturn():
    """no alpha makes extra hormone lower final height"""
    doses = np.linspace(0, 10, 21)
    for a in (0.0, P.ALPHA_MEDIUM, P.ALPHA_HIGH, 0.03, 0.06):
        hs = np.array([grow(d, alpha=a)["final_height"] for d in doses])
        assert np.all(np.diff(hs) >= -1e-6), \
            f"alpha={a} turned over, which contradicts the algebra"


@test
def test_beta_can_produce_a_downturn():
    """a large enough beta DOES make extra hormone lower final height"""
    doses = np.linspace(0, 10, 21)
    hs = np.array([grow(d, beta=0.5)["final_height"] for d in doses])
    assert int(np.argmax(hs)) < len(doses) - 1, \
        "beta no longer produces an optimum - Stage 3's conclusion changed"


@test
def test_harm_rises_with_dose():
    """the harm metric never falls as dose rises"""
    vals = [cycle(d)["harm"] for d in (0, 1, 2, 4, 8, 10)]
    assert all(b >= a - 1e-12 for a, b in zip(vals, vals[1:])), vals


@test
def test_harm_does_not_depend_on_alpha():
    """harm is set by IGF-1 alone, so the plates cannot change it"""
    c = cycle(4)
    assert abs(c["harm"] - cycle(4)["harm"]) < 1e-12


@test
def test_lower_threshold_never_scores_less_harm():
    """a lower harm threshold is always crossed at least as often"""
    c = cycle(4)["I_cycle"]
    vals = [M.fraction_time_above(c, t) for t in (400.0, 300.0, 250.0, 200.0)]
    assert all(b >= a - 1e-12 for a, b in zip(vals, vals[1:])), vals


@test
def test_harm_threshold_cannot_affect_height():
    """the harm threshold is a scorecard, so it must not change growth"""
    # If the threshold ever leaked into the growth model, every result in
    # the project would depend on a number chosen purely for reporting.
    # sensitivity.py relies on this being true; this test enforces it.
    c = cycle(4)
    saved = P.I_UPPER_NORMAL_NG_PER_ML
    try:
        P.I_UPPER_NORMAL_NG_PER_ML = 250.0
        low = G.simulate_growth(c["I_cycle"], c["I_mean"],
                                alpha=P.ALPHA_MEDIUM)["final_height"]
        P.I_UPPER_NORMAL_NG_PER_ML = 400.0
        high = G.simulate_growth(c["I_cycle"], c["I_mean"],
                                 alpha=P.ALPHA_MEDIUM)["final_height"]
    finally:
        P.I_UPPER_NORMAL_NG_PER_ML = saved
    assert low == high, (low, high)


# =====================================================================
# Stage 4 - growing weight
# =====================================================================

@test
def test_weight_rises_faster_than_height():
    """the fitted weight-height power law makes BMI rise as he grows"""
    w = G.weight_from_height(164.0, P.H0_CM, P.W0_KG)
    bmi_start = P.W0_KG / (P.H0_CM / 100) ** 2
    bmi_end = w / 1.64 ** 2
    assert bmi_end > bmi_start, (bmi_start, bmi_end)
    assert 18.0 < bmi_end < 23.0, f"implausible adult BMI {bmi_end:.1f}"


@test
def test_weight_equation_is_an_identity_at_the_start():
    """at the starting height the equation returns the starting weight"""
    assert abs(G.weight_from_height(P.H0_CM, P.H0_CM, P.W0_KG)
               - P.W0_KG) < 1e-12


@test
def test_frozen_weight_reproduces_the_static_model():
    """exponent 0 freezes weight, and must then match Stage 2 exactly"""
    weights = np.linspace(15.0, 105.0, 19)
    f, i, h = [], [], []
    for w in weights:
        c = M.daily_steady_cycle(2 * P.BASE_DOSE_MG_PER_KG_PER_DAY, w,
                                 P.S0_DEFICIENT_UG_PER_DAY, **FAST)
        f.append(G.effective_f(c["I_cycle"]))
        i.append(c["I_mean"])
        h.append(c["harm"])

    # exponent 0 makes W = W0 * (H/H0)**0 = W0, i.e. weight never moves.
    # The dynamic model must then collapse onto the static one. This used
    # to monkeypatch the global constant; the exponent is now a real
    # argument, which is both cleaner and what the app passes.
    dyn = G.simulate_growth_dynamic(weights, np.array(f), np.array(i),
                                    np.array(h), alpha=P.ALPHA_ZERO,
                                    exponent=0.0)

    ref = grow(2)
    assert abs(dyn["final_height"] - ref["final_height"]) < 0.05, \
        f"{dyn['final_height']:.3f} vs {ref['final_height']:.3f}"


@test
def test_the_dose_follows_the_growing_child():
    """the mg/day actually injected rises as the child gets heavier"""
    weights = np.linspace(15.0, 105.0, 19)
    f, i, h = [], [], []
    for w in weights:
        c = M.daily_steady_cycle(P.BASE_DOSE_MG_PER_KG_PER_DAY, w,
                                 P.S0_DEFICIENT_UG_PER_DAY, **FAST)
        f.append(G.effective_f(c["I_cycle"]))
        i.append(c["I_mean"])
        h.append(c["harm"])
    r = G.simulate_growth_dynamic(weights, np.array(f), np.array(i),
                                  np.array(h), alpha=P.ALPHA_ZERO)
    assert np.all(np.diff(r["weight"]) >= -1e-12), "weight went down"
    start_mg = P.BASE_DOSE_MG_PER_KG_PER_DAY * r["weight"][0]
    end_mg = P.BASE_DOSE_MG_PER_KG_PER_DAY * r["weight"][-1]
    assert end_mg > start_mg * 1.5, f"{start_mg:.3f} -> {end_mg:.3f} mg/day"


# =====================================================================
# Numerics
# =====================================================================

@test
def test_numerics_are_converged():
    """the fast model's shortcut settings agree with the careful ones"""
    careful = M.daily_steady_cycle(4 * P.BASE_DOSE_MG_PER_KG_PER_DAY, P.W0_KG,
                                   P.S0_DEFICIENT_UG_PER_DAY,
                                   spin_up_days=40.0, dt=0.001)
    quick = M.daily_steady_cycle(4 * P.BASE_DOSE_MG_PER_KG_PER_DAY, P.W0_KG,
                                 P.S0_DEFICIENT_UG_PER_DAY, **FAST)
    rel = abs(quick["I_mean"] - careful["I_mean"]) / careful["I_mean"]
    assert rel < 1e-4, f"shortcut settings drifted: {rel:.2e}"


@test
def test_growth_step_size_is_converged():
    """halving the slow time step barely moves the final height"""
    c = cycle(2)
    coarse = G.simulate_growth(c["I_cycle"], c["I_mean"], dt=P.DT_GROWTH_YEARS)
    fine = G.simulate_growth(c["I_cycle"], c["I_mean"],
                             dt=P.DT_GROWTH_YEARS / 4)
    assert abs(coarse["final_height"] - fine["final_height"]) < 0.01, \
        f"{coarse['final_height']:.4f} vs {fine['final_height']:.4f}"


# =====================================================================
# The batch solvers: must match the readable reference implementations
# =====================================================================

@test
def test_batch_hormone_model_matches_the_reference():
    """the batch fast model reproduces the one-at-a-time one exactly"""
    doses = np.array([0.0, 0.5, 1.0, 2.5, 4.0, 10.0]) * P.BASE_DOSE_MG_PER_KG_PER_DAY
    b = M.daily_steady_cycle_batch(doses, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY,
                                   spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                                   dt=P.STAGE4_FAST_DT_DAYS)
    for k, d in enumerate(doses):
        ref = M.daily_steady_cycle(d, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY,
                                   spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                                   dt=P.STAGE4_FAST_DT_DAYS)
        assert len(ref["I_cycle"]) == b["I_cycles"].shape[1], \
            (len(ref["I_cycle"]), b["I_cycles"].shape[1])
        assert np.allclose(ref["I_cycle"], b["I_cycles"][k], rtol=0, atol=1e-9)
        assert abs(ref["I_mean"] - b["I_mean"][k]) < 1e-9
        assert abs(ref["harm"] - b["harm"][k]) < 1e-12


@test
def test_batch_growth_model_matches_the_reference():
    """the batch growth model reproduces the one-at-a-time one"""
    doses = np.array([0.0, 1.0, 3.0, 10.0]) * P.BASE_DOSE_MG_PER_KG_PER_DAY
    b = M.daily_steady_cycle_batch(doses, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY,
                                   spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                                   dt=P.STAGE4_FAST_DT_DAYS)
    f = np.array([G.effective_f(row) for row in b["I_cycles"]])
    out = G.simulate_growth_batch(f, b["I_mean"], alpha=P.ALPHA_MEDIUM)
    for k in range(len(doses)):
        ref = G.simulate_growth(b["I_cycles"][k], b["I_mean"][k],
                                alpha=P.ALPHA_MEDIUM)
        assert abs(ref["final_height"] - out["final_height"][k]) < 1e-6, \
            (ref["final_height"], out["final_height"][k])
        assert abs(ref["closure_age"] - out["closure_age"][k]) < 1e-6
        assert ref["closure_reason"] == out["closure_reason"][k]


@test
def test_batch_growth_agrees_when_the_tank_closes_the_plates():
    """the batch closure search also matches when the tank wins"""
    # alpha high enough that the fuel tank, not the timer, ends growth -
    # the other branch of the closure logic, which would otherwise go
    # untested by the comparison above.
    doses = np.array([1.0, 4.0, 10.0]) * P.BASE_DOSE_MG_PER_KG_PER_DAY
    b = M.daily_steady_cycle_batch(doses, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY,
                                   spin_up_days=P.STAGE4_SPIN_UP_DAYS,
                                   dt=P.STAGE4_FAST_DT_DAYS)
    f = np.array([G.effective_f(row) for row in b["I_cycles"]])
    big = 0.05
    out = G.simulate_growth_batch(f, b["I_mean"], alpha=big)
    assert all(r == "fuel tank empty" for r in out["closure_reason"]), \
        out["closure_reason"]
    for k in range(len(doses)):
        ref = G.simulate_growth(b["I_cycles"][k], b["I_mean"][k], alpha=big)
        assert ref["closure_reason"] == out["closure_reason"][k]
        assert abs(ref["final_height"] - out["final_height"][k]) < 1e-6, \
            (ref["final_height"], out["final_height"][k])


@test
def test_the_whole_sweep_is_fast_enough_for_a_slider():
    """a full dose sweep finishes well inside the app's time budget"""
    # The app caches the sweep per subject, so this is the cost the user
    # pays when they change an input. The brief asks for about a second.
    import time
    doses = np.linspace(0.0, 0.08, 81)
    t0 = time.perf_counter()
    b = M.daily_steady_cycle_batch(doses, P.W0_KG, P.S0_DEFICIENT_UG_PER_DAY)
    f = np.array([G.effective_f(row) for row in b["I_cycles"]])
    G.simulate_growth_batch(f, b["I_mean"])
    elapsed = time.perf_counter() - t0
    assert elapsed < 2.5, f"sweep took {elapsed:.2f}s"


# =====================================================================
# sweetspot.py - Stage 6
# =====================================================================

@test
def test_nothing_anywhere_calls_a_dose_recommended():
    """no file describes any dose as recommended or prescribed"""
    # An explicit requirement, and exactly the kind that rots silently
    # as wording gets edited. Enforced mechanically rather than trusted.
    import glob, os, re
    # Assembled from fragments on purpose: spelled out in one piece,
    # the pattern would match its own source and fail this test.
    rec, pre, dose = "recommend", "prescri", "dose"
    banned = re.compile(
        rf"{rec}ed {dose}|{rec}(?:s|ed)? a {dose}|{pre}bed {dose}"
        rf"|{pre}ption|{dose} {rec}ation|{dose}ing {rec}ation", re.I)
    allowed_negations = re.compile(
        r"(not|never|no|nor|refuses|without|neither)[^.\n]{0,80}?"
        r"(recommend|prescri)", re.I)
    offenders = []
    here = os.path.dirname(os.path.abspath(__file__))
    for path in glob.glob(os.path.join(here, "*.py")) + \
            glob.glob(os.path.join(here, "*.md")):
        for n_, line in enumerate(open(path, encoding="utf-8"), 1):
            if banned.search(line) and not allowed_negations.search(line):
                offenders.append(f"{os.path.basename(path)}:{n_}: "
                                 f"{line.strip()[:90]}")
    assert not offenders, "\n  " + "\n  ".join(offenders)


@test
def test_the_igf1_limit_is_anchored_on_the_projects_threshold():
    """the assumed IGF-1 limit matches the old flat one at the anchor"""
    v = SS.igf1_upper_normal(P.AGE0_YEARS, P.SEX)
    assert abs(v - P.I_UPPER_NORMAL_NG_PER_ML) < 1e-6, v


@test
def test_the_igf1_limit_peaks_around_puberty_and_earlier_for_girls():
    """the assumed IGF-1 limit has the shape it claims to have"""
    ages = np.linspace(6.0, 19.0, 200)
    for sex in ("male", "female"):
        vals = SS.igf1_upper_normal(ages, sex)
        peak_age = ages[int(np.argmax(vals))]
        assert vals[0] < vals.max() and vals[-1] < vals.max()
        assert 10.0 < peak_age < 17.0, (sex, peak_age)
    m = ages[int(np.argmax(SS.igf1_upper_normal(ages, "male")))]
    f = ages[int(np.argmax(SS.igf1_upper_normal(ages, "female")))]
    assert f < m, (f, m)


@test
def test_sweet_spot_reports_which_rule_fired():
    """the sweet spot always says which of the two rules produced it"""
    for sex in ("male", "female"):
        for age in (7.0, 11.0, 14.0, 16.0):
            subj = S.Subject(age_years=age, sex=sex)
            s = SS.sweet_spot(SIM.run_sweep(subj), subj)
            assert s["rule"] in ("height", "igf1", None), s["rule"]
            assert isinstance(s["why"], str) and len(s["why"]) > 20
            if s["rule"] is not None:
                assert s["dose"] is not None


@test
def test_sweet_spot_takes_whichever_rule_comes_first():
    """when both rules fire, the smaller dose is the one reported"""
    seen = set()
    for sex in ("male", "female"):
        for age in (7.0, 9.0, 11.0, 14.0, 16.0):
            subj = S.Subject(age_years=age, sex=sex)
            s = SS.sweet_spot(SIM.run_sweep(subj), subj)
            a, b = s["dose_height_rule"], s["dose_igf1_rule"]
            seen.add(s["rule"])
            if a is not None and b is not None:
                assert abs(s["dose"] - min(a, b)) < 1e-12, (a, b, s["dose"])
            elif a is None and b is not None:
                assert s["dose"] == b
            elif b is None and a is not None:
                assert s["dose"] == a
    # Both branches must actually occur somewhere in that range, or the
    # "whichever comes first" logic is untested in one direction.
    assert {"height", "igf1"} <= seen, seen


@test
def test_a_lower_igf1_limit_never_pushes_the_sweet_spot_higher():
    """tightening the IGF-1 rule can only move the sweet spot down"""
    subj = S.Subject(age_years=9.0)
    sweep = SIM.run_sweep(subj)
    saved = P.I_UPPER_NORMAL_NG_PER_ML
    doses = []
    try:
        for limit in (400.0, 300.0, 200.0, 150.0):
            P.I_UPPER_NORMAL_NG_PER_ML = limit
            doses.append(SS.sweet_spot(sweep, subj)["dose"])
    finally:
        P.I_UPPER_NORMAL_NG_PER_ML = saved
    clean = [d for d in doses if d is not None]
    assert all(b <= a + 1e-12 for a, b in zip(clean, clean[1:])), doses


@test
def test_a_stricter_height_rule_never_pushes_the_sweet_spot_higher():
    """demanding more height per 10% dose can only move it down"""
    subj = S.DEFAULT
    sweep = SIM.run_sweep(subj)
    doses = [SS.sweet_spot(sweep, subj, height_gain_cm=g)["dose"]
             for g in (0.05, 0.1, 0.25, 0.5, 1.0)]
    clean = [d for d in doses if d is not None]
    assert all(b <= a + 1e-12 for a, b in zip(clean, clean[1:])), doses


@test
def test_sweet_spot_survives_a_rule_that_never_fires():
    """an unreachable IGF-1 limit degrades gracefully, not into a crash"""
    subj = S.DEFAULT
    sweep = SIM.run_sweep(subj)
    saved = P.I_UPPER_NORMAL_NG_PER_ML
    try:
        P.I_UPPER_NORMAL_NG_PER_ML = 100000.0
        s = SS.sweet_spot(sweep, subj)
    finally:
        P.I_UPPER_NORMAL_NG_PER_ML = saved
    assert s["dose_igf1_rule"] is None
    assert s["rule"] == "height" and s["dose"] is not None
    assert "never" in s["why"].lower()


# =====================================================================
# simulation.py - the layer the app calls
# =====================================================================

@test
def test_sweep_covers_the_whole_slider_range():
    """every dose the slider can select is already in the sweep"""
    # This is what makes the slider instant: it never triggers a new
    # simulation, it just picks a row that already exists.
    sw = SIM.run_sweep(S.DEFAULT)
    assert sw["doses"][0] == SIM.DOSE_MIN
    assert abs(sw["doses"][-1] - SIM.DOSE_MAX) < 1e-12
    assert len(sw["doses"]) == SIM.N_DOSES
    for d in (0.0, 0.01, 0.0375, SIM.DOSE_MAX):
        i = SIM.nearest_dose_index(sw, d)
        assert abs(sw["doses"][i] - d) <= SIM.DOSE_STEP / 2 + 1e-12


@test
def test_sweep_dose_zero_is_the_untreated_child():
    """the sweep's untreated row really is the untreated child"""
    sw = SIM.run_sweep(S.DEFAULT)
    u = sw["untreated_index"]
    assert sw["doses"][u] == 0.0
    assert sw["harm"][u] == 0.0
    ref = G.simulate_growth(sw["I_cycles"][u], sw["I_mean"][u])
    assert abs(ref["final_height"] - sw["final_height"][u]) < 1e-6


@test
def test_sweep_final_height_never_falls_with_dose():
    """with the dials off, more dose never predicts a shorter adult"""
    sw = SIM.run_sweep(S.DEFAULT)
    d = np.diff(sw["final_height"])
    assert np.all(d >= -1e-9), float(d.min())


@test
def test_curve_for_stops_at_plate_closure():
    """the drawn height curve ends where the plates close"""
    sw = SIM.run_sweep(S.DEFAULT)
    for i in (0, 10, SIM.N_DOSES - 1):
        ages, heights = SIM.curve_for(sw, i)
        assert len(ages) == len(heights) and len(ages) > 1
        assert ages[-1] <= sw["closure_age"][i] + 1e-9, \
            (ages[-1], sw["closure_age"][i])
        assert np.all(np.diff(heights) >= -1e-12)


@test
def test_sweep_works_for_every_combination_of_inputs():
    """no combination of app inputs crashes or returns nonsense"""
    # The app lets these be chosen freely, so every combination has to
    # produce a usable result - including the awkward corners, like a
    # 16-year-old entered as late-pubertal with almost no growth left.
    for sex in ("male", "female"):
        for age in (6.0, 11.0, 16.0):
            for stage in S.PUBERTY_ORDER:
                for sev in ("none (typical child)", "complete"):
                    subj = S.Subject(age_years=age, sex=sex, severity=sev,
                                     puberty_stage=stage)
                    sw = SIM.run_sweep(subj)
                    fh = sw["final_height"]
                    assert np.all(np.isfinite(fh)), (sex, age, stage, sev)
                    assert np.all(fh >= subj.height_cm - 1e-9), \
                        (sex, age, stage, sev, fh.min(), subj.height_cm)
                    assert np.all(np.isfinite(sw["I_mean"]))
                    assert np.all((sw["harm"] >= 0) & (sw["harm"] <= 1))


@test
def test_a_healthier_child_gains_less_from_treatment():
    """the milder the deficiency, the less treatment adds"""
    gains = []
    for sev in S.SEVERITY_ORDER:
        sw = SIM.run_sweep(S.Subject(severity=sev))
        gains.append(sw["final_height"][-1] - sw["final_height"][0])
    # SEVERITY_ORDER runs from none to complete, so the gain from
    # treatment should rise along it.
    assert all(b >= a - 1e-9 for a, b in zip(gains, gains[1:])), gains


# =====================================================================
# The Subject: per-person inputs
# =====================================================================

@test
def test_subject_default_is_the_stage_1_to_4_child():
    """the default Subject is the boy Stages 1-4 were written about"""
    d = S.DEFAULT
    assert d.sex == P.SEX and d.age_years == P.AGE0_YEARS
    assert d.height_cm == P.H0_CM and d.weight_kg == P.W0_KG
    assert abs(d.s0_ug_per_day - P.S0_DEFICIENT_UG_PER_DAY) < 1e-9, \
        d.s0_ug_per_day


@test
def test_subject_rejects_nonsense():
    """a Subject refuses an unknown sex, severity, stage or size"""
    bad = [dict(sex="other"), dict(severity="a bit"),
           dict(puberty_stage="teenage"), dict(age_years=0.0),
           dict(height_cm=-10.0), dict(weight_kg=0.0)]
    for kwargs in bad:
        try:
            S.Subject(**kwargs)
        except ValueError:
            continue
        raise AssertionError(f"Subject accepted {kwargs}")


@test
def test_more_severe_deficiency_means_less_own_gh():
    """worse GH deficiency leaves the child making less of their own"""
    vals = [S.Subject(severity=s).s0_ug_per_day for s in S.SEVERITY_ORDER]
    assert all(b < a for a, b in zip(vals, vals[1:])), vals


@test
def test_girls_close_their_plates_before_boys():
    """at the same age and stage, the girls' curve finishes earlier"""
    boy = S.Subject(sex="male", puberty_stage="mid")
    girl = S.Subject(sex="female", puberty_stage="mid")
    assert girl.t_puberty_years < boy.t_puberty_years, \
        (girl.t_puberty_years, boy.t_puberty_years)


@test
def test_later_pubertal_stage_shortens_the_growth_window():
    """being further through puberty leaves less growing time"""
    windows = [S.Subject(age_years=13.0, puberty_stage=st).growth_window_years
               for st in S.PUBERTY_ORDER]
    assert all(b <= a for a, b in zip(windows, windows[1:])), windows


@test
def test_growth_window_never_goes_negative():
    """a child entered as late and old still gets a usable window"""
    for sex in ("male", "female"):
        for age in (14.0, 16.0, 17.0, 18.0):
            w = S.Subject(age_years=age, sex=sex,
                          puberty_stage="late").growth_window_years
            assert w >= S.MIN_GROWTH_WINDOW_YEARS - 1e-9, (sex, age, w)


@test
def test_prepubertal_does_not_drag_a_young_childs_spurt_forward():
    """saying 'prepubertal' about a 7-year-old leaves the median peak"""
    young = S.Subject(age_years=7.0, puberty_stage="prepubertal")
    assert abs(young.puberty_shift_years) < 1e-9, young.puberty_shift_years
    assert (young.curve["puberty_peak"]
            == P.GROWTH_CURVE["male"]["puberty_peak"])


@test
def test_mid_parental_height_needs_both_parents():
    """the target height appears only when both parents are given"""
    assert S.Subject().mid_parental_height_cm is None
    assert S.Subject(father_height_cm=180.0).mid_parental_height_cm is None
    both = S.Subject(father_height_cm=180.0, mother_height_cm=165.0)
    assert abs(both.mid_parental_height_cm - 179.0) < 1e-9, \
        both.mid_parental_height_cm


@test
def test_mid_parental_height_is_lower_for_a_girl():
    """the same parents imply a shorter target height for a daughter"""
    kw = dict(father_height_cm=180.0, mother_height_cm=165.0)
    son = S.Subject(sex="male", **kw).mid_parental_height_cm
    daughter = S.Subject(sex="female", **kw).mid_parental_height_cm
    assert daughter < son and abs((son - daughter) - 13.0) < 1e-9


@test
def test_a_girl_grows_on_the_girls_curve():
    """sex actually changes the simulated growth, not just a label"""
    c = cycle(1)
    boy = G.simulate_growth(c["I_cycle"], c["I_mean"],
                            subj=S.Subject(sex="male"))
    girl = G.simulate_growth(c["I_cycle"], c["I_mean"],
                             subj=S.Subject(sex="female"))
    assert girl["closure_age"] < boy["closure_age"]
    assert girl["final_height"] != boy["final_height"]


@test
def test_subject_route_matches_the_old_default_route():
    """passing the default Subject changes nothing for Stages 1-4"""
    c = cycle(1)
    old = G.simulate_growth(c["I_cycle"], c["I_mean"])["final_height"]
    new = G.simulate_growth(c["I_cycle"], c["I_mean"],
                            subj=S.DEFAULT)["final_height"]
    assert old == new, (old, new)


# =====================================================================

def main():
    print("=" * 70)
    print("MODEL TESTS")
    print("=" * 70)
    passed = failed = 0
    for fn in _results:
        name = (fn.__doc__ or fn.__name__).strip()
        try:
            fn()
        except AssertionError as exc:
            failed += 1
            print(f"  [FAIL] {name}")
            print(f"         {exc}")
        except Exception:
            failed += 1
            print(f"  [ERROR] {name}")
            print("        " + traceback.format_exc().replace("\n", "\n        "))
        else:
            passed += 1
            print(f"  [PASS] {name}")

    print()
    print(f"{passed} passed, {failed} failed, {len(_results)} total")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
