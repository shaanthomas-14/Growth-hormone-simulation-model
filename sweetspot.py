"""
sweetspot.py
============

Stage 6: the MODEL SWEET SPOT.

WHAT IT IS, AND WHAT IT IS NOT
------------------------------
The sweet spot is the dose at which EITHER

  (a) a further 10% of dose buys less than a small amount of predicted
      final height, so the model says more hormone has stopped paying,
      OR
  (b) IGF-1 first rises above the assumed upper-normal range for this
      child's age and sex,

whichever comes FIRST. The function reports which of the two fired,
because they mean completely different things: (a) is "there is no
more height to buy", (b) is "we are now outside the normal range".

IT IS NOT A RECOMMENDED DOSE AND IT IS NOT A PRESCRIPTION. It is a
landmark on a curve produced by a model whose hormone constants are
invented. That phrasing is deliberate and is used consistently in the
app, in this module, and everywhere else in the project.

THE HONESTY PROBLEM IN RULE (b)
-------------------------------
Rule (b) needs the upper limit of the normal IGF-1 range AT A GIVEN
AGE AND SEX. Real IGF-1 reference ranges vary strongly with both: they
climb through childhood, peak around puberty, and fall afterwards.

I do not have a real reference table. The CDC growth charts this
project fitted contain heights and weights, not hormone levels, so
nothing in data/ can supply one.

So `igf1_upper_normal` below is ASSUMED - an invented curve of the
right SHAPE, anchored so that it passes through this project's
existing I_UPPER_NORMAL_NG_PER_ML at the reference child's age and
sex. No citation has been invented for it, and it is flagged in the
app wherever it is used. Real published upper limits are substantially
HIGHER than this curve in absolute terms, especially around puberty,
which means rule (b) fires EARLIER here than it would against real
reference data. That is stated rather than hidden.
"""

import numpy as np

import params as P
import subject as S


# ---------------------------------------------------------------------
# Rule (a): when extra dose stops buying height
# ---------------------------------------------------------------------

SWEET_SPOT_DOSE_STEP_FRACTION = 0.10
# GIVEN by the brief: "an extra 10% of dose".

SWEET_SPOT_HEIGHT_GAIN_CM = 0.25
# ASSUMED: how little counts as "not worth it". A quarter of a
# centimetre of adult height is below what can be reliably measured on
# one child - repeat stadiometer readings differ by more than that - so
# a 10% dose increase buying less than this is buying nothing you could
# detect. The number is a judgement call, so the app reports it, and
# `sweet_spot` returns it alongside the answer rather than burying it.


# ---------------------------------------------------------------------
# Rule (b): the upper edge of the normal IGF-1 range
# ---------------------------------------------------------------------

_UN_FLOOR = 0.55
_UN_AMPLITUDE = 0.75
_UN_WIDTH_YEARS = 2.6
_UN_PEAK_LAG_YEARS = 0.8
# ASSUMED, all four. They shape the curve below. The pubertal peak of
# the IGF-1 reference range is put slightly AFTER the peak of the
# growth-speed curve, which is the right ordering - IGF-1 drives the
# spurt and stays high while it finishes - but the lag itself is a
# guess, like the rest of these.


def igf1_upper_normal(age_years, sex):
    """
    ASSUMED upper limit of the normal IGF-1 range, in ng/mL.

    NOT FROM A SOURCE. See the module docstring. The shape is a broad
    pubertal hump on a flat base, using the same sex-specific pubertal
    timing the growth curve was fitted to, and the whole curve is
    scaled so that it equals P.I_UPPER_NORMAL_NG_PER_ML at the
    reference child's age and sex. That anchoring keeps it consistent
    with the threshold the rest of the project already uses, which is
    the only thing recommending it.

    Works on a single age or a numpy array of ages.
    """
    curve = P.GROWTH_CURVE[sex]
    peak = curve["puberty_peak"] + _UN_PEAK_LAG_YEARS

    def shape(age, pk):
        return _UN_FLOOR + _UN_AMPLITUDE * np.exp(
            -0.5 * ((np.asarray(age, dtype=float) - pk)
                    / _UN_WIDTH_YEARS) ** 2)

    ref_curve = P.GROWTH_CURVE[P.SEX]
    ref_peak = ref_curve["puberty_peak"] + _UN_PEAK_LAG_YEARS
    scale = P.I_UPPER_NORMAL_NG_PER_ML / shape(P.AGE0_YEARS, ref_peak)

    return shape(age_years, peak) * scale


# ---------------------------------------------------------------------

def _first_crossing(x, condition):
    """
    The smallest x satisfying `condition`, interpolated linearly between
    grid points so the answer is not quantised to the grid step.
    Returns None if the condition is never met.
    """
    hits = np.flatnonzero(condition)
    if hits.size == 0:
        return None
    i = int(hits[0])
    if i == 0:
        return float(x[0])
    return float(0.5 * (x[i - 1] + x[i]))


def sweet_spot(sweep, subj, height_gain_cm=None, use_peak_igf1=True):
    """
    Find the model sweet spot for one subject's dose sweep.

    Parameters
    ----------
    sweep : dict
        From simulation.run_sweep.
    subj : Subject
    height_gain_cm : float, optional
        The rule (a) threshold. Defaults to SWEET_SPOT_HEIGHT_GAIN_CM.
    use_peak_igf1 : bool
        Whether rule (b) tests the PEAK IGF-1 reached during the day
        (the default, and the more cautious reading of "goes above the
        range") or the day's mean, which is closer to what a single
        clinic blood draw would catch. Both are offered because the
        phrase is genuinely ambiguous and the choice changes the answer.

    Returns
    -------
    dict with 'dose' (None if neither rule ever fires), 'rule'
    ('height' / 'igf1' / None), 'why' (a sentence), and the inputs that
    produced it, so nothing about the judgement is hidden from the
    caller.
    """
    if height_gain_cm is None:
        height_gain_cm = SWEET_SPOT_HEIGHT_GAIN_CM

    doses = sweep["doses"]
    fh = sweep["final_height"]

    # --- rule (a) ----------------------------------------------------
    # What does 10% more dose buy, at each dose on the grid? The 10%
    # step lands between grid points, so the comparison interpolates.
    stepped = doses * (1.0 + SWEET_SPOT_DOSE_STEP_FRACTION)
    gain = np.interp(stepped, doses, fh) - fh

    # Only meaningful above zero dose: at dose 0, "10% more" is still 0.
    above_zero = doses > 0
    rule_a_hits = above_zero & (gain < height_gain_cm)
    dose_a = _first_crossing(doses, rule_a_hits)

    # --- rule (b) ----------------------------------------------------
    limit = float(igf1_upper_normal(subj.age_years, subj.sex))
    level = (sweep["I_cycles"].max(axis=1) if use_peak_igf1
             else sweep["I_mean"])
    rule_b_hits = above_zero & (level > limit)
    dose_b = _first_crossing(doses, rule_b_hits)

    # --- whichever comes first ---------------------------------------
    measure = "peak" if use_peak_igf1 else "mean"
    if dose_a is None and dose_b is None:
        rule, dose = None, None
        why = (f"Neither rule fires anywhere on the dose range. Even at "
               f"the top of the slider, 10% more dose still adds at least "
               f"{height_gain_cm:.2f} cm, and {measure} IGF-1 never "
               f"reaches the assumed limit of {limit:.0f} ng/mL "
               f"(it tops out at {level.max():.0f}).")
    elif dose_b is None or (dose_a is not None and dose_a <= dose_b):
        rule, dose = "height", dose_a
        why = (f"Extra hormone stopped paying for itself first: at this "
               f"dose, 10% more buys under {height_gain_cm:.2f} cm of "
               f"adult height.")
        if dose_b is None:
            why += (f" {measure.capitalize()} IGF-1 never reaches the "
                    f"assumed limit of {limit:.0f} ng/mL at any dose "
                    f"here, so the IGF-1 rule never fires.")
    else:
        rule, dose = "igf1", dose_b
        why = (f"IGF-1 left the assumed normal range first: {measure} "
               f"IGF-1 passes {limit:.0f} ng/mL here, which is the "
               f"ASSUMED upper limit for a {subj.sex} of "
               f"{subj.age_years:g}.")

    return {
        "dose": dose,
        "rule": rule,
        "why": why,
        "dose_height_rule": dose_a,
        "dose_igf1_rule": dose_b,
        "igf1_limit": limit,
        "igf1_measure": measure,
        "height_gain_cm": height_gain_cm,
        "final_height": (float(np.interp(dose, doses, fh))
                         if dose is not None else None),
    }


# ---------------------------------------------------------------------

def describe_limit_drift(subj):
    """
    How the ASSUMED IGF-1 limit moves across this child's growth window.

    Worth surfacing: the sweet spot is computed at the child's CURRENT
    age, but the limit shifts as they grow, so the answer is a snapshot
    and not a plan. Real treatment is monitored and re-adjusted for the
    same reason.
    """
    ages = np.linspace(subj.age_years, subj.t_puberty_years, 25)
    limits = igf1_upper_normal(ages, subj.sex)
    return {
        "ages": ages,
        "limits": limits,
        "now": float(limits[0]),
        "lowest": float(limits.min()),
        "highest": float(limits.max()),
        "age_of_highest": float(ages[int(np.argmax(limits))]),
    }
