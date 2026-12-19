"""
subject.py
==========

One child, described by the inputs the app asks for.

WHY THIS EXISTS
---------------
Stages 1 to 4 described exactly one person: an 11-year-old boy, whose
age, sex, height and weight were module-level constants in params.py.
That was fine while the project answered a question about him. The app
asks the question about whoever is typed into it, so the per-person
facts have to move out of params.py and into an object that can be made
fresh for each set of inputs.

The split is:

    params.py    constants of the MODEL      (ka, ke, EC50, alpha, ...)
    subject.py   facts about the PERSON      (age, sex, weight, ...)

A Subject also carries the things derived from those facts: which sex's
growth curve to use, how much GH the child makes on their own, and
where their pubertal spurt sits.

HONESTY
-------
Two of the inputs - GH deficiency severity and pubertal stage - did not
exist in the model before, and nothing in the CDC data can pin them
down. Both mappings below are ASSUMED. They are written as explicit,
readable tables rather than buried arithmetic, so that anyone who
disagrees can see exactly what to change.
"""

from dataclasses import dataclass, field
from typing import Optional

import params as P


# ---------------------------------------------------------------------
# GH deficiency severity
# ---------------------------------------------------------------------
# ASSUMED. Severity is expressed as the fraction of a typical child's
# own daily GH output that this child still makes. The model's S0 is
# then that fraction of S0_TYPICAL.
#
# This is NOT a clinical grading. Real GH deficiency is graded by peak
# GH on a stimulation test, and I have no source here that maps those
# peaks onto a daily output fraction, so I have not pretended to. The
# scale below is a plain "how much is left" axis, with the project's
# original deficient child (40 of 400 ug/day) sitting at "severe".
SEVERITY_FRACTION = {
    "none (typical child)": 1.00,
    "mild":                 0.40,
    "moderate":             0.20,
    "severe":               0.10,   # the original Stage 1-4 child
    "complete":             0.02,
}

SEVERITY_ORDER = list(SEVERITY_FRACTION)


# ---------------------------------------------------------------------
# Pubertal stage
# ---------------------------------------------------------------------
# ASSUMED. The fitted growth curve puts the pubertal spurt at the
# population-median age for the sex. A real child of a given age may be
# ahead of or behind that, and pubertal stage is what says which.
#
# The mapping works by asking: given this stage, where is the spurt
# PEAK relative to the child's age right now?
#
#   prepubertal  the spurt is still ahead  -> at least 1.5 years away
#   early        it is starting            -> about 0.75 years away
#   mid          they are in it            -> roughly now
#   late         it is largely done        -> about 1.0 years behind
#
# Whatever shift that implies is applied to the plate-closure age too,
# because a child who goes through puberty early also finishes early.
# For "prepubertal" the fitted median peak is kept if it is already
# further off than 1.5 years, so saying "prepubertal" about a young
# child does not drag their spurt artificially forward.
PUBERTY_OFFSET_YEARS = {
    "prepubertal": 1.50,
    "early":       0.75,
    "mid":         0.00,
    "late":       -1.00,
}

PUBERTY_ORDER = list(PUBERTY_OFFSET_YEARS)

MIN_GROWTH_WINDOW_YEARS = 0.25
# A child entered as "late" at an age past their own closure age would
# have no growth window left, and every curve would be a flat line. The
# window is clamped to this minimum so the app degrades into "almost no
# growth left" rather than into an empty chart or a divide-by-zero.


# ---------------------------------------------------------------------

@dataclass(frozen=True)
class Subject:
    """
    One child. Everything the model needs to know about a person.

    Frozen (immutable) on purpose: a Subject is used as a cache key in
    the app, and a mutable key is a bug waiting to happen.
    """

    age_years: float = P.AGE0_YEARS
    sex: str = P.SEX
    weight_kg: float = P.W0_KG
    height_cm: float = P.H0_CM
    severity: str = "severe"
    puberty_stage: str = "prepubertal"
    father_height_cm: Optional[float] = None
    mother_height_cm: Optional[float] = None

    # -- validation ---------------------------------------------------
    def __post_init__(self):
        if self.sex not in P.GROWTH_CURVE:
            raise ValueError(f"sex must be one of {list(P.GROWTH_CURVE)}, "
                             f"got {self.sex!r}")
        if self.severity not in SEVERITY_FRACTION:
            raise ValueError(f"severity must be one of {SEVERITY_ORDER}, "
                             f"got {self.severity!r}")
        if self.puberty_stage not in PUBERTY_OFFSET_YEARS:
            raise ValueError(f"puberty_stage must be one of {PUBERTY_ORDER}, "
                             f"got {self.puberty_stage!r}")
        for name, value in (("age_years", self.age_years),
                            ("weight_kg", self.weight_kg),
                            ("height_cm", self.height_cm)):
            if not value > 0:
                raise ValueError(f"{name} must be positive, got {value!r}")

    # -- hormone half --------------------------------------------------
    @property
    def s0_ug_per_day(self):
        """How much GH this child makes on their own, per day."""
        return (P.S0_TYPICAL_UG_PER_DAY
                * SEVERITY_FRACTION[self.severity])

    # -- growth half ---------------------------------------------------
    @property
    def _base_curve(self):
        return P.GROWTH_CURVE[self.sex]

    @property
    def puberty_shift_years(self):
        """
        How far this child's spurt is moved from the population median.

        Negative means earlier than median, positive means later.
        """
        base = self._base_curve
        wanted_peak = self.age_years + PUBERTY_OFFSET_YEARS[self.puberty_stage]
        if self.puberty_stage == "prepubertal":
            # Don't drag a young child's spurt forward just because they
            # are, correctly, described as prepubertal.
            wanted_peak = max(wanted_peak, base["puberty_peak"])
        return wanted_peak - base["puberty_peak"]

    @property
    def curve(self):
        """
        The growth-curve constants for this child: the fitted curve for
        their sex, shifted by their pubertal stage.
        """
        base = dict(self._base_curve)
        shift = self.puberty_shift_years
        base["puberty_peak"] += shift
        base["decline_mid"] += shift
        base["t_puberty"] = max(base["t_puberty"] + shift,
                                self.age_years + MIN_GROWTH_WINDOW_YEARS)
        return base

    @property
    def t_puberty_years(self):
        """The age at which the puberty timer closes the plates."""
        return self.curve["t_puberty"]

    @property
    def weight_exponent(self):
        return self._base_curve["weight_exponent"]

    @property
    def growth_window_years(self):
        return self.t_puberty_years - self.age_years

    # -- optional extras -----------------------------------------------
    @property
    def mid_parental_height_cm(self):
        """
        The target height suggested by the parents' heights, or None if
        both were not given.

        This is the standard mid-parental (target) height calculation:
        average the two parents and add 6.5 cm for a boy or subtract
        6.5 cm for a girl, the adjustment standing in for the average
        adult height difference between the sexes.

        NOT VERIFIED AGAINST A SOURCE HERE. It is a widely used
        clinical rule of thumb and I have reproduced it from general
        knowledge, which is exactly the kind of thing this project
        refuses to dress up as a citation. It is shown in the app as a
        reference line and feeds into no calculation.
        """
        if self.father_height_cm is None or self.mother_height_cm is None:
            return None
        mean = (self.father_height_cm + self.mother_height_cm) / 2.0
        return mean + (6.5 if self.sex == "male" else -6.5)

    @property
    def bmi(self):
        return self.weight_kg / (self.height_cm / 100.0) ** 2

    def describe(self):
        bits = [f"{self.sex}, age {self.age_years:g}",
                f"{self.height_cm:.1f} cm", f"{self.weight_kg:.1f} kg",
                f"GHD {self.severity}", f"{self.puberty_stage}"]
        mph = self.mid_parental_height_cm
        if mph is not None:
            bits.append(f"mid-parental {mph:.1f} cm")
        return ", ".join(bits)


# The Stage 1-4 child, so the older scripts and the tests have a default
# to fall back on and keep working unchanged.
DEFAULT = Subject()
