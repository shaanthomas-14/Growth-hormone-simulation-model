"""
params.py
=========

Every number the model uses, in one place.

HONESTY LABELS
--------------
Each parameter carries one of these tags:

  ASSUMED      -> I made this number up as a plausible placeholder.
                  It has the right order of magnitude, but it is NOT
                  taken from a paper. Do not trust it.
  CALIBRATED   -> I chose this number so that one specific model output
                  lands at a target value (the target is named in the
                  comment). This is a modelling choice, not a measurement.
  FROM SOURCE  -> taken from a named, real source.

Right now there are ZERO "FROM SOURCE" parameters. I did not want to
invent citations. Everything below is ASSUMED or CALIBRATED.


UNITS USED THROUGHOUT
---------------------
  time            days
  GH amount       micrograms (ug)   [1 mg = 1000 ug]
  volume          litres (L)
  GH concentration    ug/L, which is the SAME number as ng/mL
                      (this is the unit clinical labs report GH in)
  IGF-1           ng/mL
  weight          kg
  height          cm

Keeping GH amounts in micrograms is a convenience: amount (ug) divided by
volume (L) comes out directly in ng/mL, with no conversion factor.
"""

# ---------------------------------------------------------------------
# THE CHILD  (one fixed child for Stages 1-3)
# ---------------------------------------------------------------------

AGE0_YEARS = 10.0     # ASSUMED, placeholder. Starting age.
W0_KG      = 30.0     # ASSUMED, placeholder. Starting body weight.
H0_CM      = 138.0    # ASSUMED, placeholder. Starting height.

# Stages 1-3 hold weight fixed at W0_KG. Stage 4 makes it change over time.


# ---------------------------------------------------------------------
# 1. GH DOSING / PHARMACOKINETICS
# ---------------------------------------------------------------------

BASE_DOSE_MG_PER_KG_PER_DAY = 0.03
# ASSUMED, placeholder.
# This is the "1x" reference dose. It is in the same ballpark as figures
# commonly quoted for paediatric GH therapy (roughly 0.2 mg/kg/week, which
# is about 0.03 mg/kg/day), but I have NOT verified it against a source in
# this project, so treat it as a made-up reference point for the sweep.
# THIS IS NOT A DOSING RECOMMENDATION.

VD_PER_KG_L = 0.07
# ASSUMED, placeholder.
# Volume of distribution per kg of body weight. 0.07 L/kg is roughly
# plasma volume, which is a common rough assumption for a protein hormone
# that mostly stays in the bloodstream.
# This is the parameter that makes a heavier child get a LOWER blood
# concentration from the same total dose:  Vd = VD_PER_KG_L * weight.

KA_PER_DAY = 6.0
# ASSUMED, placeholder.
# Absorption rate from the injection site into the blood.
# 6 /day means an absorption half-life of ln(2)/6 = 0.116 day = 2.8 hours.

KE_PER_DAY = 25.0
# ASSUMED, placeholder.
# Elimination rate of GH from the blood.
# 25 /day means an elimination half-life of ln(2)/25 = 0.028 day = 40 min.
#
# NOTE: KE is deliberately much larger than KA. That means the hormone
# leaves the blood much faster than it arrives from the injection site, so
# the shape of the blood curve is set by absorption, not elimination.
# (Pharmacologists call this "flip-flop kinetics".) This is the right
# qualitative behaviour for an injected-under-the-skin protein.

S0_TYPICAL_UG_PER_DAY   = 400.0   # ASSUMED, placeholder.
S0_DEFICIENT_UG_PER_DAY = 40.0    # ASSUMED, placeholder.
# The body's own ("endogenous") GH output, before IGF-1 feedback turns it
# down. A typical child makes a few hundred micrograms a day; a child with
# GH deficiency makes much less. The 10x gap is a modelling choice.
#
# SIMPLIFICATION: real GH is released in sharp pulses, mostly at night.
# This model releases it smoothly and continuously. Daily average is the
# thing we care about here, so smoothing it out is acceptable - but it
# means this model CANNOT say anything about pulse shape or timing.


# ---------------------------------------------------------------------
# 2. GH -> IGF-1 LOOP
# ---------------------------------------------------------------------

EC50_GH_NG_PER_ML = 5.0
# ASSUMED, placeholder.
# The blood GH concentration at which IGF-1 production runs at half speed.
# This is the single most important parameter for the research question,
# because it decides HOW SOON extra GH stops producing extra IGF-1.
# A small EC50 means the system saturates early (more hormone does nothing).
# A large EC50 means IGF-1 keeps climbing with dose.

KIN_NG_PER_ML_PER_DAY = 700.0
# CALIBRATED so that a TYPICAL untreated child settles at an IGF-1 of
# roughly 200 ng/mL, which is a mid-range childhood value.
# This is a knob I turned to put the baseline in a sensible place. It is
# not a measurement.

KOUT_PER_DAY = 1.4
# ASSUMED, placeholder.
# IGF-1 clearance rate. 1.4 /day is a half-life of ln(2)/1.4 = 0.50 day
# = 12 hours. IGF-1 circulates bound to carrier proteins, which makes it
# long-lived compared with GH itself - hence hours-to-days, not minutes.

I_FEEDBACK_NG_PER_ML = 150.0
# ASSUMED, placeholder.
# The IGF-1 level at which the body's own GH release is cut in half:
#     endogenous release = S0 / (1 + I / I_FEEDBACK)
# This is the negative feedback loop. High IGF-1 tells the brain to stop
# making GH.

I_UPPER_NORMAL_NG_PER_ML = 300.0
# ASSUMED, placeholder.
# The top of the "normal range" for IGF-1. The harm metric is the fraction
# of simulated time spent ABOVE this line.
# Real upper-normal IGF-1 depends heavily on age, pubertal stage and which
# lab assay was used, and published ranges disagree with each other. 300 is
# a round placeholder, not a clinical cut-off.


# ---------------------------------------------------------------------
# NUMERICAL SETTINGS
# ---------------------------------------------------------------------

DT_DAYS = 0.001
# Integration step size, in days (= 1.44 minutes).
# Rule of thumb: the step must be much smaller than the fastest timescale
# in the system. The fastest here is GH elimination, 1/KE = 0.04 day, so
# 0.001 day gives us about 40 steps across it. Comfortable.
