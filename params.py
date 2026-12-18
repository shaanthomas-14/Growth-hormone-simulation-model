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
#
# WHO THIS PROJECT IS ABOUT
# -------------------------
# The subject of this model is a child with GROWTH HORMONE DEFICIENCY.
# Every treated scenario uses S0_DEFICIENT_UG_PER_DAY below.
#
# The "typical child" scenario is NOT a second subject. It is the
# BENCHMARK: it is what the GH-deficient child's growth is being compared
# against, because reaching roughly typical adult height is the point of
# treating GH deficiency in the first place. Whenever you see "typical"
# in the output, read it as "the target", not "another patient".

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
# 3. IGF-1 -> GROWTH SPEED
# ---------------------------------------------------------------------
#
#   growth speed (cm/year) = baseline_speed(age) * f(I)
#
# baseline_speed(age) is the speed the child COULD grow at that age if
# IGF-1 were unlimited. f(I) is the fraction of that potential actually
# achieved, given how much IGF-1 is around. f runs from 0 to 1.

I50_GROWTH_NG_PER_ML = 120.0
# ASSUMED, placeholder.
# The IGF-1 level at which growth runs at half of its age-appropriate
# potential, i.e. f(I50) = 0.5 exactly.

HILL_EXPONENT = 3.0
# ASSUMED, placeholder.
#     f(I) = I^h / (I^h + I50^h)
# The exponent h controls how SWITCH-LIKE the curve is.
#   h = 1  -> a gentle, gradual curve
#   h = 3  -> a fairly sharp S-shape: below I50 little happens, above it
#             the response quickly flattens out near 1
# A sharp curve means there is a narrow band of IGF-1 where dose matters
# a lot, and a wide region above it where extra hormone does almost
# nothing. That is central to the research question.

# baseline_speed(age): a declining curve plus a puberty bump.
#
#   baseline(age) =  V_MAX / (1 + exp((age - AGE_DECLINE_MID)/DECLINE_WIDTH))
#                  + PUBERTY_AMP * exp(-0.5*((age - PUBERTY_PEAK)/PUBERTY_WIDTH)^2)
#
# The first term is a smooth S-shaped decline: children grow steadily
# slower as they get older, and the slowdown is gradual, not sudden. The
# second term is a bell-shaped bump for the pubertal growth spurt.

V_MAX_CM_PER_YEAR     = 6.7    # ASSUMED, placeholder. Height of the decline curve.
AGE_DECLINE_MID_YEARS = 13.5   # ASSUMED, placeholder. Age the decline is halfway down.
DECLINE_WIDTH_YEARS   = 1.3    # ASSUMED, placeholder. How spread out the decline is.
PUBERTY_AMP_CM_PER_YEAR = 4.0  # ASSUMED, placeholder. Height of the puberty bump.
PUBERTY_PEAK_AGE_YEARS  = 13.0 # ASSUMED, placeholder. Age of peak growth spurt.
PUBERTY_WIDTH_YEARS     = 1.1  # ASSUMED, placeholder. How wide the spurt is.
#
# These six numbers were chosen together so that the BENCHMARK child (a
# typical, untreated child, whose IGF-1 settles near 198 ng/mL, giving
# f = 0.82) grows at roughly 5 cm/year at age 10, peaks around 6.5 cm/year
# in mid-puberty, and has nearly stopped by age 16. That counts as
# CALIBRATED, not measured.
#
# HONEST LIMITATION: a real pubertal peak is more like 8-10 cm/year. This
# curve under-shoots the spurt. I left it rather than tune it upward,
# because the research question depends on the SHAPE (fast, then slowing,
# then stopping), not on the exact peak.


# ---------------------------------------------------------------------
# 4. GROWTH PLATES: "fuel tank + puberty timer"
# ---------------------------------------------------------------------
#
# Two independent things can close the growth plates. Whichever happens
# FIRST ends growth, and the height at that instant is the final height.
#
#   (a) THE FUEL TANK. The plates hold a finite budget B, which starts at
#       B0 and drains:
#           dB/dt = -(c0 + alpha * speed)
#       c0 is a steady drain that happens no matter what. alpha * speed is
#       an EXTRA drain that is larger when the child is growing faster.
#
#   (b) THE PUBERTY TIMER. The plates also close at a fixed age,
#       T_PUBERTY_YEARS, regardless of the tank.

B0_FUEL = 1.0
# Defined as 1.0 by choice, not measured. The tank is a made-up quantity
# with no real units, so its full size is simply defined as "1 tank" and
# c0 and alpha are expressed relative to that.

C0_PER_YEAR = 0.12
# ASSUMED, placeholder.
# The steady drain. At 0.12 per year an untouched tank lasts 1/0.12 = 8.3
# years. Starting at age 10, that is age 18.3 - LATER than the puberty
# timer at 16. This is deliberate: with alpha = 0, the timer always wins
# and the tank does nothing. That gives a clean control case.

ALPHA_PER_CM = 0.0
# THE MAIN DIAL, and the default is OFF.
# Extra tank drain per cm/year of growth speed. This encodes the
# hypothesis "growing faster uses up the growth plate faster".
# alpha = 0 means the hypothesis is switched off entirely.

ALPHA_ZERO   = 0.0     # hypothesis off: the timer always closes the plates
ALPHA_MEDIUM = 0.010   # ASSUMED. Roughly the tipping point - see below.
ALPHA_HIGH   = 0.020   # ASSUMED. Tank clearly wins over the timer.
#
# Why these values: the benchmark child grows about 30 cm between age 10
# and 16. Over those 6 years the steady drain uses 0.12 * 6 = 0.72 of the
# tank, leaving 0.28. The speed-dependent drain uses alpha * 30. Setting
# alpha * 30 = 0.28 gives alpha = 0.0093 - so somewhere near 0.01 is where
# the tank stops being slack and starts being the binding constraint.
# ALPHA_MEDIUM sits right at that tipping point on purpose, so the sweep
# in Stage 3 straddles it.

T_PUBERTY_YEARS = 16.0
# ASSUMED, placeholder. The age at which the puberty timer closes the
# plates on its own.

BETA_PUBERTY_ACCEL = 0.0
# THE OPTIONAL SECOND DIAL, default OFF as requested.
# A direct effect in which high IGF-1 brings puberty forward. It is
# implemented as a puberty CLOCK that can run fast:
#     dPhi/dt = 1 + beta * (I / I_FEEDBACK)
# and the timer fires when Phi reaches (T_PUBERTY - AGE0).
# At beta = 0 the clock runs at exactly 1 year per year, so Phi equals
# elapsed time and the timer fires exactly at T_PUBERTY. Switching beta on
# makes the clock run faster whenever IGF-1 is high, closing the plates
# early. Leave it at 0 unless you are deliberately testing it.


# ---------------------------------------------------------------------
# NUMERICAL SETTINGS
# ---------------------------------------------------------------------

SIM_END_AGE_YEARS = 20.0
# Stop simulating here even if nothing has closed the plates. A safety
# backstop, not a modelling choice.

DT_GROWTH_YEARS = 0.005
# Step size for the SLOW part of the model (height, tank, puberty clock),
# in years. 0.005 year is about 1.8 days. The slow variables change over
# months and years, so this is plenty fine. See stage2_run.py for why the
# slow and fast parts are stepped separately.

DT_DAYS = 0.001
# Integration step size, in days (= 1.44 minutes).
# Rule of thumb: the step must be much smaller than the fastest timescale
# in the system. The fastest here is GH elimination, 1/KE = 0.04 day, so
# 0.001 day gives us about 40 steps across it. Comfortable.
