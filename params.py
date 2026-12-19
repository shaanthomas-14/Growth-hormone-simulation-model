"""
params.py
=========

Every number the model uses, in one place.

HONESTY LABELS
--------------
Each parameter carries one of these tags:

  GIVEN        -> supplied by the user. The child's own age, height,
                  weight and sex. Not invented and not tunable.
  ASSUMED      -> I made this number up as a plausible placeholder.
                  It has the right order of magnitude, but it is NOT
                  taken from a paper. Do not trust it.
  CALIBRATED   -> SOLVED FOR by calibrate.py, so that a named model
                  output lands on a named target. A modelling choice,
                  not a measurement - but a reproducible one: re-run
                  calibrate.py and you get the same number back.
  FROM SOURCE  -> taken from a named, real source.

Until the CDC fit (Stage 7) there were ZERO "FROM SOURCE" parameters: I did not want
to invent citations, so everything was GIVEN, ASSUMED or CALIBRATED.
That fit changed it for the GROWTH half only. Seven constants are now
fitted to the CDC 2000 growth charts (see data/SOURCE.md): the six
baseline-speed constants and WEIGHT_HEIGHT_EXPONENT, plus T_PUBERTY_YEARS
which is half-fitted (real curve, my own cut-off on it).

The whole HORMONE half - ka, ke, Vd, EC50, kin, kout, both S0 values, the
feedback and threshold IGF-1 levels, I50, the Hill exponent - is still
ASSUMED. So are the fuel-tank constants B0 and c0, and the dials alpha
and beta, which no observational data could ever fix.

The four CALIBRATED values are BASE_DOSE_MG_PER_KG_PER_DAY,
KIN_NG_PER_ML_PER_DAY, ALPHA_MEDIUM and ALPHA_HIGH. If you change any
ASSUMED constant that feeds them, re-run calibrate.py and copy the new
values back here. If you change anything about the growth window, re-run
stage7_fit.py FIRST, then calibrate.py.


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

SEX = "male"
# GIVEN by the user. Affects the puberty timings in section 4 only.

AGE0_YEARS = 11.0     # GIVEN by the user.
H0_CM      = 132.08   # GIVEN by the user: 4 ft 4 in = 52 in x 2.54.
W0_KG      = 28.576   # GIVEN by the user: 63 lb x 0.45359237.

# For context, NOT used by the model: a typical 11-year-old boy is around
# 143 cm and 36 kg. This child is well below both, which is what you would
# expect of untreated GH deficiency and is consistent with the subject.
#
# Stages 1-3 hold weight fixed at W0_KG. Stage 4 makes it change over time.


# ---------------------------------------------------------------------
# 1. GH DOSING / PHARMACOKINETICS
# ---------------------------------------------------------------------

BASE_DOSE_MG_PER_KG_PER_DAY = 0.01048
# CALIBRATED by calibrate.py. THIS IS NOT A DOSING RECOMMENDATION.
#
# "1x" is now defined as the REPLACEMENT dose: the dose that brings this
# GH-deficient child's IGF-1 up to the level the benchmark boy sits at
# (about 203 ng/mL), and no further. That is what replacement means - put
# the missing hormone back. Every multiple above 1x is then genuine
# excess, which is exactly what the research question asks about.
#
# For this child it works out at 0.299 mg/day, or 2.10 mg/week.
#
# WHY THIS CHANGED, AND AN HONEST DISCREPANCY
# -------------------------------------------
# The earlier value was 0.03 mg/kg/day, picked because it was in the
# ballpark of figures commonly quoted for paediatric GH therapy (roughly
# 0.2 mg/kg/week). That turned out to drive this model's IGF-1 to 277
# ng/mL - far ABOVE the benchmark boy's 203 - which made even the "1x"
# dose register as harmful and made treated children finish TALLER than
# the benchmark. Both were signs the reference point was wrong.
#
# But note what that implies: in this model, the dose needed merely to
# normalise IGF-1 is about one third of the commonly quoted clinical
# dose. Two readings, and I cannot tell which is right from inside the
# model:
#   (a) The model is too sensitive to GH - most likely EC50_GH_NG_PER_ML
#       is set too low, so too little hormone does too much.
#   (b) Real GH therapy deliberately aims ABOVE a typical child's IGF-1,
#       because the goal is catch-up growth, not mere normality.
# Both may be true at once. This is flagged in the README as an open
# question rather than silently papered over.

CLINICAL_REFERENCE_DOSE_MG_PER_KG_PER_DAY = 0.03
# ASSUMED, and NOT verified against a source. Kept only so the dose sweep
# can mark where the commonly quoted clinical figure falls - it lands near
# 2.9x on the new scale. It is a landmark on a chart, nothing more.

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

# EVERY VALUE BELOW IS "FROM SOURCE": fitted by stage7_fit.py to the
# median growth velocity in the CDC 2000 growth charts, over ages 6 to
# 19, SEPARATELY FOR EACH SEX. The raw data is in data/ and its
# provenance is in data/SOURCE.md. Re-run stage7_fit.py to regenerate
# these; do NOT hand-edit them.
#
# Fit quality: RMS gap 0.058 cm/year for boys, 0.052 for girls, against
# speeds of 5-9 cm/year.
#
# A VALIDITY SIGNAL WORTH KNOWING
# -------------------------------
# Nothing in the fit tells it that girls enter puberty earlier. The peak
# age was free to land anywhere from 7 to 19 for both sexes. It came out
# 1.75 years earlier for girls, which is about the real difference. That
# was not built in, so it is evidence the fitted shape tracks something
# real rather than absorbing noise.
#
# WHAT THIS CURVE IS, AND IS NOT
# ------------------------------
# It reproduces the CDC MEDIAN CHILD, and a median curve is not any
# individual's curve. Children have their growth spurts at different
# ages, so averaging across them smears the peak out: the median curve
# peaks at 7.9 cm/year for boys, while an individual boy's peak is
# commonly quoted nearer 9-10. The model therefore follows a population
# median and will understate how sharp one real child's spurt is. This
# is explained at length in data/SOURCE.md.

GROWTH_CURVE = {
    "male": dict(
        v_max=8.9802, decline_mid=11.5088, decline_width=2.7033,
        puberty_amp=6.5403, puberty_peak=13.5844, puberty_width=1.4029,
        t_puberty=18.3, weight_exponent=2.8426,
    ),
    "female": dict(
        v_max=10.5119, decline_mid=9.4601, decline_width=2.3402,
        puberty_amp=5.9349, puberty_peak=11.8447, puberty_width=1.1910,
        t_puberty=16.0, weight_exponent=2.9457,
    ),
}

# The module-level names below are the MALE entries of that table, kept
# so the Stage 1-4 scripts and the tests - all written around a single
# boy - go on working untouched. Anything that needs to vary per person
# should read GROWTH_CURVE through a Subject instead (see subject.py).
_M = GROWTH_CURVE["male"]
V_MAX_CM_PER_YEAR       = _M["v_max"]           # FROM SOURCE
AGE_DECLINE_MID_YEARS   = _M["decline_mid"]     # FROM SOURCE
DECLINE_WIDTH_YEARS     = _M["decline_width"]   # FROM SOURCE
PUBERTY_AMP_CM_PER_YEAR = _M["puberty_amp"]     # FROM SOURCE
PUBERTY_PEAK_AGE_YEARS  = _M["puberty_peak"]    # FROM SOURCE
PUBERTY_WIDTH_YEARS     = _M["puberty_width"]   # FROM SOURCE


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
# ASSUMED, placeholder. Defined as 1.0 by choice, not measured. The tank is a made-up quantity
# with no real units, so its full size is simply defined as "1 tank" and
# c0 and alpha are expressed relative to that.

C0_PER_YEAR = 0.12
# ASSUMED, placeholder.
# The steady drain. At 0.12 per year an untouched tank lasts 1/0.12 = 8.3
# years. Starting at age 11, that would empty it at 19.3 - LATER than the
# puberty timer at 18.3. This is deliberate: with alpha = 0 the timer
# always wins and the tank does nothing, which gives a clean control case.
# Adding alpha is what can pull the tank forward of the timer.

ALPHA_PER_CM = 0.0   # ASSUMED: the live value of the dial. Default off.
# THE MAIN DIAL, and the default is OFF.
# Extra tank drain per cm/year of growth speed. This encodes the
# hypothesis "growing faster uses up the growth plate faster".
# alpha = 0 means the hypothesis is switched off entirely.

ALPHA_ZERO   = 0.0     # ASSUMED: the control case, the dial switched off.     # hypothesis off: the timer always closes the plates
ALPHA_MEDIUM = 0.00379 # CALIBRATED: the exact tipping point, from calibrate.py.
ALPHA_HIGH   = 0.00757 # CALIBRATED: twice the tipping point.
#
# Why these values: the benchmark child grows about 30 cm between age 10
# and 16. Over those 6 years the steady drain uses 0.12 * 6 = 0.72 of the
# tank, leaving 0.28. The speed-dependent drain uses alpha * 30. Setting
# alpha * 30 = 0.28 gives alpha = 0.0093 - so somewhere near 0.01 is where
# the tank stops being slack and starts being the binding constraint.
# ALPHA_MEDIUM sits right at that tipping point on purpose, so the sweep
# in Stage 3 straddles it.

T_PUBERTY_YEARS = _M["t_puberty"]
# HALF FROM SOURCE. The age at which the puberty timer closes the plates.
# Read off the CDC median male velocity curve by stage7_fit.py as the age
# that curve falls below 0.5 cm/year. The curve is real data; the
# 0.5 cm/year cut-off for "effectively stopped" is my judgement call, so
# this is not a pure measurement. Was 17.5 (ASSUMED) before the CDC fit.

BETA_PUBERTY_ACCEL = 0.0   # ASSUMED: the live value of the dial. Default off.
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
# 5. BODY WEIGHT AS THE CHILD GROWS  (Stage 4 only)
# ---------------------------------------------------------------------

WEIGHT_HEIGHT_EXPONENT = _M["weight_exponent"]
# FROM SOURCE: fitted by stage7_fit.py to CDC median weight against CDC
# median height, per sex, ages 6-19 (RMS 1.4 kg). See data/SOURCE.md.
#
# Worth noting: this was ASSUMED to be exactly 3.0 before the CDC fit, from
# geometric similarity - weight is volume-like, height is a length, so a
# child keeping the same body shape gains weight as the cube of height.
# The real data says 2.84 for boys and 2.95 for girls. The reasoning
# was sound and the data agrees with it to within a few percent.
#     W(t) = W0 * (H(t) / H0) ** WEIGHT_HEIGHT_EXPONENT
# Weight is volume-like and height is a length, so a child who kept the
# same body shape while growing would gain weight as the CUBE of height.
# An exponent of 2 would hold BMI constant, which is wrong - real BMI
# rises through childhood, which requires an exponent above 2. For this
# child, the fitted n = 2.9352 takes BMI from 16.4 at 132 cm to about
# 20.1 at 164 cm.
#
# Stages 1-3 ignore this entirely and hold weight at W0.

STAGE4_FAST_DT_DAYS = 0.002   # ASSUMED: numerical setting, checked for convergence.
STAGE4_SPIN_UP_DAYS = 25.0    # ASSUMED: numerical setting, checked for convergence.
# Stage 4 builds a lookup table over body weight, so it runs the fast
# model hundreds of times. These coarser settings make it about three
# times quicker. Checked against the defaults (dt 0.001, 40 days): mean
# IGF-1 and f both agree to within 0.001%, which is far below the
# uncertainty in any ASSUMED parameter here.


# ---------------------------------------------------------------------
# NUMERICAL SETTINGS
# ---------------------------------------------------------------------

SIM_END_AGE_YEARS = 20.0
# ASSUMED: numerical setting. Stop simulating here even if nothing has closed the plates. A safety
# backstop, not a modelling choice.

DT_GROWTH_YEARS = 0.005
# ASSUMED: numerical setting. Step size for the SLOW part of the model (height, tank, puberty clock),
# in years. 0.005 year is about 1.8 days. The slow variables change over
# months and years, so this is plenty fine. See stage2_run.py for why the
# slow and fast parts are stepped separately.

DT_DAYS = 0.001   # ASSUMED: numerical setting, checked for convergence.
# Integration step size, in days (= 1.44 minutes).
# Rule of thumb: the step must be much smaller than the fastest timescale
# in the system. The fastest here is GH elimination, 1/KE = 0.04 day, so
# 0.001 day gives us about 40 steps across it. Comfortable.
