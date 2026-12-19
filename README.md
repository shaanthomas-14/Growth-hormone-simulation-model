# Growth-hormone-simulation-model

Python simulation of growth hormone treatment for a child of a given body weight and height, mainly for GH deficiency. Models weight-based dosing, the GH–IGF-1 feedback loop, growth speed, and growth plate closure to explore at what dose extra hormone stops adding height and starts causing harm. Experimental curiosity, not medical advice.

The front end is a small **Streamlit app**: type in a child, drag a dose slider,
and four charts redraw live. Everything underneath also runs from the command
line, one stage at a time.

---

## ⚠️ Disclaimer

**This is experimental curiosity. It is not medical advice and contains no
dosing recommendations.** The growth half of the model is fitted to published
CDC growth charts. The hormone half — every constant that actually decides the
answer to the question below — is invented placeholder values. Nothing here
should be used to reason about a real child's treatment.

---

## The question

For a child of a given body weight and height, **at what weight-based GH dose
does extra hormone stop adding height and start doing harm?**

## The short answer

In this model, for this child, with the plate-burning dial off:

| | |
|---|---|
| Treatment is overwhelmingly worth it | 0× → 1× is worth **+29.3 cm** of adult height |
| Benefit is essentially exhausted by | **≈ 3×** the replacement dose |
| Harm begins at | **≈ 2.4×**, and is total by 8× — *at the assumed 300 ng/mL threshold* |
| A free window exists from | **1× to 2.4×** — buys height at no cost by this metric |
| Does extra hormone ever make him **shorter**? | **No** — unless the β dial is switched on |

The last row is the most interesting result, and it is explained below: the
"fast growth burns the growth plate" hypothesis **provably cannot** make extra
hormone harmful, no matter how its strength is tuned.

---

## The subject

The child is now an **input**, not a constant: age, sex, body weight, height,
GH deficiency severity and pubertal stage are all set in the app (optionally
both parents' heights too, used only to draw a mid-parental line). The default,
and the subject every command-line stage uses, is the one the project was
built around.

A boy with **growth hormone deficiency**, age 11, 4'4" (132.08 cm), 63 lb
(28.576 kg). For context, the CDC median 11-year-old boy is 143.3 cm and
35.7 kg, so he is well below both, as untreated GH deficiency would predict.

The **"typical child" is not a second patient.** It is the **benchmark**: the
same boy with working GH glands and the same body weight, so only the hormone
differs. Treatment is measured against it, because reaching roughly typical
adult height is the point of treating GH deficiency.

---

## Running it

### The app

Install the libraries the project needs. `pip3` is Python's package installer;
`-r requirements.txt` tells it to read the list of libraries out of that file
instead of naming them one by one:

```bash
pip3 install -r requirements.txt
```

Start the app. `streamlit run` launches a small local web server, loads
`app.py` into it, and opens the page in your browser. Leave the command
running — closing it stops the app:

```bash
streamlit run app.py
```

Stop it with Ctrl-C in that terminal.

### The command-line stages

Everything, end to end (~5½ minutes). This runs the tests first and stops if
any fails, then every stage in order, writing figures into `figures/`:

```bash
python3 run_all.py
```

Everything except the two slow stages (~1 minute):

```bash
python3 run_all.py --quick
```

Just the tests (~1½ minutes):

```bash
python3 test_model.py
```

Or one stage at a time — each prints a results table and its own checks:

```bash
python3 stage1_run.py
```

## Files

| File | What it holds |
|---|---|
| `params.py` | Every constant, each labelled GIVEN / ASSUMED / CALIBRATED / FROM SOURCE |
| `pk_igf.py` | The **fast** model: GH pharmacokinetics, IGF-1, the RK4 integrator |
| `growth.py` | The **slow** model: growth speed, the fuel tank, the puberty timer, growing weight |
| `subject.py` | The per-child inputs: age, sex, weight, height, GHD severity, pubertal stage |
| `simulation.py` | The layer the app calls: runs the whole dose sweep at once, no Streamlit in it |
| `sweetspot.py` | The two sweet-spot rules, and the ASSUMED age/sex IGF-1 upper-normal curve |
| `app.py` | The Streamlit app: inputs, the dose slider, four charts, the disclaimer banner |
| `calibrate.py` | Solves the constants that are only meaningful inside the model |
| `stage7_fit.py` | Fits the constants that real data *can* pin down, to the CDC charts |
| `sensitivity.py` | Re-runs the harm metric at 250 / 300 / 400 ng/mL to show what rests on that choice |
| `test_model.py` | All 58 correctness checks, runnable on their own |
| `run_all.py` | Runs the tests then every stage in order |
| `stage1_run.py` … `stage4_run.py`, `stage6_run.py` | One stage each: results, checks, figures |
| `data/` | The CDC growth-chart CSVs, with `SOURCE.md` recording where they came from |

---

## The model

### Fast half — hormone (minutes to hours)

Three quantities: **D** = GH in the injection depot (µg), **A** = GH in the
blood (µg), **I** = IGF-1 (ng/mL).

```
dD/dt = −ka·D                                  (+ a dose pulse once per day)
dA/dt =  ka·D − ke·A + S_endo(I)
dI/dt =  kin · G/(G + EC50) − kout·I

G         = A / Vd                 blood GH concentration
Vd        = vd_per_kg · weight     so a heavier child is more dilute
S_endo(I) = S0 / (1 + I/I_fb)      his own GH, suppressed by IGF-1
```

The daily injection is a sudden jump in `D`, applied directly to the state
rather than written into the differential equations.

### Slow half — growth (months to years)

Four quantities: **H** = height (cm), **B** = fuel in the growth-plate tank,
**Φ** = the puberty clock (years), plus accumulated harm.

```
dH/dt = speed = baseline_speed(age) · f(I)
dB/dt = −(c0 + α·speed)
dΦ/dt = 1 + β·(I / I_fb)

f(I)  = I^h / (I^h + I50^h)        fraction of growth potential unlocked
W(t)  = W0 · (H(t)/H0)^2.935       body weight, Stage 4 onward
```

The plates close at whichever comes **first**: B reaching 0, or Φ reaching
`T_PUBERTY − AGE0`. Final height is the height at that instant, found by
interpolating within the step so the dose sweep comes out smooth.

- **α** is the dial for "faster growth burns the plate faster". Default **0**.
- **β** is the dial for "high IGF-1 brings puberty forward". Default **0**.

### Why the model is split in two

GH clears from the blood in about 40 minutes; height changes over years.
Simulating 7 years at the 1-minute steps the GH model needs would be millions
of steps per scenario — unworkable once Stage 3 runs dozens of them.

The way out: **while dose and body weight are constant, every day of the fast
model is identical once settled.** `pk_igf.daily_steady_cycle` computes that one
day once; the slow model reuses its summary. Stage 4 extends this by tabulating
the cycle over a grid of body weights and interpolating, since weight now
changes.

One subtlety the code is careful about: the slow model averages **f(I)** over
the day, not I. Because f is curved, `mean(f(I)) ≠ f(mean(I))`, and averaging I
first would overstate growth. There is a test for this.

---

## Honesty about the parameters

Every constant in `params.py` carries one of four tags:

| Tag | Meaning | Count |
|---|---|---|
| `GIVEN` | Supplied by the user (the child's age, height, weight, sex) | 4 |
| `FROM SOURCE` | Fitted to published CDC growth-chart data | 7 (+1 half) |
| `CALIBRATED` | **Solved for** so the model is self-consistent | 4 |
| `ASSUMED` | A plausible placeholder of roughly the right magnitude | 22 |

Every constant carries its tag on its own line, so the counts above are
checkable with `grep`. The "half" is `T_PUBERTY_YEARS`: read off a real curve,
but with a cut-off I chose.

The split matters more than the counts. **Every `FROM SOURCE` constant is in
the growth half; every constant in the hormone half is `ASSUMED`.** Growth
charts can say how fast a boy grows. They cannot say anything about how much
IGF-1 a dose of GH produces, so none of that was faked.

The parameter that matters most is `EC50_GH_NG_PER_ML` — it decides how quickly
the GH → IGF-1 curve saturates, which is the whole mechanism behind the
question — and it is `ASSUMED`. **The dose answers here are only as good as a
number I made up.**

### Who solves what

Two scripts fix constants, and they deliberately do different jobs:

- **`stage7_fit.py`** fits the constants real data *can* pin down — the six
  baseline-speed constants, the weight–height exponent, and the age growth
  stops — by least squares against the CDC median boy.
- **`calibrate.py`** solves the constants that are only meaningful relative to
  the model's own internals, and that no external dataset could supply:
  - `BASE_DOSE` — bisection for the dose bringing GHD IGF-1 up to the
    benchmark's.
  - `KIN` — so a typical untreated child settles at the benchmark IGF-1.
  - `ALPHA_MEDIUM` — bisection for the exact tipping point where the tank
    empties at the instant the timer would have fired. `ALPHA_HIGH` is twice it.

Order matters: `stage7_fit.py` first, then `calibrate.py`.

### An honest discrepancy worth knowing about

**1× is defined as the replacement dose** — the dose bringing IGF-1 to the
benchmark boy's level, and no further. For this child that is 0.01048 mg/kg/day,
or **0.299 mg/day / 2.10 mg/week**.

That is about **one third** of the commonly quoted clinical figure
(~0.03 mg/kg/day, itself unverified here). Two readings, and the model cannot
distinguish them from the inside:

1. The model is too sensitive to GH — most likely `EC50` is too low.
2. Real GH therapy deliberately aims **above** a typical child's IGF-1, because
   the goal is catch-up growth, not mere normality.

Both may be true. It is recorded rather than papered over.

---

## Results

### Stage 1 — the loop settles

Mean IGF-1 changes by less than 0.01% from one day to the next by day 29 in
every scenario. At 1× the child sits at 202.5 ng/mL against the benchmark's
202.5 — by construction, but it confirms the calibration.

### Stage 2 — treatment works, and saturates fast

| Scenario | IGF-1 | f(I) | Final height | vs benchmark | Harm |
|---|---|---|---|---|---|
| BENCHMARK typical | 203 | 0.828 | 164.9 cm | — | 0.00 |
| Untreated | 53 | 0.079 | 135.2 cm | −29.7 | 0.00 |
| **1× (replacement)** | 203 | 0.817 | **164.5 cm** | **−0.4** | 0.00 |
| 2× | 252 | 0.896 | 167.6 cm | +2.7 | 0.00 |
| 4× | 302 | 0.938 | 169.3 cm | +4.4 | 0.57 |
| 8× | 350 | 0.960 | 170.1 cm | +5.2 | 0.99 |

At 1× his height curve lies on top of the benchmark's — exactly what
replacement should do, and a good check that the calibration is coherent.

The `f(I)` column shows the saturation: at 1× he is already at 0.817 of a
maximum 1.0, so only 18% of growth potential remains to unlock however much more
hormone is given. Quadrupling the dose from 1× to 4× buys 4.8 cm and takes the
harm metric from 0 to 0.57.

### Stage 3 — the central result

**Where it stops helping** (smallest dose reaching 95% of the sweep's total
gain):

| α | Stops helping at | mg/day | Harm there |
|---|---|---|---|
| 0 | 3.00× | 0.90 | 0.35 |
| 0.00379 (medium) | 3.00× | 0.90 | 0.35 |
| 0.00757 (high) | 2.75× | 0.82 | 0.27 |

#### The fuel tank *provably* cannot make extra hormone harmful

Not "did not in our runs" — **cannot**. When the tank closes the plates, it is
empty at that moment:

```
c0·T + α·(height gained) = B0        ⟹    height gained = (B0 − c0·T)/α
```

T appears **only as a penalty**. A bigger dose grows the child faster, so the
tank empties *sooner*, so less of it leaked away on the time-based `c0` drain,
so height gained goes **up**. And when the timer closes the plates instead, T is
fixed and a faster child is simply taller. More dose means more height in both
regimes, for every α.

Verified numerically: `c0·T + α·gain` equals B0 = 1.000000 to six decimal places
at every dose tested, and a scan of α from 0 to 0.08 finds no downturn anywhere
— exactly as the algebra predicts. There is a test for both halves of this.

**This is a property of the hypothesis as specified, not of the numbers.** No
amount of tuning changes it, and the numbers were never tuned to try. The result
also survived Stage 5 refitting the entire growth curve to real data, which is
the strongest evidence that it is structural.

#### β is the one mechanism that can

β's penalty is paid in **IGF-1**, which keeps climbing with dose long after
growth speed has saturated — unlike α, whose penalty is paid in time, which a
faster-growing child spends less of. So β can overtake, and does:

| β | Best dose | Height there | Height at 10× | Lost by overdosing |
|---|---|---|---|---|
| 0 | 10× | 170.32 | 170.32 | — |
| 0.10 | 10× | 168.91 | 168.91 | — |
| **0.25** | **5.00×** | 165.67 | 165.45 | **0.22 cm** |
| 0.50 | 2.00× | 160.53 | 158.16 | 2.37 cm |
| 1.00 | 1.00× | 152.88 | 147.89 | 4.99 cm |

**β stays at 0 by default.** The table is an exploration of what the model can
do, not a change to its settings.

### Stage 4 — growing weight, and the dose following it

Over treatment at 1×, weight goes **28.6 → 54.0 kg**, so the dose goes
**0.299 → 0.566 mg/day** (2.10 → 3.96 mg/week), a 1.89× rise. This is what
"the dose follows the child" means in practice: the dose in mg/kg never
changes, but the amount injected nearly doubles.

IGF-1 drifts slightly **down** over the same period, 203 → 196 ng/mL. More
hormone and a proportionally bigger volume cancel; what does not cancel is his
own GH output, an absolute amount per day that gets more dilute as he grows.

**The grid.** Across starting weights of 22–44 kg and heights of 125–148 cm, the
"stops helping" dose varies only from **2.894× to 2.970×** — a spread of 0.076×.

That tiny spread *is* the finding: because the dose is already set in mg per
kg, a heavier child automatically receives proportionally more hormone, so the
saturation point lands at nearly the same multiple for every body. Weight-based
dosing is doing the job it exists to do.

Starting **height** shifts final height almost one-for-one and barely touches
the dose — see limitation 1 below.

### Stage 5 — the app, and making it fast enough to feel live

The brief was that moving the slider must redraw in about a second. It does
better than that, because of how the work is arranged.

The dose is deliberately **not** part of the cache key. `simulation.run_sweep`
runs **every dose the slider can select** — 81 of them, 0 to 0.08 mg/kg/day in
steps of 0.001 — in one go and caches the result against the child. Moving the
slider therefore runs **no simulation at all**; it only looks up a column and
redraws. Measured in a real browser: **105 ms median** per slider step. Changing
an input costs one fresh sweep, **0.65 s**.

Getting the sweep to 0.65 s took one idea. Profiling showed almost all the time
was Python interpreter overhead, not arithmetic — 0.19 s per dose in the
hormone half. Doses do not interact, so both halves were rewritten to integrate
**all 81 doses at once** as one array instead of 81 separate 3-number systems.
That moved the overhead from once-per-dose-per-step to once-per-step: **14×
faster on both halves**, and extra doses are now nearly free (41, 61 and 81
doses all take about the same 0.65 s, because the cost scales with time steps,
not doses).

The batch solvers are kept separate from the plain ones rather than replacing
them, and tests pin them together: IGF-1 agrees to 1e-9, final height to
**5.12e-12 cm**, including the fuel-tank closure branch.

### Stage 6 — the model sweet spot

The sweet spot is the dose at which **either**

- **(a)** a further 10% of dose adds less than **0.25 cm** of predicted final
  height, **or**
- **(b)** IGF-1 first rises above the upper-normal range for that age and sex,

**whichever comes first.** The app and `stage6_run.py` both report *which rule
fired*, because the two say different things: "there is no more height to buy"
and "this is outside the normal range" are not the same statement, and the
second one leaves benefit on the table.

**It is not a recommendation and not a dose.** It is a landmark on a curve
produced by a model whose hormone constants are invented. Nothing in the code
or the app calls it anything else — there is a test that greps every `.py` and
`.md` file in the project for that phrasing and fails if it finds any.

Both rules genuinely decide somewhere: across ages 7–16 and both sexes, the
height rule decides 13 of 20 cases and the IGF-1 rule 7. The IGF-1 rule binds
for **younger** children, because the assumed normal range is lowest before
puberty, so a given IGF-1 level leaves it sooner.

| | male | female |
|---|---|---|
| age 7 | 0.0065 (IGF-1 rule) | 0.0075 (IGF-1 rule) |
| age 11 | 0.0255 (height rule) | 0.0165 (height rule) |
| age 16 | 0.0205 (height rule) | 0.0165 (height rule) |

**The honest problem with rule (b).** It needs an age- and sex-specific IGF-1
upper-normal range, and **this project has no such table.** The CDC charts hold
heights and weights, not hormone levels. Rather than invent a citation, the
curve in `sweetspot.py` is an explicitly `ASSUMED` shape — a broad pubertal
hump on a flat base — anchored so it equals this project's own 300 ng/mL
threshold at the reference child's age and sex. Real published limits are
**higher** than this curve, so rule (b) fires **earlier** here than it would
against real data. The module, the app and the stage script all say so.

The 0.25 cm threshold in rule (a) is likewise a judgement call, so it is
reported rather than buried: at 0.05 cm the reference child's sweet spot is
0.0255 (IGF-1 rule), at 0.5 cm it is 0.0115, at 1.0 cm it is 0.0005. A stricter
threshold always moves it down, never up; there is a test for that.

### Stage 7 — fitting the growth half to real data

The CDC 2000 growth charts (stature-for-age and weight-for-age medians, **both
sexes**, ages 6–19) replaced guesses with fits. How the guesses held up, for
the boys:

| What | I assumed | Data says | Gap |
|---|---|---|---|
| Height at 11 | 143.5 cm | 143.3 cm | 0.2 cm |
| Adult height | 176.0 cm | 176.8 cm | 0.8 cm |
| Peak growth speed | 9.5 cm/yr | 7.91 cm/yr | 1.59 cm/yr |
| Age of peak speed | 13.5 | 13.38 | 0.12 |
| Growth stops at | 18.3 | 18.3 | — |
| Weight–height exponent | 3.0 | **2.8426** | 0.157 |

The fitted speed curves track the data to an RMS gap of 0.0579 cm/yr for boys
and 0.0518 for girls, against speeds of 5–9 cm/yr — well under 1%. The
functional form (logistic decline plus a Gaussian pubertal bump) was the right
shape; only the constants were wrong.

**The window was widened from 11–19 to 6–19** once age became an input, since a
fit that starts at 11 is useless for a 7-year-old. That costs accuracy
honestly: RMS rises from 0.014 cm/yr at 11–19 to 0.058 at 6–19. Still under 1%,
and now the fit covers every age the app offers.

**The best evidence the fit found something real.** Nothing told the optimiser
that girls enter puberty earlier — the peak age was free to land anywhere from
7 to 19 for both sexes. It came out **1.75 years earlier for girls** (11.84 vs
13.58), which is about the real difference.

**The peak-velocity "gap" is not an error.** CDC medians are
**cross-sectional**: they average children whose growth spurts happen at
different ages, which flattens and widens the peak. An individual boy really
does hit 9–10 cm/yr. The two numbers measure different things, and
`data/SOURCE.md` spells this out.

**The exponent is a win for the reasoning.** 3.0 came from geometric
similarity — weight is volume-like, height is a length, so a child keeping the
same shape gains weight as the cube of height. The data says 2.8426 for boys
and 2.9457 for girls. The argument was sound and the data agrees to within a
few percent for both.

**Refitting changed the numbers and not the conclusion.** The calibrated α
tipping point moved from 0.00677 to 0.00379, every final height shifted by a
few millimetres, and the answer to the central question did not move at all.

**One check worth having.** An earlier run came back with the girls'
`decline_mid` sitting exactly on its lower bound of 10.0 — the bound was
choosing the value, not the data. The bounds were widened and the script now
**fails** if any fitted constant is pinned against one. The girls' RMS improved
from 0.0682 to 0.0518.

---

## How much rests on the harm threshold?

The harm metric is "the fraction of the day IGF-1 spends above normal", and
"normal" is `I_UPPER_NORMAL_NG_PER_ML = 300`, a number I chose. `sensitivity.py`
re-runs the sweep at 250, 300 and 400 ng/mL to show what that choice is worth.

**First, what the threshold cannot touch.** It appears nowhere in the
pharmacokinetics, the IGF-1 loop, growth speed, the fuel tank or the puberty
timer — only in the scorecard. So final height at every dose, "benefit stops at
3×", and the central result about α are all *identical* at every threshold.
There is a test that enforces this.

| Threshold | Harm starts | Harm = 0.5 | Harm = 1.0 | Free window |
|---|---|---|---|---|
| 250 ng/mL | 1.12× | 1.88× | 4.12× | 1× to 1.12× |
| **300 ng/mL** (current) | **2.38×** | **3.62×** | **8.12×** | **1× to 2.38×** |
| 400 ng/mL | never | never | never | — |

**The replacement dose is free at all three**, so "1× costs nothing" is not an
artefact of picking 300.

**But where harm *begins* moves by a factor of 2.1** — 1.12× at 250 against
2.38× at 300. So "harm begins at about 2.4×" is a statement about the 300 ng/mL
threshold, not about the child, and it has to be quoted with its threshold.

**The most useful thing the sweep turned up:** the highest IGF-1 this model
ever produces, at any dose up to 10× and any moment of the day, is **391
ng/mL**. A threshold of 400 can therefore never be crossed — the metric isn't
merely conservative there, it is identically zero and measures nothing. That
puts a hard ceiling on how high the threshold can sensibly go, and the ceiling
is a property of the hormone half of the model (`EC50` above all), not of the
threshold.

**Net: the height side of the answer is solid and the harm side is soft.** That
asymmetry points at the same culprit as everything else here — the half of the
model with no data in it.

---

## Known simplifications

These are deliberate, and they bound what the model can be asked:

1. **The starting deficit is never recovered.** Growth speed does not depend on
   how tall the child already is, so a boy starting 7 cm shorter finishes 7 cm
   shorter. Treatment restores the *rate*, not the lost ground. Real catch-up
   growth is faster than normal for a while; nothing here reproduces that. This
   is the most consequential limitation in the project.
2. **The hormone half is entirely assumed.** It is also the half that decides
   the answer. See the honesty section above.
3. **Endogenous GH is released smoothly**, not in the sharp night-time pulses
   real children produce. Only the daily average is modelled, so the model says
   nothing about pulse timing or shape.
4. **One compartment for the blood**, no separate tissue compartment.
5. **IGF-1 binding proteins are not modelled**; their effect is folded into the
   single clearance rate `kout`.
6. **No puberty hormones, no nutrition, no bone age.** Sex enters only through
   the puberty timings.
7. **Growth stops abruptly** at closure rather than tapering. By 18.3 the speed
   is under 0.5 cm/year, so the jump is small, but it is a jump.
8. **Weight follows height by a fixed power law.** Real children gain weight
   partly independently of height, especially in puberty — visible in the
   Stage 7 figure as the one place a single power law cannot match the curve.
9. **Stages 1–3 freeze body weight** at W0. Stage 4 is the one that does not.
10. **The harm metric is crude**: the fraction of time IGF-1 spends above an
    assumed upper-normal threshold. It counts exposure, not consequences, and
    the threshold is a number I chose — see the sensitivity section above for
    exactly how much that choice is worth.

## Tests

`python3 test_model.py` runs 58 checks covering: no negative hormone levels,
the loop reaching steady state, weight-dilution scaling, monotonicity of IGF-1
and harm in dose, height never decreasing, the plates never closing after the
timer, the fuel-tank identity, α never producing a downturn, β producing one,
the weight power law, the frozen-weight regression against Stage 2, the dose
tracking a growing child, and convergence of both time steps.

Added with the app: that the batch solvers match the plain ones to 1e-9, that
every combination of inputs the app offers produces a valid sweep (2 sexes × 3
ages × 4 pubertal stages × 2 severities = 48 full sweeps), that a whole sweep
finishes in under 2.5 seconds, that both sweet-spot rules fire somewhere and
the earlier one wins, and that no file anywhere in the project calls the sweet
spot a recommendation.

They use plain `assert` and no test framework, to keep the dependencies light.
`run_all.py` runs them first and stops if any fails, so no stage can report
results from broken code.
