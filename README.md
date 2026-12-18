# Growth-hormone-simulation-model

Python simulation of growth hormone treatment for a child of a given body weight and height, mainly for GH deficiency. Models weight-based dosing, the GH–IGF-1 feedback loop, growth speed, and growth plate closure to explore at what dose extra hormone stops adding height and starts causing harm. Experimental curiosity, not medical advice.

---

## ⚠️ Disclaimer

**This is experimental curiosity. It is not medical advice and contains no
dosing recommendations.** Every number in `params.py` is either an invented
placeholder or a value solved for to make the model self-consistent. None of it
has been fitted to patient data or taken from a clinical source. Nothing here
should be used to reason about a real child's treatment.

---

## The question

For a child of a given body weight and height, **at what weight-based GH dose
does extra hormone stop adding height and start doing harm?**

## The short answer

In this model, for this child, with the plate-burning dial off:

| | |
|---|---|
| Treatment is overwhelmingly worth it | 0× → 1× is worth **+29 cm** of adult height |
| Benefit is essentially exhausted by | **≈ 3×** the replacement dose |
| Harm begins at | **≈ 2.5×**, and is total by 8× |
| A free window exists from | **1× to 2.5×** — buys height at no cost by this metric |
| Does extra hormone ever make him **shorter**? | **No** — unless the β dial is switched on |

The last row is the most interesting result, and it is explained below: the
"fast growth burns the growth plate" hypothesis **provably cannot** make extra
hormone harmful, no matter how its strength is tuned.

---

## The subject

A boy with **growth hormone deficiency**, age 11, 4'4" (132.08 cm), 63 lb
(28.576 kg). For context — not used by the model — a typical 11-year-old boy is
around 143 cm and 36 kg, so he is well below both, as untreated GH deficiency
would predict.

The **"typical child" is not a second patient.** It is the **benchmark**: the
same boy with working GH glands and the same body weight, so only the hormone
differs. Treatment is measured against it, because reaching roughly typical
adult height is the point of treating GH deficiency.

---

## Running it

Needs Python 3 with `numpy` and `matplotlib`:

```bash
pip3 install numpy matplotlib
```

Everything, end to end (~4 minutes):

```bash
python3 run_all.py
```

Just the tests (~40 seconds):

```bash
python3 test_model.py
```

Or one stage at a time:

```bash
python3 stage1_run.py
```

Each stage prints a results table and its own checks, and writes a figure into
`figures/`.

## Files

| File | What it holds |
|---|---|
| `params.py` | Every constant, each labelled ASSUMED / CALIBRATED / GIVEN / FROM SOURCE |
| `pk_igf.py` | The **fast** model: GH pharmacokinetics, IGF-1, the RK4 integrator |
| `growth.py` | The **slow** model: growth speed, the fuel tank, the puberty timer, growing weight |
| `calibrate.py` | Solves for the calibrated constants and prints them to copy into `params.py` |
| `test_model.py` | All 27 correctness checks, runnable on their own |
| `run_all.py` | Runs the tests then every stage in order |
| `stage1_run.py` … `stage4_run.py` | One stage each: results, checks, figures |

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
W(t)  = W0 · (H(t)/H0)³            body weight, Stage 4 onward
```

The plates close at whichever comes **first**: B reaching 0, or Φ reaching
`T_PUBERTY − AGE0`. Final height is the height at that instant, found by
interpolating within the step so the dose sweep comes out smooth.

- **α** is the dial for "faster growth burns the plate faster". Default **0**.
- **β** is the dial for "high IGF-1 brings puberty forward". Default **0**.

### Why the model is split in two

GH clears from the blood in about 40 minutes; height changes over years.
Simulating 6.5 years at the 1-minute steps the GH model needs would be millions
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
| `CALIBRATED` | **Solved for** so the model is self-consistent | 6 |
| `ASSUMED` | A plausible placeholder of roughly the right magnitude | the rest |
| `FROM SOURCE` | Would name a real source | **0** |

**There are zero `FROM SOURCE` parameters.** No citations were invented to fill
the gap. If you have real values, they are drop-in replacements.

The parameter that matters most is `EC50_GH_NG_PER_ML` — it decides how quickly
the GH → IGF-1 curve saturates, which is the whole mechanism behind the
question.

### What `calibrate.py` solves rather than guesses

- `V_MAX` and `PUBERTY_AMP` — solved together from two targets at once: a
  9.5 cm/yr peak velocity and a 32.5 cm gain over the window. Growth speed is
  linear in both constants and both targets are linear in growth speed, so it is
  a 2×2 linear system, iterated a few times because the age of peak speed
  shifts slightly.
- `BASE_DOSE` — found by bisection as the dose bringing IGF-1 to the benchmark.
- `ALPHA_MEDIUM` — found by bisection as the exact tipping point where the tank
  empties at the instant the timer would have fired.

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
| BENCHMARK typical | 203 | 0.828 | 164.6 cm | — | 0.00 |
| Untreated | 53 | 0.079 | 135.2 cm | −29.4 | 0.00 |
| **1× (replacement)** | 203 | 0.817 | **164.2 cm** | **−0.4** | 0.00 |
| 2× | 252 | 0.896 | 167.3 cm | +2.7 | 0.00 |
| 4× | 302 | 0.938 | 168.9 cm | +4.3 | 0.57 |
| 8× | 350 | 0.960 | 169.8 cm | +5.2 | 0.99 |

At 1× his height curve lies on top of the benchmark's — exactly what
replacement should do, and a good check that the calibration is coherent.

The `f(I)` column shows the saturation: at 1× he is already at 0.817 of a
maximum 1.0, so only 18% of growth potential remains to unlock however much more
hormone is given.

### Stage 3 — the central result

**Where it stops helping** (smallest dose reaching 95% of the sweep's total
gain): **3.00×** at α = 0 and α = 0.00677, **2.25×** at α = 0.01354. At 3× the
harm metric is already 0.35.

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
amount of tuning changes it. If you want a model where overdosing costs height,
the fuel-tank mechanism alone will not give you one.

#### β is the one mechanism that can

β's penalty is paid in **IGF-1**, which keeps climbing with dose long after
growth speed has saturated — unlike α, whose penalty is paid in time, which a
faster-growing child spends less of. So β can overtake, and does:

| β | Best dose | Height there | Height at 10× | Lost by overdosing |
|---|---|---|---|---|
| 0 | 10× | 169.96 | 169.96 | — |
| 0.1 | 10× | 168.53 | 168.53 | — |
| **0.25** | **3.50×** | 164.55 | 163.74 | **0.81 cm** |
| 0.50 | 1.25× | 158.03 | 153.23 | 4.80 cm |
| 1.00 | 0.75× | 148.86 | 142.81 | 6.05 cm |

**β stays at 0 by default.** The table is an exploration of what the model can
do, not a change to its settings.

### Stage 4 — growing weight, and the dose following it

Over treatment at 1×, weight goes **28.6 → 54.5 kg**, so the dose goes
**0.299 → 0.571 mg/day** (2.10 → 4.00 mg/week), a 1.91× rise.

IGF-1 drifts slightly **down** over the same period, 203 → 196 ng/mL. More
hormone and a proportionally bigger volume cancel; what does not cancel is his
own GH output, an absolute amount per day that gets more dilute as he grows.

**The grid.** Across starting weights of 22–44 kg and heights of 125–148 cm, the
"stops helping" dose varies only from **2.89× to 2.97×** — a spread of 0.077×.

That tiny spread *is* the finding: because the prescription is already in mg per
kg, a heavier child automatically receives proportionally more hormone, so the
saturation point lands at nearly the same multiple for every body. Weight-based
dosing is doing the job it exists to do.

Starting **height** shifts final height almost one-for-one and barely touches
the dose — see the limitations below.

---

## Known simplifications

These are deliberate, and they bound what the model can be asked:

1. **The starting deficit is never recovered.** Growth speed does not depend on
   how tall the child already is, so a boy starting 7 cm shorter finishes 7 cm
   shorter. Treatment restores the *rate*, not the lost ground. Real catch-up
   growth is faster than normal for a while; nothing here reproduces that. This
   is the most consequential limitation in the project.
2. **Endogenous GH is released smoothly**, not in the sharp night-time pulses
   real children produce. Only the daily average is modelled, so the model says
   nothing about pulse timing or shape.
3. **One compartment for the blood**, no separate tissue compartment.
4. **IGF-1 binding proteins are not modelled**; their effect is folded into the
   single clearance rate `kout`.
5. **No puberty hormones, no nutrition, no bone age.** Sex enters only through
   the puberty timings.
6. **Growth stops abruptly** at closure rather than tapering. By 17.5 the speed
   is under 1 cm/year, so the jump is small, but it is a jump.
7. **Weight follows height by a fixed power law.** Real children gain weight
   partly independently of height, especially in puberty.
8. **Stages 1–3 freeze body weight** at W0. Stage 4 is the one that does not.

## Tests

`python3 test_model.py` runs 27 checks covering: no negative hormone levels,
the loop reaching steady state, weight-dilution scaling, monotonicity of IGF-1
and harm in dose, height never decreasing, the plates never closing after the
timer, the fuel-tank identity, α never producing a downturn, β producing one,
the frozen-weight regression against Stage 2, and convergence of both time
steps.

They use plain `assert` and no test framework, to keep the dependencies at
numpy and matplotlib.
