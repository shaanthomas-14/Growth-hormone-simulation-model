# Growth-hormone-simulation-model

Python simulation of growth hormone treatment for a child of a given body weight and height, mainly for GH deficiency. Models weight-based dosing, the GH–IGF-1 feedback loop, growth speed, and growth plate closure to explore at what dose extra hormone stops adding height and starts causing harm. Experimental curiosity, not medical advice.
---

## ⚠️ Disclaimer

**This is experimental curiosity. It is not medical advice and contains no
dosing recommendations.** Every number in `params.py` is either an invented
placeholder or a value I turned until the output looked sensible. None of it
has been fitted to patient data or taken from a clinical source. Nothing here
should be used to reason about a real child's treatment.

## Research question

For a child of a given body weight and height, at what weight-based GH dose
does extra hormone stop adding height and start doing harm?

## Who this models

The subject is a child with **growth hormone deficiency**. Every treated
scenario uses the deficient endogenous-GH setting.

The "typical child" is **not a second patient** — it is the **benchmark**, the
adult height the deficient child's treatment is being measured against, since
reaching roughly typical adult height is the point of treating GH deficiency.
Read "typical" as "the target" throughout the output.

## Status

| Stage | What it adds | Done |
|---|---|---|
| 1 | GH dosing (pharmacokinetics) + the IGF-1 feedback loop | ✅ |
| 2 | Growth speed and growth-plate closure; height vs age | ✅ |
| 3 | Dose sweep across alpha values + harm metric | ✅ |
| 4 | Variable weight and height; weight grows with the child | ⬜ |
| 5 | (Optional) fit to real data | ⬜ |

## Running it

Needs Python 3 with `numpy` and `matplotlib`:

```bash
pip3 install numpy matplotlib
```

Then, from inside the repository folder:

```bash
python3 stage1_run.py
python3 stage2_run.py
python3 stage3_run.py
```

Each prints a results table plus a set of sanity checks, and writes a figure
into `figures/`. Stage 1 takes a second or two; Stage 2 takes about 15.

## Files

| File | What it holds |
|---|---|
| `params.py` | Every constant, each labelled ASSUMED / CALIBRATED / FROM SOURCE |
| `pk_igf.py` | The fast model: GH pharmacokinetics, IGF-1, and the RK4 integrator |
| `growth.py` | The slow model: growth speed, the fuel tank, the puberty timer |
| `stage1_run.py` | Stage 1 scenarios, checks and figure |
| `stage2_run.py` | Stage 2 scenarios, checks and figure |
| `stage3_run.py` | Stage 3 dose sweep, alpha and beta analysis, two figures |
| `calibrate.py` | Solves for the calibrated constants; prints them to copy into `params.py` |

## The Stage 1 model

Three quantities are tracked over time:

- **D** — GH sitting in the injection depot under the skin (µg)
- **A** — GH circulating in the blood (µg)
- **I** — IGF-1 concentration in the blood (ng/mL)

```
dD/dt = -ka·D                                  (+ a dose pulse once per day)
dA/dt =  ka·D − ke·A + S_endo(I)
dI/dt =  kin · G/(G + EC50) − kout·I

G        = A / Vd                 blood GH concentration
Vd       = vd_per_kg · weight     so a heavier child is more dilute
S_endo(I)= S0 / (1 + I/I_fb)      the body's own GH, suppressed by IGF-1
```

The daily injection is a sudden jump in `D`, so it is applied directly to the
state rather than being written into the differential equations. Everything
else is stepped forward with fourth-order Runge-Kutta at `dt` = 0.001 day.

## The Stage 2 model

Three more quantities, changing over years rather than minutes:

- **H** — height (cm)
- **B** — fuel left in the growth-plate tank (starts at 1, no real units)
- **Φ** — the puberty clock (years)

```
dH/dt   = speed = baseline_speed(age) · f(I)
dB/dt   = −(c0 + α · speed)
dΦ/dt   = 1 + β · (I / I_fb)

f(I)    = I^h / (I^h + I50^h)        fraction of growth potential unlocked
```

`baseline_speed(age)` is an S-shaped decline plus a bell-shaped puberty bump.
The plates close at whichever comes **first**: B reaching 0, or Φ reaching
`T_PUBERTY − AGE0`. Final height is the height at that instant.

α is the dial for "faster growth burns the plate faster", default **0**.
β is the optional dial for "high IGF-1 brings puberty forward", default **0**.
At β = 0 the clock runs at exactly 1 year per year, so the timer fires exactly
at `T_PUBERTY`.

### Why the model is split into a fast half and a slow half

GH clears from the blood in about 40 minutes; height changes over years.
Simulating 10 years at the 1-minute steps the GH model needs would be roughly
5 million steps per scenario — unworkable in plain Python once Stage 3 runs
dozens of scenarios.

The way out: **while dose and body weight are held constant, every day of the
fast model is identical once it has settled.** So `pk_igf.daily_steady_cycle`
computes that one settled day once, and the slow model reuses its summary.
This is standard timescale separation.

One subtlety worth knowing: the slow model averages **f(I)** over the day, not
I. Because f is curved, `mean(f(I)) ≠ f(mean(I))`, and averaging I first would
overstate growth.

## Known simplifications

These are deliberate, and they limit what the model can be asked:

1. **Body weight is held constant** at `W0_KG` for Stages 1–3. A real child
   gets heavier as they grow, which changes both the total dose and the volume
   the hormone spreads into. Stage 4 fixes this.
2. **Endogenous GH is released smoothly**, not in the sharp night-time pulses
   real children produce. Only the daily average is modelled, so the model can
   say nothing about pulse timing or shape.
3. **One compartment for the blood.** No separate tissue compartment, no
   protein binding modelled explicitly for GH.
4. **IGF-1 binding proteins are not modelled.** Their effect is folded into the
   single clearance rate `kout`.
5. **No puberty hormones, no nutrition, no bone age, no sex differences.**
6. **The pubertal growth spurt peaks at about 6.5 cm/year** in the benchmark
   child. A real spurt is more like 8–10 cm/year. I left this rather than tune
   it upward, because the research question depends on the shape (fast, then
   slowing, then stopping), not the exact peak.
7. **Growth stops abruptly** at closure rather than tapering. By age 16 the
   speed is already under 1 cm/year, so the jump is small, but it is a jump.

## Honesty about the parameters

There are currently **zero** parameters marked `FROM SOURCE`. I did not want to
attach citations I had not checked. Each constant in `params.py` carries one of:

- `ASSUMED` — a plausible placeholder of roughly the right magnitude; not
  taken from a paper.
- `CALIBRATED` — chosen so one named model output lands at a target value
  (e.g. `kin` is set so a typical untreated child sits near 200 ng/mL IGF-1).
- `FROM SOURCE` — would name a real source. None yet.

The parameter that matters most to the research question is `EC50_GH_NG_PER_ML`,
because it decides how quickly the GH → IGF-1 curve saturates — that is, how
soon extra hormone stops producing extra IGF-1.

## Stage 1 results

With the GH-deficient child (10 y, 30 kg, 138 cm — all ASSUMED), after the loop
has settled:

| Scenario | mean blood GH (ng/mL) | mean IGF-1 (ng/mL) | fraction of day above 300 |
|---|---|---|---|
| Typical child, untreated | 3.3 | 198 | 0.00 |
| GH-deficient, untreated | 0.6 | 51 | 0.00 |
| GH-deficient, 1× dose | 17.4 | 277 | 0.30 |
| GH-deficient, 2× dose | 34.5 | 327 | 0.79 |
| GH-deficient, 4× dose | 68.8 | 373 | 1.00 |

Two things worth noticing:

- **The loop settles.** Mean IGF-1 changes by less than 0.01% from one day to
  the next by day 29, in every scenario.
- **IGF-1 saturates hard.** Blood GH goes up 4× from the 1× to the 4× dose, but
  mean IGF-1 only rises from 277 to 373 — a 35% increase. This is the
  saturating `G/(G + EC50)` term doing its job, and it is the mechanism behind
  the research question.

A caveat on the harm metric: at the ASSUMED threshold of 300 ng/mL, even the
1× reference dose spends 30% of each day above the line. That means the
threshold and the base dose are not consistently calibrated with each other.
Both are placeholders, so this is expected — but it means the absolute value of
the harm metric is meaningless right now. Only its *trend with dose* carries
information.

### Sanity checks (all passing)

- A 0× dose reproduces the untreated baseline exactly.
- No hormone level ever goes negative.
- Doubling body weight at the same **total** dose halves the blood GH
  concentration (17.4 → 8.7 ng/mL, ratio 0.50).
- IGF-1 rises monotonically with dose.

## Stage 2 results

With α = 0 (the "faster growth burns the plate" hypothesis switched off, so
the puberty timer always closes the plates at 16):

| Scenario | IGF-1 | f(I) | final height | vs benchmark | harm |
|---|---|---|---|---|---|
| BENCHMARK typical, untreated | 198 | 0.818 | 165.7 cm | — | 0.00 |
| GH-deficient, untreated | 51 | 0.071 | 140.4 cm | −25.2 cm | 0.00 |
| GH-deficient, 1× | 277 | 0.921 | 169.1 cm | +3.5 cm | 0.30 |
| GH-deficient, 2× | 327 | 0.951 | 170.1 cm | +4.5 cm | 0.79 |
| GH-deficient, 4× | 373 | 0.967 | 170.7 cm | +5.0 cm | 1.00 |
| GH-deficient, 8× | 414 | 0.976 | 171.0 cm | +5.3 cm | 1.00 |

**Diminishing returns are stark.** What each dose doubling buys:

| Step | Height gained | Harm metric |
|---|---|---|
| 0× → 1× | **+28.70 cm** | 0.30 |
| 1× → 2× | +1.02 cm | 0.79 |
| 2× → 4× | +0.54 cm | 1.00 |
| 4× → 8× | +0.30 cm | 1.00 |

Going from no treatment to the base dose is worth nearly 29 cm. Going from 1×
all the way to 8× — eight times the hormone — buys another 1.9 cm, while the
harm metric goes from 0.30 to 1.00. That is the research question's answer
taking shape: in this model the benefit is essentially exhausted at the base
dose, and everything above it is nearly pure cost.

The mechanism is visible in the `f(I)` column. By the 1× dose f is already
0.921 out of a maximum of 1.0, so there is only 8% of growth potential left to
unlock no matter how much more hormone is given.

### Turning the α dial

| Scenario | α = 0 | α = 0.010 | α = 0.020 |
|---|---|---|---|
| untreated | 140.4 cm, closed 16.00 | 140.4 cm, closed 16.00 | 140.4 cm, closed 16.00 |
| 1× | 169.1 cm, closed 16.00 | 168.9 cm, closed 15.76 | 164.1 cm, closed **13.98** |
| 2× | 170.1 cm, closed 16.00 | 169.8 cm, closed 15.68 | 164.6 cm, closed 13.90 |
| 4× | 170.7 cm, closed 16.00 | 170.3 cm, closed 15.64 | 164.8 cm, closed 13.86 |
| 8× | 171.0 cm, closed 16.00 | 170.6 cm, closed 15.62 | 164.9 cm, closed 13.84 |

At α = 0.020 the tank, not the timer, closes the plates — two years early —
and costs about 5 cm of adult height.

### ⚠️ The honest negative result

**In this model, as it currently stands, extra hormone never lowers final
height.** At every α tested, final height still rises with dose — just by
less and less. At α = 0.020 the 8× dose still ends up 0.8 cm *taller* than
the 1× dose, not shorter.

The reason is a race the dose can't lose. Raising the dose does close the
plates earlier (13.98 → 13.84 years at high α), but it also raises growth
speed, and in this parameterisation the speed gain always slightly outruns the
lost time. A genuine downturn would need the plate-burning effect to be
stronger relative to the growth benefit than any α tested here makes it.

I have not tuned the numbers to manufacture a downturn. Stage 3 sweeps α
continuously to find whether a downturn exists anywhere in the range, and if
it does not, that is the result.

### Sanity checks (all passing)

- Height never decreases in any scenario.
- The plates never close later than the puberty timer.
- With α = 0 the timer always closes the plates (the tank is slack by design).
- Treating the deficient child beats not treating them (140.4 → 169.1 cm).
- A bigger α never gives a taller adult.
- Fuel never goes negative.
- β = 0 leaves the puberty timer exactly at `T_PUBERTY`.

## Stage 3 results — the answer to the research question

Dose swept from 0× to 10× in steps of 0.25×, for three α values.

| Dose | mg/day | IGF-1 | Harm | α=0 | α=0.00677 | α=0.01354 |
|---|---|---|---|---|---|---|
| 0× | 0.000 | 53 | 0.00 | 135.2 | 135.2 | 135.2 |
| 1× | 0.299 | 203 | 0.00 | 164.2 | 164.2 | 162.3 |
| 2× | 0.599 | 252 | 0.00 | 167.3 | 167.2 | 164.5 |
| 3× | 0.898 | 281 | 0.35 | 168.3 | 168.2 | 165.2 |
| 5× | 1.497 | 317 | 0.71 | 169.2 | 169.1 | 165.8 |
| 10× | 2.995 | 364 | 1.00 | 170.0 | 169.8 | 166.2 |

**Where does it stop helping?** Defined as the smallest dose reaching 95% of
the total height gain the sweep achieves: **3.00×** at α = 0 and α = 0.00677,
**2.25×** at α = 0.01354. At 3× the harm metric is already 0.35.

### The fuel tank provably cannot make extra hormone harmful

Not "did not in our runs" — *cannot*. When the tank is what closes the plates,
it is empty at closure:

```
c0·T + α·(height gained) = B0        so    height gained = (B0 − c0·T)/α
```

T appears only as a penalty. A bigger dose grows the child faster, so the tank
empties **sooner**, so less of it leaked away on the time-based `c0` drain, so
height gained goes **up**. And when the timer closes the plates instead, T is
fixed and a faster child is simply taller. More dose means more height in both
regimes, for every α.

The identity was verified numerically — `c0·T + α·gain` equals B0 = 1.000000 to
six decimal places at every dose tested. A scan of α from 0 to 0.08 found no
downturn anywhere, exactly as the algebra predicts.

### β is the one mechanism that can

β makes the puberty clock run fast when IGF-1 is high. Its penalty is paid in
**IGF-1**, which keeps climbing with dose long after growth speed has saturated
— unlike α, whose penalty is paid in time, which a faster-growing child spends
less of. So β can overtake, and does:

| β | Best dose | Height there | Height at 10× | Lost by overdosing |
|---|---|---|---|---|
| 0 | 10× | 169.96 | 169.96 | — |
| 0.1 | 10× | 168.53 | 168.53 | — |
| **0.25** | **3.50×** | 164.55 | 163.74 | **0.81 cm** |
| 0.50 | 1.25× | 158.03 | 153.23 | 4.80 cm |
| 1.00 | 0.75× | 148.86 | 142.81 | 6.05 cm |

**β stays at 0 by default.** This is an exploration of what the model can do,
not a change to its settings.

### So: at what dose does extra hormone stop adding height and start doing harm?

In this model, with β off:

- **Height benefit is essentially exhausted by about 3×** the replacement dose.
- **Harm starts at about 2.5×**, where IGF-1 first crosses the threshold, and
  reaches 100% of the day by 8×.
- There is a window from roughly 1× to 2.5× where dose still buys height at no
  cost by this metric. Above ~3× it is nearly pure cost.
- **Extra hormone never makes him shorter** unless β is switched on — and then
  the best dose drops sharply, to 3.5× at β = 0.25 and below 1× at β = 0.5.

Every one of those numbers rests on ASSUMED parameters. The *shape* of the
answer — a steep early benefit, a hard saturation, and a harm metric that keeps
climbing after the benefit has stopped — is more trustworthy than any
particular dose multiple.
