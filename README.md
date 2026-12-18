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

## Status

| Stage | What it adds | Done |
|---|---|---|
| 1 | GH dosing (pharmacokinetics) + the IGF-1 feedback loop | ✅ |
| 2 | Growth speed and growth-plate closure; height vs age | ⬜ |
| 3 | Dose sweep across alpha values + harm metric | ⬜ |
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
```

That prints a results table plus a set of sanity checks, and writes
`figures/stage1_gh_igf.png`.

## Files

| File | What it holds |
|---|---|
| `params.py` | Every constant, each labelled ASSUMED / CALIBRATED / FROM SOURCE |
| `pk_igf.py` | The Stage 1 equations and the RK4 integrator |
| `stage1_run.py` | Runs the Stage 1 scenarios, prints checks, draws the figure |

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
