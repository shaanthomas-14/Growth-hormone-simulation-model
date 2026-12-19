# Working notes — where the project stands

All five stages are built, tested and pushed. This file is the running record
of what I decided on my own and why, so you can overrule any of it quickly.

---

## ❓ QUESTION FOR YOU — the one thing I still need you to decide

**On the adjustment card you selected all four options, but two of them
conflict, and I had to pick one. I picked "recalibrate the base dose" and
deliberately did NOT raise the harm threshold. Was that right?**

Here's why I chose that way:

- The two were framed as alternatives ("raise the harm threshold **instead**").
  Doing both would have double-counted the same problem.
- Recalibrating the dose fixed the mismatch **on its own**. The old 1× scored
  harm 0.30; the new 1× scores **0.00**, and 4× scores 0.57. So 300 ng/mL now
  discriminates usefully between doses, which is all we needed from it.
- Raising the threshold as well would have pushed real harm out of view. The
  threshold should be set by what counts as "above normal range", not reverse-
  engineered to make a chosen dose look safe.

**If you want it raised anyway it's a one-line change in `params.py`
(`I_UPPER_NORMAL_NG_PER_ML`).** I'd suggest instead running a sensitivity check
at 250 / 300 / 400 and reporting all three — that shows how much the conclusion
depends on the threshold without me picking a flattering number. Say the word.

Everything else I decided myself and documented below.

---

## ✅ What's finished

| Stage | State |
|---|---|
| 1 — GH dosing + IGF-1 loop | ✅ done |
| 2 — growth speed + growth plates | ✅ done |
| 3 — dose sweep + harm metric | ✅ done |
| 4 — variable weight, dose follows weight | ✅ done |
| 5 — fit to real data | ✅ done |

`python3 run_all.py` runs the lot in about 2.5 minutes: 27 tests, then five
stages, each printing its own sanity checks. Everything passes.

### Stage 5, the newest part

I fitted the **growth half** of the model to the CDC 2000 growth charts
(boys, ages 11–19). The data is vendored in `data/` with its provenance in
`data/SOURCE.md`. Seven constants moved from ASSUMED to FROM SOURCE.

How my guesses held up:

| What | I assumed | Data says |
|---|---|---|
| Height at 11 | 143.5 cm | 143.31 cm |
| Adult height | 176.0 cm | 176.85 cm |
| Age of peak speed | 13.5 | 13.38 |
| Weight–height exponent | 3.0 | 2.9352 |
| Peak growth speed | 9.5 cm/yr | 7.91 cm/yr |

The last row is the only big gap and **it is not an error**: CDC medians are
cross-sectional, so they average boys whose spurts happen at different ages,
which flattens the peak. An individual really does hit 9–10 cm/yr. Two
different quantities. Written up in `data/SOURCE.md` so nobody reads it as a
model failure later.

The exponent is the nicest result: I picked 3.0 from geometric similarity
(weight is volume-like, height is a length) and the data says 2.9352. The
reasoning was right to within 2%.

**Refitting changed the numbers and not the conclusion.** The α tipping point
moved 0.00677 → 0.00378, final heights shifted a few millimetres, and the
answer to the research question did not move at all. That is the strongest
evidence yet that the central result is structural rather than a fluke of my
made-up numbers.

### The headline finding

**The fuel-tank hypothesis provably cannot make extra hormone harmful** — not
"didn't in our runs", *cannot*. When the tank closes the plates:

```
c0·T + α·gain = B0     ⟹     gain = (B0 − c0·T)/α
```

Time only ever costs you. A bigger dose grows him faster, so the tank empties
sooner, so less of it leaked away on the steady drain — and he ends up
**taller**. Verified to six decimals at every dose, and scanned α from 0 to
0.08 to confirm.

The β dial *can* produce a downturn, because its penalty is paid in IGF-1,
which keeps rising after growth speed has saturated. At β = 0.25 the best dose
is 5× and pushing to 10× costs 0.22 cm. **β is still 0 by default** — I
explored it, I didn't switch it on.

---

## 🔧 What broke, and what I fixed

Nothing is left broken. These went wrong on the way:

1. **Stage 4's grid came out completely flat** — every cell read exactly
   `3.00x`. Not a real result: my dose grid had 0.5× steps and the 95%
   threshold landed in the same bin every time. Fixed by interpolating between
   grid points. The grid now resolves real variation, 2.894×–2.970×.
2. **Stage 3's cross-check compared against a hard-coded `164.2`**, so the
   moment Stage 5 refitted the growth curve it reported a failure that was
   really just a stale expectation. Now it computes the Stage 2 value live and
   compares the two. A frozen literal in a check is a trap.
3. **Stage 2's table header hard-coded `alpha=0.010 / 0.020`** after
   calibration changed the values — the labels were lying about which numbers
   produced the columns. Now derived from the constants.
4. **Stale comments in `params.py` after the refit**: the fuel-tank comment
   still said the timer fires at 16 and the child starts at 10, and the weight
   comment still quoted exponent 3.0. Both corrected.
5. **`params.py`'s docstring still claimed ZERO FROM SOURCE parameters** after
   Stage 5 made seven of them. That was the project's central honesty claim
   going stale — fixed, and every constant now carries its tag on its own line
   so the counts in the README are greppable.
6. **Label collisions** in several figures where curves converge and end-labels
   pile up. Switched to legends or nudged them apart.
7. **`www.cdc.gov` was blocked** by the sandbox network policy. Requested it on
   the environment allowlist, you approved, download worked.

---

## 🧭 Decisions I made on my own, and why

| Decision | Why |
|---|---|
| Redefined 1× as the **replacement dose** (0.01048 mg/kg/day) | The old 0.03 drove IGF-1 to 277 against a benchmark of 203, which is why even 1× looked harmful and treated kids finished *taller* than the benchmark. Both symptoms of a wrong reference point. |
| Did **not** raise the harm threshold | See the question at the top. |
| Split the fitting between two scripts | `stage5_fit.py` fits what real data can pin down; `calibrate.py` solves what's only meaningful inside the model. Mixing them would have let a model-internal choice masquerade as data. |
| Fitted only the **growth** half in Stage 5 | Growth charts say nothing about how much IGF-1 a GH dose produces. Fitting the hormone half to them would have been inventing a citation. |
| Solved for constants instead of hand-tuning | You asked me not to tune numbers to force a result. Solving them from stated targets makes the choice auditable and reproducible. |
| **Stacked panels** instead of one chart with two y-axes | You asked for final height and harm "on the same chart". Two y-axes can be slid around until the curves cross wherever you like, inventing a relationship. Stacked panels on a shared x-axis read the same way without that. Tell me if you specifically wanted dual axes. |
| Explored **β** even though the plan says keep it at 0 | α provably can't answer the research question. Leaving it there would have meant reporting "no harm possible" when the model has a mechanism that says otherwise. Default unchanged at 0. |
| Faster numerics for Stage 4 (dt 0.002, 25-day spin-up) | 3× quicker, agrees with the careful settings to 0.001%. There's a test guarding this. |
| Kept `CLINICAL_REFERENCE_DOSE` as a chart landmark | So the sweep can show where the commonly quoted figure falls (≈2.9×) without implying it's recommended. |

---

## ⚠️ The things that genuinely bother me

**1. The dose needed merely to normalise IGF-1 is about a third of the commonly
quoted clinical figure.** Two readings, and the model can't tell them apart
from the inside: either `EC50_GH_NG_PER_ML` is too low, or real therapy
deliberately aims above normal for catch-up growth. Probably both. Stage 5
could not settle this, because growth charts don't contain dose information.

**2. The half of the model that decides the answer is the half with no data in
it.** Stage 5 fitted the growth curve beautifully, which is satisfying and
slightly misleading: the growth curve was never the uncertain part. Every
constant from GH dose through to IGF-1 is still a number I made up, and the
dose answer is only as good as `EC50`.

**3. The starting height deficit is never recovered.** Growth speed doesn't
depend on how tall he already is, so a boy starting 7 cm shorter finishes 7 cm
shorter. Real catch-up growth is faster than normal for a while. Most
consequential limitation in the project; listed first in the README.

---

## 🚀 Where to pick it up

1. **Answer the question at the top** (harm threshold). One line either way.
2. **Look at `figures/stage3_dose_sweep.png` and `figures/stage3_beta.png`** —
   that's the research question answered, and β is the figure worth showing
   someone.
3. **The highest-value next step is a real IGF-1-versus-GH-dose relationship**,
   because that's the one number that would settle both `EC50` and the dose
   discrepancy. It's a literature search, not a coding problem.
4. **Swap in any real numbers you find.** `grep ASSUMED params.py` lists
   everything still made up. Change one, re-run `python3 calibrate.py`, copy
   the values back, re-run `python3 test_model.py`.

### If you want to show this to someone

`README.md` reads top-to-bottom as a write-up: question, short answer, model,
honesty about parameters, results, limitations. The two figures for a slide are
`stage3_dose_sweep.png` (saturation plus harm) and `stage3_beta.png` (the only
chart where extra hormone actively costs height). `stage5_fit.png` is the one
that shows the model touching real data.

---

*Last full run: 27/27 tests pass, all five stages pass their own checks.*
