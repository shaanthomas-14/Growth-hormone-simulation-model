# Working notes — where the project stands

All seven stages are built and tested, including the Streamlit app and the
sweet spot. This file is the running record of what I decided on my own and
why, so you can overrule any of it quickly.

---

## ⚠️ The one thing I need to flag

**Rule (b) of the sweet spot needs an age- and sex-specific IGF-1 upper-normal
range, and this project has no such table.** The CDC charts hold heights and
weights, not hormone levels, and I would not invent a citation.

So `sweetspot.py` uses an explicitly `ASSUMED` curve: the right *shape* (a
broad pubertal hump on a flat base, peaking a little after each sex's fitted
pubertal peak), scaled so it equals this project's own 300 ng/mL threshold at
the reference child's age and sex. The module docstring, the app caption and
`stage6_run.py` all say outright that it is invented.

The consequence worth knowing: **real published limits are higher than this
curve, so rule (b) fires earlier here than it would against real data.** If you
have a real reference table, dropping it in is a small change — one function in
`sweetspot.py` — and I'd rather do that than keep the invented one.

Also worth knowing: the model's peak IGF-1 is about 375–396 ng/mL at any dose,
so any assumed limit above that can never be crossed. That is the same "the
metric measures nothing up there" problem the sensitivity check found.

---

## ℹ️ Stage 7 was already built

You listed Stage 7 (fit to real growth reference data) as optional, to ask you
about first. It was already done — it was the old Stage 5, built before the
change of goal, and it is now `stage7_fit.py`. Nothing is waiting on you there;
I'm flagging it so the stage list isn't confusing.

---

## ✅ The earlier open question is answered

**You asked for the sensitivity check instead of raising the harm threshold.**
Done — `sensitivity.py` re-runs the harm metric at 250 / 300 / 400 ng/mL. So
the threshold stays at 300, but nothing now rests on that choice unexamined.

What it found:

- **The threshold cannot touch the height side of the answer.** It appears
  nowhere in the model except the scorecard, so final height, "benefit stops at
  3×" and the α result are bit-for-bit identical at every threshold. There's a
  test enforcing that, so it can't quietly stop being true.
- **The replacement dose is free at all three thresholds**, so "1× costs
  nothing" isn't an artefact of picking 300.
- **But where harm begins moves by a factor of 2.1** — 1.12× at 250 against
  2.38× at 300. Every sentence of the form "harm starts at N×" now carries its
  threshold in the README.
- **The best find: the model's maximum IGF-1 is 391 ng/mL**, at any dose up to
  10× and any moment of the day. So a 400 threshold can never be crossed — the
  metric isn't conservative there, it's identically zero and measures nothing.
  That's a hard ceiling on how high the threshold can go before it stops being
  a metric, and it's set by the hormone half (`EC50`), not by the threshold.

This was the right call over just raising the threshold: raising it to 400
would have silently produced "no harm at any dose", which reads like a finding
and is actually a broken instrument.

**Net: the height side of this project is solid, the harm side is soft.** Same
culprit as everything else — the hormone half, where every constant is still
assumed.

No open questions for you right now.

---

## ✅ What's finished

| Stage | State |
|---|---|
| 1 — GH dosing + IGF-1 loop | ✅ done |
| 2 — growth speed + growth plates | ✅ done |
| 3 — dose sweep + harm metric | ✅ done |
| 4 — variable weight, dose follows weight | ✅ done |
| 5 — the Streamlit app with the dose slider | ✅ done |
| 6 — the model sweet spot | ✅ done |
| 7 — fit to real data (optional) | ✅ done |

`python3 run_all.py` runs the lot in about 5½ minutes: 58 tests, then every
stage, each printing its own sanity checks. Everything passes.

### Stage 5, the app

Inputs are age, sex, weight, height, GHD severity and pubertal stage, plus
optional parents' heights. The dose slider is in mg/kg/day, the untreated curve
sits faintly behind every chart, and the disclaimer banner is on every screen.

The speed requirement drove the design. The dose is deliberately **not** part
of the cache key: `simulation.run_sweep` runs all 81 doses the slider can
select in one go and caches that against the child, so moving the slider runs
no simulation at all. **Measured 105 ms per slider step in a real browser**,
against the 1-second budget; changing an input costs one 0.65 s sweep.

Getting to 0.65 s took one idea: profiling showed the time was Python
interpreter overhead, not arithmetic, so both halves were rewritten to
integrate **all 81 doses at once** as arrays. 14× faster on both halves, and
the batch solvers are pinned to the plain ones by tests (final height agrees to
5.12e-12 cm).

I also drove the running app in a headless browser rather than assuming it
rendered, which is the only reason I caught that it crashed on launch — an
invalid icon name in the disclaimer banner — and two display bugs.

### Stage 6, the sweet spot

The dose where either a further 10% adds less than 0.25 cm of final height, or
IGF-1 leaves the (assumed) normal range — whichever comes first, with the
triggering rule reported everywhere. Both rules genuinely decide: across ages
7–16 and both sexes, height decides 13 cases and IGF-1 7, with IGF-1 binding
for the younger children.

Nothing calls it a recommendation, and there's a mechanical test that greps
every `.py` and `.md` file to keep it that way. **That test found 6 real
pre-existing violations** of your rule — three in `stage4_run.py`, two in the
README and one in `growth.py` — all reworded.

See the flag at the top of this file for the honesty problem in rule (b).

### Stage 7, the fit to real data

I fitted the **growth half** of the model to the CDC 2000 growth charts,
**both sexes**, ages 6–19. The data is vendored in `data/` with its provenance
in `data/SOURCE.md`. Seven constants moved from ASSUMED to FROM SOURCE.

How my guesses held up:

| What | I assumed | Data says |
|---|---|---|
| Height at 11 | 143.5 cm | 143.31 cm |
| Adult height | 176.0 cm | 176.85 cm |
| Age of peak speed | 13.5 | 13.38 |
| Weight–height exponent | 3.0 | 2.8426 |
| Peak growth speed | 9.5 cm/yr | 7.91 cm/yr |

The last row is the only big gap and **it is not an error**: CDC medians are
cross-sectional, so they average boys whose spurts happen at different ages,
which flattens the peak. An individual really does hit 9–10 cm/yr. Two
different quantities. Written up in `data/SOURCE.md` so nobody reads it as a
model failure later.

The exponent is the nicest result: I picked 3.0 from geometric similarity
(weight is volume-like, height is a length) and the data says 2.8426 for boys
and 2.9457 for girls. The reasoning was right to within a few percent.

**The window was widened from 11–19 to 6–19** once age became an input — a fit
starting at 11 is useless for a 7-year-old. That costs accuracy, honestly: RMS
rises from 0.014 to 0.058 cm/yr. Still under 1% of real speeds.

**The best sign the fit found something real:** nothing told it girls enter
puberty earlier, and the peak age was free to land anywhere from 7 to 19 for
both sexes. It came out 1.75 years earlier for girls, about the real
difference.

**Refitting changed the numbers and not the conclusion.** The α tipping point
moved 0.00677 → 0.00379, final heights shifted a few millimetres, and the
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
   the CDC fit made seven of them. That was the project's central honesty claim
   going stale — fixed, and every constant now carries its tag on its own line
   so the counts in the README are greppable.
6. **Label collisions** in several figures where curves converge and end-labels
   pile up. Switched to legends or nudged them apart.
7. **`www.cdc.gov` was blocked** by the sandbox network policy. Requested it on
   the environment allowlist, you approved, download worked.
8. **The girls' fit came back with a constant pinned exactly on its bound** —
   the bound was choosing the value, not the data. Widened the bounds and added
   a check that fails if any fitted constant is pinned. Girls' RMS improved
   0.0682 → 0.0518.
9. **The app crashed on first launch** (`icon="warning"` isn't a valid
   Streamlit icon) and two tiles showed truncated text. Caught only by driving
   the real app in a headless browser.
10. **A frozen-weight check in `stage4_run.py` monkeypatched a module constant**
   the code no longer reads, after the Subject refactor. It now passes the
   exponent as a real argument — a genuine improvement over the old check.

---

## 🧭 Decisions I made on my own, and why

| Decision | Why |
|---|---|
| Redefined 1× as the **replacement dose** (0.01048 mg/kg/day) | The old 0.03 drove IGF-1 to 277 against a benchmark of 203, which is why even 1× looked harmful and treated kids finished *taller* than the benchmark. Both symptoms of a wrong reference point. |
| Did **not** raise the harm threshold | Recalibrating the dose fixed the mismatch on its own; raising the threshold too would have double-counted it and hidden real harm. You then asked for the sensitivity check instead, which is now in `sensitivity.py`. |
| Split the fitting between two scripts | `stage7_fit.py` fits what real data can pin down; `calibrate.py` solves what's only meaningful inside the model. Mixing them would have let a model-internal choice masquerade as data. |
| Fitted only the **growth** half | Growth charts say nothing about how much IGF-1 a GH dose produces. Fitting the hormone half to them would have been inventing a citation. |
| Solved for constants instead of hand-tuning | You asked me not to tune numbers to force a result. Solving them from stated targets makes the choice auditable and reproducible. |
| **Stacked panels** instead of one chart with two y-axes | You asked for final height and harm "on the same chart". Two y-axes can be slid around until the curves cross wherever you like, inventing a relationship. Stacked panels on a shared x-axis read the same way without that. Tell me if you specifically wanted dual axes. |
| Explored **β** even though the plan says keep it at 0 | α provably can't answer the research question. Leaving it there would have meant reporting "no harm possible" when the model has a mechanism that says otherwise. Default unchanged at 0. |
| Built an **invented** IGF-1 normal range for sweet-spot rule (b) | The alternative was dropping rule (b) or faking a citation. An explicitly-labelled assumption that says which way it errs is more useful than either. See the flag at the top. |
| Cached the sweep over **all** doses, not the selected one | Makes a slider move cost no simulation at all. It also means grid resolution is nearly free. |
| Kept the batch solvers **separate** from the plain ones | The plain ones stay the readable reference; tests pin the fast ones to them. Replacing them would have left nothing to check against. |
| Faster numerics for Stage 4 (dt 0.002, 25-day spin-up) | 3× quicker, agrees with the careful settings to 0.001%. There's a test guarding this. |
| Kept `CLINICAL_REFERENCE_DOSE` as a chart landmark | So the sweep can show where the commonly quoted figure falls (≈2.9×) without implying it's recommended. |

---

## ⚠️ The things that genuinely bother me

**1. The dose needed merely to normalise IGF-1 is about a third of the commonly
quoted clinical figure.** Two readings, and the model can't tell them apart
from the inside: either `EC50_GH_NG_PER_ML` is too low, or real therapy
deliberately aims above normal for catch-up growth. Probably both. Stage 7
could not settle this, because growth charts don't contain dose information.

**2. The half of the model that decides the answer is the half with no data in
it.** Stage 7 fitted the growth curve beautifully, which is satisfying and
slightly misleading: the growth curve was never the uncertain part. Every
constant from GH dose through to IGF-1 is still a number I made up, and the
dose answer is only as good as `EC50`.

**3. The starting height deficit is never recovered.** Growth speed doesn't
depend on how tall he already is, so a boy starting 7 cm shorter finishes 7 cm
shorter. Real catch-up growth is faster than normal for a while. Most
consequential limitation in the project; listed first in the README.

---

## 🚀 Where to pick it up

1. **Run the app** — `pip3 install -r requirements.txt`, then
   `streamlit run app.py`. That's the deliverable; everything else feeds it.
2. **Look at `figures/stage3_dose_sweep.png` and `figures/stage3_beta.png`** —
   that's the research question answered, and β is the figure worth showing
   someone.
3. **The highest-value next step is a real IGF-1-versus-GH-dose relationship**,
   because that's the one number that would settle both `EC50` and the dose
   discrepancy. It's a literature search, not a coding problem.
4. **Swap in any real numbers you find.** A real IGF-1 reference table would
   also fix rule (b) — see the flag at the top. `grep ASSUMED params.py` lists
   everything still made up. Change one, re-run `python3 calibrate.py`, copy
   the values back, re-run `python3 test_model.py`.

### If you want to show this to someone

`README.md` reads top-to-bottom as a write-up: question, short answer, model,
honesty about parameters, results, limitations. The two figures for a slide are
`stage3_dose_sweep.png` (saturation plus harm) and `stage3_beta.png` (the only
chart where extra hormone actively costs height). `stage7_fit.png` is the one
that shows the model touching real data, and `sensitivity.png` is the one that
shows the project checking its own assumptions.

---

*Last full run: 58/58 tests pass, all seven stages plus the sensitivity check
pass their own checks, in 331 s.*
