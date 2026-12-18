# Overnight notes — morning report

Written for you to read first thing. Everything below happened after you
went to bed.

---

## ❓ QUESTION FOR YOU — the one thing I need you to decide

**On the adjustment card you selected all four options, but two of them
conflict, and I had to pick one. I picked "recalibrate the base dose" and
deliberately did NOT raise the harm threshold. Was that right?**

Here's why I chose that way, so you can overrule me quickly if you disagree:

- The two were framed as alternatives ("raise the harm threshold **instead**").
  Doing both would have double-counted the same problem.
- Recalibrating the dose fixed the mismatch **on its own**. The old 1× scored
  harm 0.30; the new 1× scores **0.00**, and 4× scores 0.57. So 300 ng/mL now
  discriminates usefully between doses, which is all we needed from it.
- Raising the threshold as well would have pushed real harm out of view. The
  threshold should be set by what counts as "above normal range", not reverse-
  engineered to make a chosen dose look safe.

**If you want the threshold raised anyway, say so and it's a one-line change in
`params.py` (`I_UPPER_NORMAL_NG_PER_ML`).** I'd suggest instead running a
sensitivity check at 250 / 300 / 400 and reporting all three — that shows how
much the conclusion depends on the threshold without me picking a flattering
number. Say the word and I'll add it.

Everything else I decided myself and documented below.

---

## ✅ What's finished

**All four stages are built, tested, committed and pushed to `main`.** Nothing
is sitting on a branch, because nothing ended up broken — see "what broke".

| Stage | State |
|---|---|
| 1 — GH dosing + IGF-1 loop | ✅ done, recalibrated for the real child |
| 2 — growth speed + growth plates | ✅ done |
| 3 — dose sweep + harm metric | ✅ done |
| 4 — variable weight, dose follows weight | ✅ done |
| 5 — fit to real data | ⏸ **not started — needs your go-ahead** (the plan says ask first) |

Run the whole thing with `python3 run_all.py` (~3 minutes). Tests alone:
`python3 test_model.py` (~45 seconds, 27 checks, all passing).

### New since you left

- **The child is now the real one**: boy, 11, 132.08 cm, 28.576 kg. Male
  puberty timings (spurt at 14, plates close at 17.5, previously 13 and 16,
  which matched neither sex).
- **`calibrate.py`** — six constants are now *solved for* rather than guessed
  by me. Re-runnable, so the numbers are reproducible.
- **The dose now follows his weight as he grows**, as you asked: 28.6 → 54.5 kg
  means 0.299 → 0.571 mg/day, a 1.91× rise over treatment.
- **`test_model.py`** — 27 checks in one runnable file.
- **`run_all.py`** — tests first, then every stage; stops if tests fail.
- **README rewritten** as one coherent document.

### The headline finding

In this model, **the fuel-tank hypothesis provably cannot make extra hormone
harmful** — not "didn't in our runs", *cannot*. When the tank closes the plates:

```
c0·T + α·gain = B0     ⟹     gain = (B0 − c0·T)/α
```

Time only ever costs you. A bigger dose grows him faster, so the tank empties
sooner, so less of it leaked away on the steady drain — and he ends up
**taller**. Verified to six decimals at every dose, and scanned α from 0 to
0.08 to confirm.

The β dial *can* produce a downturn, because its penalty is paid in IGF-1,
which keeps rising after growth speed has saturated. At β = 0.25 the best dose
is 3.5× and pushing to 10× costs 0.81 cm. **β is still 0 by default** — I
explored it, I didn't switch it on.

---

## 🔧 What broke, and what I fixed

Nothing stayed broken, but these went wrong on the way:

1. **The grid in Stage 4 came out completely flat** — every cell read exactly
   `3.00x`. Not a real result: my dose grid had 0.5× steps and the 95%
   threshold landed in the same bin every time. Fixed by interpolating between
   grid points instead of snapping to one. The grid now resolves the real
   variation, 2.89×–2.97×.
2. **Stage 2's table header hard-coded `alpha=0.010 / 0.020`** after
   calibration changed the actual values to 0.00677 / 0.01354 — so the printed
   labels were lying about which numbers produced the columns. Now derived from
   the constants.
3. **A duplicated section header** appeared in `params.py` when I inserted the
   Stage 4 block. Removed.
4. **Label collisions** in three figures (Stage 1 top panel, Stage 2 height
   panel, Stage 4 comparison panel) where curves converge and end-labels pile
   up. Switched to legends or nudged the labels apart.
5. **Leftover dead code** in Stage 4's sanity checks (a `simulate_growth_dynamic`
   call whose result was immediately overwritten) and a pointless `twiny()`
   axis. Removed both.

---

## 🧭 Decisions I made on my own, and why

| Decision | Why |
|---|---|
| Redefined 1× as the **replacement dose** (0.01048 mg/kg/day) | The old 0.03 drove IGF-1 to 277 against a benchmark of 203, which is why even 1× looked harmful and treated kids finished *taller* than the benchmark. Both were symptoms of a wrong reference point. |
| Did **not** raise the harm threshold | See the question at the top. |
| Solved for constants in `calibrate.py` instead of hand-tuning | You asked me not to tune numbers to force a result. Solving them from stated targets makes the choice auditable and reproducible. |
| **Stacked panels** instead of one chart with two y-axes | You asked for final height and harm "on the same chart". Two y-axes can be slid around until the curves cross wherever you like, inventing a relationship. Stacked panels on a shared x-axis read the same way without that. Tell me if you specifically wanted dual axes. |
| Explored **β** even though the plan says keep it at 0 | α provably can't answer the research question. Leaving it there would have meant reporting "no harm possible" when the model has a mechanism that says otherwise. Default unchanged at 0. |
| Weight equation **W = W0·(H/H0)³** | Geometric similarity. Constant BMI (exponent 2) is wrong because BMI rises through childhood. Exponent 3 takes him from BMI 16.4 to 20.3, which is believable. Full reasoning in `growth.weight_from_height`. |
| Faster numerics for Stage 4 (dt 0.002, 25-day spin-up) | 3× quicker, agrees with the careful settings to 0.001%. There's a test guarding this. |
| Kept `CLINICAL_REFERENCE_DOSE` as a chart landmark | So the sweep can show where the commonly quoted figure falls (2.86×) without implying it's recommended. |

---

## ⚠️ The one thing that genuinely bothers me

**The dose needed merely to normalise IGF-1 is about a third of the commonly
quoted clinical figure.** Two possible readings, and the model can't tell them
apart from the inside:

1. `EC50_GH_NG_PER_ML` is too low — the model is too sensitive to GH.
2. Real GH therapy deliberately aims *above* a typical child's IGF-1, because
   the goal is catch-up growth, not mere normality.

I suspect **both** are partly true. This is the single highest-value thing a
real source would settle, and it's why Stage 5 is worth doing.

Related and probably the same root cause: **in this model the starting height
deficit is never recovered.** Growth speed doesn't depend on how tall he
already is, so a boy starting 7 cm shorter finishes 7 cm shorter. Real catch-up
growth is faster than normal for a while. This is the most consequential
limitation in the project and it's listed first in the README.

---

## 🚀 Where to start in the morning

In the order I'd suggest:

1. **Answer the question at the top** (harm threshold). One line either way.
2. **Skim `figures/stage3_dose_sweep.png` and `figures/stage3_beta.png`** —
   that's the research question answered, and the β figure is the one worth
   showing someone.
3. **Decide on Stage 5.** Your plan says ask first, so I stopped. If you want
   it, the most valuable target is a real IGF-1-versus-GH-dose relationship,
   because that's what would settle `EC50` and the discrepancy above. Fitting
   the growth curve would be second.
4. **Swap in any real numbers you have.** Every constant is tagged, so
   `grep ASSUMED params.py` lists everything still made up. Change one, re-run
   `python3 calibrate.py`, copy the values back, re-run `python3 test_model.py`.

### If you want to show this to someone

`README.md` reads top-to-bottom as a write-up now: question, short answer,
model, honesty about parameters, results, limitations. The two figures worth
putting on a slide are `stage3_dose_sweep.png` (the saturation + harm story)
and `stage3_beta.png` (the only chart where extra hormone actively costs
height).

---

*Last full run: all 27 tests pass, all four stages pass their own checks, total
runtime 170 seconds. Commits are on `main`.*
