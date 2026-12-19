# Where this data came from

This is the **only real, sourced data in the project.** Everything else in
`params.py` is an invented placeholder or a value solved for to make the model
self-consistent. Parameters fitted to the files here are the only ones tagged
`FROM SOURCE`.

## The files

| File | What it is |
|---|---|
| `cdc_statage_male.csv` | CDC stature-for-age percentile data, boys, 2–20 years |
| `cdc_wtage_male.csv` | CDC weight-for-age percentile data, boys, 2–20 years |
| `cdc_statage_female.csv` | CDC stature-for-age percentile data, girls, 2–20 years |
| `cdc_wtage_female.csv` | CDC weight-for-age percentile data, girls, 2–20 years |

## Provenance

- **Source:** Centers for Disease Control and Prevention / National Center for
  Health Statistics, 2000 CDC Growth Charts for the United States.
- **Downloaded from:**
  - `https://www.cdc.gov/growthcharts/data/zscore/statage.csv`
  - `https://www.cdc.gov/growthcharts/data/zscore/wtage.csv`
- **Downloaded on:** 2026-12-19
- **Modification:** the only change is that each download was split by the
  `Sex` column into a boys' file and a girls' file. Nothing else was touched — no
  rounding, no interpolation, no re-derivation. The columns are exactly as
  CDC publishes them.
- **Rights:** published by a US federal government agency and, as a US
  government work, understood to be in the public domain. That is my
  understanding, not legal advice.

## What the columns mean

```
Sex      1 = male, 2 = female  (each file holds one value)
Agemos   age in MONTHS, in half-month steps from 24 to 240
L, M, S  the LMS parameters that define the whole distribution at that age
P3 … P97 the percentile values themselves, in cm (stature) or kg (weight)
```

The column this project uses is **`M`**, which is the **median** (the 50th
percentile) at each age. `L` and `S` describe the skew and spread of the
distribution around it and are not used here.

## The one thing to understand before trusting a fit to this

These are **cross-sectional** percentile curves: at each age, the median of a
population measured at that age. They are **not** the growth curve of any
individual child.

This matters for the pubertal growth spurt. Different boys have their spurt at
different ages. Averaging across boys who are at different points in their own
spurt smears the peak out, so the **median curve's peak velocity
(about 7.9 cm/year) is lower and broader than a real individual's
(commonly quoted around 9–10 cm/year).**

So a model fitted to this data is a faithful model of **the median boy's
curve**, not of any particular boy's. The fitted peak velocity being lower
than the value I originally assumed is not a correction of an error — the two
numbers measure different things. `stage7_fit.py` says this where it reports
the fit, and the README repeats it.
