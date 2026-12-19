"""
simulation.py
=============

The model work behind the app, with no Streamlit in it.

WHY IT IS SEPARATE FROM app.py
------------------------------
Everything here can be imported and tested from a plain Python script.
If the sweep lived inside app.py it could only be exercised by running
a web server, which is a poor way to test a differential equation. So
app.py is a thin layer that collects inputs, calls this, and draws; all
the arithmetic lives here and is covered by test_model.py.
"""

import numpy as np

import params as P
import pk_igf as M
import growth as G
import subject as S


# The dose axis the app works on, in mg per kg per day.
#
# The top of the range is about 8x the replacement dose this project
# calibrated (0.0105 mg/kg/day) and roughly 2.7x the commonly quoted
# clinical figure. It is deliberately far past anything sensible: the
# whole question is where extra hormone stops helping, and you cannot
# see that if the axis stops first.
DOSE_MIN = 0.0
DOSE_MAX = 0.08
DOSE_STEP = 0.001
N_DOSES = int(round((DOSE_MAX - DOSE_MIN) / DOSE_STEP)) + 1


def dose_grid():
    return np.linspace(DOSE_MIN, DOSE_MAX, N_DOSES)


def run_sweep(subj, alpha=None, beta=None):
    """
    Run the model at every dose on the grid, for one subject.

    This is the expensive call - about 0.7 seconds - and it is what the
    app caches. Once it has run, moving the dose slider costs nothing
    but a redraw, because every dose on the slider is already in here.

    Returns a dict of arrays indexed by dose, plus the untreated case
    pulled out separately for drawing behind the treated curves.
    """
    if alpha is None:
        alpha = P.ALPHA_PER_CM
    if beta is None:
        beta = P.BETA_PUBERTY_ACCEL

    doses = dose_grid()

    fast = M.daily_steady_cycle_batch(doses, subj.weight_kg,
                                      subj.s0_ug_per_day)
    f_effs = np.array([G.effective_f(row) for row in fast["I_cycles"]])

    slow = G.simulate_growth_batch(f_effs, fast["I_mean"],
                                   alpha=alpha, beta=beta, subj=subj)

    # A day of simulated time, in hours, for the IGF-1 panel.
    n_samples = fast["I_cycles"].shape[1]
    hours = np.linspace(0.0, 24.0, n_samples, endpoint=False)

    return {
        "doses": doses,
        "hours": hours,
        "I_cycles": fast["I_cycles"],
        "I_mean": fast["I_mean"],
        "harm": fast["harm"],
        "f_eff": f_effs,
        "age": slow["age"],
        "heights": slow["heights"],
        "valid": slow["valid"],
        "final_height": slow["final_height"],
        "closure_age": slow["closure_age"],
        "closure_reason": slow["closure_reason"],
        "untreated_index": 0,
    }


def nearest_dose_index(sweep, dose):
    """Which row of the sweep corresponds to this dose."""
    return int(np.argmin(np.abs(sweep["doses"] - dose)))


def curve_for(sweep, index):
    """
    The height-vs-age trace for one dose, truncated at plate closure.

    Returns (ages, heights). The stored arrays run past closure because
    the batch solver integrates every dose over the same window; the
    'valid' mask says where each one actually stopped.
    """
    mask = sweep["valid"][index]
    return sweep["age"][mask], sweep["heights"][index][mask]


def daily_mg(subj, dose_mg_per_kg_per_day):
    """The actual milligrams injected per day, at the starting weight."""
    return dose_mg_per_kg_per_day * subj.weight_kg


def summarise(sweep, index, subj):
    """Everything the app prints as numbers, for one dose."""
    untreated = sweep["untreated_index"]
    return {
        "dose": float(sweep["doses"][index]),
        "mg_per_day": daily_mg(subj, float(sweep["doses"][index])),
        "igf1": float(sweep["I_mean"][index]),
        "harm": float(sweep["harm"][index]),
        "final_height": float(sweep["final_height"][index]),
        "closure_age": float(sweep["closure_age"][index]),
        "closure_reason": sweep["closure_reason"][index],
        "untreated_final_height": float(sweep["final_height"][untreated]),
        "gain_vs_untreated": float(sweep["final_height"][index]
                                   - sweep["final_height"][untreated]),
    }
