"""
pk_igf.py
=========

Stage 1 of the model: GH dosing (pharmacokinetics) plus the GH -> IGF-1
feedback loop. No growth and no growth plates yet - those arrive in Stage 2.

THE STATE
---------
At any instant the model tracks three numbers, which together are called
the "state vector" y:

    y[0] = D   GH sitting in the injection depot under the skin   (ug)
    y[1] = A   GH amount circulating in the blood                 (ug)
    y[2] = I   IGF-1 concentration in the blood               (ng/mL)

THE EQUATIONS
-------------
    dD/dt = -ka * D
    dA/dt =  ka * D  -  ke * A  +  S_endo(I)
    dI/dt =  kin * G/(G + EC50)  -  kout * I

    where   G        = A / Vd                     (blood GH, ng/mL)
            S_endo(I)= S0 / (1 + I / I_fb)        (the body's own GH)
            Vd       = vd_per_kg * weight

Plus one thing that is NOT an equation: once per day, a dose is injected.
That is a sudden jump in D, not a smooth flow, so it is handled separately
from the differential equations (see `simulate` below).
"""

import numpy as np

import params as P


# ---------------------------------------------------------------------
# The right-hand side of the ODE system
# ---------------------------------------------------------------------

def derivatives(y, vd_litres, s0_ug_per_day):
    """
    Given the current state, return how fast each state variable is changing.

    This is the "f" in dy/dt = f(y). It is the heart of the model: everything
    else in this file is just machinery for stepping it forward in time.

    Parameters
    ----------
    y : array of 3 floats
        Current state [D, A, I].
    vd_litres : float
        Volume of distribution for this child (litres).
    s0_ug_per_day : float
        This child's maximum endogenous GH output, before feedback.

    Returns
    -------
    array of 3 floats
        [dD/dt, dA/dt, dI/dt], all per day.
    """
    D, A, I = y

    # Blood GH concentration. A is an AMOUNT (ug); dividing by the volume
    # it is spread through gives a CONCENTRATION (ug/L = ng/mL).
    G = A / vd_litres

    # The body's own GH release, turned down by IGF-1 feedback.
    # When I is 0 this is just S0. When I equals I_fb it is S0/2.
    s_endo = s0_ug_per_day / (1.0 + I / P.I_FEEDBACK_NG_PER_ML)

    # GH leaves the depot and enters the blood.
    dD = -P.KA_PER_DAY * D

    # Blood GH: in from the depot, in from the body's own glands,
    # out by elimination.
    dA = P.KA_PER_DAY * D - P.KE_PER_DAY * A + s_endo

    # IGF-1: produced at a rate that saturates with GH, cleared at a rate
    # proportional to how much is there.
    #
    # The G/(G + EC50) factor is a saturating ("Michaelis-Menten") curve.
    # It runs from 0 (no GH) up towards 1 (lots of GH) and is exactly 0.5
    # when G == EC50. This is what makes extra hormone stop helping.
    dI = P.KIN_NG_PER_ML_PER_DAY * G / (G + P.EC50_GH_NG_PER_ML) \
         - P.KOUT_PER_DAY * I

    return np.array([dD, dA, dI])


# ---------------------------------------------------------------------
# The integrator
# ---------------------------------------------------------------------

def rk4_step(y, dt, vd_litres, s0_ug_per_day):
    """
    Advance the state by one small time step `dt` using 4th-order
    Runge-Kutta (RK4).

    WHY NOT JUST y_new = y + dt * dy/dt?
    That simplest method (Euler's) uses the slope at the START of the step
    and pretends it holds for the whole step. On a curve, that overshoots.
    RK4 instead samples the slope four times across the step and takes a
    weighted average, which is far more accurate for the same step size.

      k1 = slope at the start
      k2 = slope at the midpoint, estimated using k1 to get there
      k3 = slope at the midpoint again, estimated using the better k2
      k4 = slope at the end, estimated using k3

      new y = y + dt * (k1 + 2*k2 + 2*k3 + k4) / 6

    The midpoints get double weight because they describe the middle of the
    step, where most of the change happens.
    """
    k1 = derivatives(y,                 vd_litres, s0_ug_per_day)
    k2 = derivatives(y + 0.5 * dt * k1, vd_litres, s0_ug_per_day)
    k3 = derivatives(y + 0.5 * dt * k2, vd_litres, s0_ug_per_day)
    k4 = derivatives(y + dt * k3,       vd_litres, s0_ug_per_day)

    return y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def simulate(dose_mg_per_kg_per_day,
             weight_kg=P.W0_KG,
             s0_ug_per_day=P.S0_TYPICAL_UG_PER_DAY,
             n_days=30.0,
             dt=P.DT_DAYS,
             y_init=None):
    """
    Run the Stage 1 model forward in time.

    Parameters
    ----------
    dose_mg_per_kg_per_day : float
        Weight-based dose. 0.0 means no treatment.
    weight_kg : float
        Body weight. Sets both the total dose and the volume Vd.
    s0_ug_per_day : float
        Endogenous GH capacity (use P.S0_DEFICIENT_... or P.S0_TYPICAL_...).
    n_days : float
        How long to simulate.
    dt : float
        Time step.
    y_init : array of 3 floats, optional
        Starting state. Defaults to [0, 0, 0] - empty depot, no GH in
        blood, no IGF-1 - so you can watch the system fill up from scratch.

    Returns
    -------
    dict with keys 't', 'D', 'A', 'I', 'G' (all numpy arrays of equal length)
    """
    # --- the two things body weight controls -------------------------
    vd_litres = P.VD_PER_KG_L * weight_kg
    dose_ug_per_day = dose_mg_per_kg_per_day * weight_kg * 1000.0
    #                 mg/kg/day            * kg      * (ug per mg)

    n_steps = int(round(n_days / dt))

    # Pre-allocate the output arrays. Growing a list and converting at the
    # end also works, but pre-allocating is faster and makes the expected
    # size explicit.
    t = np.empty(n_steps + 1)
    Y = np.empty((n_steps + 1, 3))

    y = np.zeros(3) if y_init is None else np.array(y_init, dtype=float)

    t[0] = 0.0
    Y[0] = y

    # Dose pulses land at the start of day 0, 1, 2, ... We detect the
    # moment of crossing an integer day rather than scheduling by index,
    # so the logic survives a change of dt.
    next_dose_day = 0

    for i in range(n_steps):
        time_now = i * dt

        # --- the daily injection -------------------------------------
        # A dose is an instantaneous jump in D, so it is applied by hand,
        # outside the RK4 step. (Feeding a spike into a differential
        # equation would require an infinitely tall, infinitely thin
        # function; adding to the state is the same thing, done cleanly.)
        if dose_ug_per_day > 0 and time_now >= next_dose_day - 1e-9:
            y = y.copy()
            y[0] += dose_ug_per_day
            next_dose_day += 1

        y = rk4_step(y, dt, vd_litres, s0_ug_per_day)

        t[i + 1] = time_now + dt
        Y[i + 1] = y

    return {
        "t": t,
        "D": Y[:, 0],
        "A": Y[:, 1],
        "I": Y[:, 2],
        "G": Y[:, 1] / vd_litres,
        "vd_litres": vd_litres,
        "dose_ug_per_day": dose_ug_per_day,
    }


# ---------------------------------------------------------------------
# Helper: the harm metric
# ---------------------------------------------------------------------

def fraction_time_above(I, threshold=P.I_UPPER_NORMAL_NG_PER_ML):
    """
    Fraction of the simulated time that IGF-1 spent above `threshold`.

    Because every time step is the same length, this is just the fraction
    of samples above the line - no weighting needed.
    """
    return float(np.mean(I > threshold))
