"""
growth.py
=========

Stage 2: how IGF-1 turns into height, and when the growth plates shut.

This is the SLOW half of the model. The fast half (GH and IGF-1) lives in
pk_igf.py and has already settled into a repeating daily cycle by the time
anything here runs - see `pk_igf.daily_steady_cycle` for why they are
separated.

THE SLOW STATE
--------------
    y[0] = H     height                                        (cm)
    y[1] = B     fuel left in the growth-plate tank      (0 to B0, unitless)
    y[2] = Phi   the puberty clock                            (years)

THE SLOW EQUATIONS
------------------
    dH/dt   = speed  =  baseline_speed(age) * f_eff
    dB/dt   = -(c0 + alpha * speed)
    dPhi/dt = 1 + beta * (I_mean / I_fb)

Growth stops at the FIRST of:
    * B reaching 0            (the tank runs dry)
    * Phi reaching            (T_PUBERTY - AGE0)   (the timer fires)
    * the simulation ending   (a backstop; should not normally happen)

Final height is the height at that instant.
"""

import numpy as np

import params as P


# ---------------------------------------------------------------------
# The two curves that set growth speed
# ---------------------------------------------------------------------

def baseline_speed(age_years):
    """
    How fast this child COULD grow at this age, if IGF-1 were unlimited,
    in cm per year.

    Two pieces added together:

      1. A DECLINE. Children grow slower as they get older, and the
         slowdown is gradual. Modelled as a logistic (S-shaped) curve
         falling from V_MAX towards 0, halfway down at AGE_DECLINE_MID.

      2. A PUBERTY BUMP. A temporary speed-up around PUBERTY_PEAK_AGE,
         modelled as a bell curve (a Gaussian).

    Works on a single age or on a whole numpy array of ages.
    """
    decline = P.V_MAX_CM_PER_YEAR / (
        1.0 + np.exp((age_years - P.AGE_DECLINE_MID_YEARS)
                     / P.DECLINE_WIDTH_YEARS)
    )

    bump = P.PUBERTY_AMP_CM_PER_YEAR * np.exp(
        -0.5 * ((age_years - P.PUBERTY_PEAK_AGE_YEARS)
                / P.PUBERTY_WIDTH_YEARS) ** 2
    )

    return decline + bump


def f_igf(igf1_ng_per_ml):
    """
    The fraction of growth potential unlocked by this much IGF-1.

        f(I) = I^h / (I^h + I50^h)

    Runs from 0 (no IGF-1, no growth) up towards 1 (plenty of IGF-1,
    growing at full potential), passing through exactly 0.5 at I = I50.

    This saturating shape is the whole reason extra hormone eventually
    stops helping: once f is near 1, there is nothing left to unlock, and
    pushing IGF-1 higher buys almost no extra speed.
    """
    I = np.asarray(igf1_ng_per_ml, dtype=float)
    h = P.HILL_EXPONENT
    return I ** h / (I ** h + P.I50_GROWTH_NG_PER_ML ** h)


def effective_f(i_cycle):
    """
    Average f over one settled day of IGF-1.

    Note this averages f(I), NOT I. Because f is curved, those are
    different, and averaging I first would overstate growth.
    """
    return float(np.mean(f_igf(i_cycle)))


# ---------------------------------------------------------------------
# The slow integrator
# ---------------------------------------------------------------------

def _slow_derivatives(age, y, f_eff, alpha, beta, i_mean):
    """Right-hand side of the slow system. y = [H, B, Phi]."""
    speed = baseline_speed(age) * f_eff          # cm/year

    dH = speed
    dB = -(P.C0_PER_YEAR + alpha * speed)
    dPhi = 1.0 + beta * (i_mean / P.I_FEEDBACK_NG_PER_ML)

    return np.array([dH, dB, dPhi]), speed


def simulate_growth(i_cycle,
                    i_mean,
                    alpha=P.ALPHA_PER_CM,
                    beta=P.BETA_PUBERTY_ACCEL,
                    age0=P.AGE0_YEARS,
                    h0=P.H0_CM,
                    dt=P.DT_GROWTH_YEARS):
    """
    Grow the child forward from `age0` until the growth plates close.

    Parameters
    ----------
    i_cycle : array
        One settled day of IGF-1, from pk_igf.daily_steady_cycle.
    i_mean : float
        Mean IGF-1 over that day (used only by the beta puberty effect).
    alpha : float
        Tank drain per cm/year of growth speed. 0 switches the
        "fast growth burns the plate" hypothesis off.
    beta : float
        Puberty-acceleration dial. 0 switches it off.

    Returns
    -------
    dict with time series ('age', 'height', 'fuel', 'speed') truncated at
    closure, plus 'final_height', 'closure_age' and 'closure_reason'.
    """
    f_eff = effective_f(i_cycle)
    phi_target = P.T_PUBERTY_YEARS - age0

    max_steps = int(np.ceil((P.SIM_END_AGE_YEARS - age0) / dt)) + 1

    ages    = np.empty(max_steps + 1)
    heights = np.empty(max_steps + 1)
    fuels   = np.empty(max_steps + 1)
    speeds  = np.empty(max_steps + 1)

    y = np.array([h0, P.B0_FUEL, 0.0])
    age = age0

    ages[0], heights[0], fuels[0] = age, y[0], y[1]
    speeds[0] = baseline_speed(age) * f_eff

    closure_age = None
    closure_reason = "simulation ended"
    n = 0

    for i in range(max_steps):
        # --- RK4 on the slow system ----------------------------------
        k1, _ = _slow_derivatives(age,            y,                  f_eff, alpha, beta, i_mean)
        k2, _ = _slow_derivatives(age + 0.5 * dt, y + 0.5 * dt * k1,  f_eff, alpha, beta, i_mean)
        k3, _ = _slow_derivatives(age + 0.5 * dt, y + 0.5 * dt * k2,  f_eff, alpha, beta, i_mean)
        k4, _ = _slow_derivatives(age + dt,       y + dt * k3,        f_eff, alpha, beta, i_mean)

        y_next = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        age_next = age + dt

        # --- has anything closed the plates during this step? --------
        # Both tests are linear interpolations: we know the value at the
        # start and end of the step, so we can work out the fraction of
        # the step at which it crossed. Without this, final height would
        # jump in steps of one dt and the Stage 3 dose sweep would come
        # out jagged for purely numerical reasons.
        frac_tank = _crossing_fraction(y[1], y_next[1], 0.0)
        frac_timer = _crossing_fraction(y[2], y_next[2], phi_target)

        hit = None
        if frac_tank is not None and frac_timer is not None:
            hit, reason = ((frac_tank, "fuel tank empty")
                           if frac_tank <= frac_timer
                           else (frac_timer, "puberty timer"))
        elif frac_tank is not None:
            hit, reason = frac_tank, "fuel tank empty"
        elif frac_timer is not None:
            hit, reason = frac_timer, "puberty timer"

        if hit is not None:
            y_close = y + hit * (y_next - y)
            age = age + hit * dt
            n += 1
            ages[n], heights[n], fuels[n] = age, y_close[0], y_close[1]
            speeds[n] = baseline_speed(age) * f_eff
            closure_age = age
            closure_reason = reason
            break

        y, age = y_next, age_next
        n += 1
        ages[n], heights[n], fuels[n] = age, y[0], y[1]
        speeds[n] = baseline_speed(age) * f_eff

    if closure_age is None:
        closure_age = ages[n]

    return {
        "age": ages[:n + 1],
        "height": heights[:n + 1],
        "fuel": fuels[:n + 1],
        "speed": speeds[:n + 1],
        "f_eff": f_eff,
        "final_height": float(heights[n]),
        "closure_age": float(closure_age),
        "closure_reason": closure_reason,
    }


def _crossing_fraction(v_start, v_end, target):
    """
    If a quantity crosses `target` during a step, return where in the step
    it crossed, as a fraction from 0 to 1. Otherwise return None.

    Handles both directions: the fuel tank falls to 0, the puberty clock
    rises to its target.
    """
    if v_start > target >= v_end:          # falling through the target
        return (v_start - target) / (v_start - v_end)
    if v_start < target <= v_end:          # rising through the target
        return (target - v_start) / (v_end - v_start)
    return None
