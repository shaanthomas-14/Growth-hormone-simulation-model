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
import subject as S


# ---------------------------------------------------------------------
# The two curves that set growth speed
# ---------------------------------------------------------------------

def baseline_speed(age_years, curve=None):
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

    `curve` is a dict of the six constants, as Subject.curve supplies
    them for a given sex and pubertal stage. Omitted, it falls back to
    the male module-level constants, which is what Stages 1-4 and the
    tests expect.
    """
    if curve is None:
        v_max, mid, width = (P.V_MAX_CM_PER_YEAR, P.AGE_DECLINE_MID_YEARS,
                             P.DECLINE_WIDTH_YEARS)
        amp, peak, p_width = (P.PUBERTY_AMP_CM_PER_YEAR,
                              P.PUBERTY_PEAK_AGE_YEARS,
                              P.PUBERTY_WIDTH_YEARS)
    else:
        v_max, mid, width = (curve["v_max"], curve["decline_mid"],
                             curve["decline_width"])
        amp, peak, p_width = (curve["puberty_amp"], curve["puberty_peak"],
                              curve["puberty_width"])

    decline = v_max / (1.0 + np.exp((age_years - mid) / width))
    bump = amp * np.exp(-0.5 * ((age_years - peak) / p_width) ** 2)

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

def _slow_derivatives(age, y, f_eff, alpha, beta, i_mean, curve=None):
    """Right-hand side of the slow system. y = [H, B, Phi]."""
    speed = baseline_speed(age, curve) * f_eff   # cm/year

    dH = speed
    dB = -(P.C0_PER_YEAR + alpha * speed)
    dPhi = 1.0 + beta * (i_mean / P.I_FEEDBACK_NG_PER_ML)

    return np.array([dH, dB, dPhi]), speed


def simulate_growth(i_cycle,
                    i_mean,
                    alpha=P.ALPHA_PER_CM,
                    beta=P.BETA_PUBERTY_ACCEL,
                    age0=None,
                    h0=None,
                    dt=P.DT_GROWTH_YEARS,
                    subj=None):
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
    subj : Subject, optional
        Who is being grown. Supplies the starting age and height, the
        sex-specific growth curve and the plate-closure age. Omitted,
        the Stage 1-4 boy is used, so older callers are unaffected.
        `age0` and `h0` still override whatever the subject says, which
        is what the Stage 4 grid needs.

    Returns
    -------
    dict with time series ('age', 'height', 'fuel', 'speed') truncated at
    closure, plus 'final_height', 'closure_age' and 'closure_reason'.
    """
    if subj is None:
        subj = S.DEFAULT
    curve = subj.curve
    if age0 is None:
        age0 = subj.age_years
    if h0 is None:
        h0 = subj.height_cm

    f_eff = effective_f(i_cycle)
    phi_target = curve["t_puberty"] - age0

    # Simulate to the closure age at the latest. A child whose spurt is
    # shifted late can close after the project's old fixed backstop of
    # 20, so the backstop follows the subject instead of being fixed.
    end_age = max(P.SIM_END_AGE_YEARS, curve["t_puberty"] + 1.0)
    max_steps = int(np.ceil((end_age - age0) / dt)) + 1

    ages    = np.empty(max_steps + 1)
    heights = np.empty(max_steps + 1)
    fuels   = np.empty(max_steps + 1)
    speeds  = np.empty(max_steps + 1)

    y = np.array([h0, P.B0_FUEL, 0.0])
    age = age0

    ages[0], heights[0], fuels[0] = age, y[0], y[1]
    speeds[0] = baseline_speed(age, curve) * f_eff

    closure_age = None
    closure_reason = "simulation ended"
    n = 0

    for i in range(max_steps):
        # --- RK4 on the slow system ----------------------------------
        k1, _ = _slow_derivatives(age,            y,                  f_eff, alpha, beta, i_mean, curve)
        k2, _ = _slow_derivatives(age + 0.5 * dt, y + 0.5 * dt * k1,  f_eff, alpha, beta, i_mean, curve)
        k3, _ = _slow_derivatives(age + 0.5 * dt, y + 0.5 * dt * k2,  f_eff, alpha, beta, i_mean, curve)
        k4, _ = _slow_derivatives(age + dt,       y + dt * k3,        f_eff, alpha, beta, i_mean, curve)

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


# ---------------------------------------------------------------------
# Stage 4: body weight that changes as the child grows
# ---------------------------------------------------------------------

def weight_from_height(height_cm, h0_cm, w0_kg,
                       exponent=None):
    """
    Body weight at a given height, for a child who started at
    (h0_cm, w0_kg).

        W = W0 * (H / H0) ** n          with n = WEIGHT_HEIGHT_EXPONENT

    WHY A POWER OF HEIGHT, AND WHY n = 3
    ------------------------------------
    Weight is a volume-like quantity and height is a length. If a child
    grew while keeping the same body SHAPE, every linear dimension would
    scale together and weight would go as the cube of height. That is
    called geometric similarity, and n = 3 is its exponent.

    Two sanity arguments for n = 3 over the obvious alternative:

      n = 2 (constant BMI) is wrong, because BMI is weight/height^2, and
      BMI demonstrably RISES through childhood and adolescence. A rising
      BMI requires n > 2. Holding BMI constant would have this child
      reach adulthood at about 44 kg at 164 cm - a BMI of 16.4, clearly
      too light.

      n = 3 makes BMI rise in direct proportion to height, which matches
      the real pattern well enough for a toy model. For this child it
      gives a BMI of 16.4 at 132 cm rising to about 20.3 at 164 cm, which
      is a believable path.

    It is still a simplification: real children gain weight partly
    independently of height, especially in puberty, and a real boy's BMI
    curve is not a straight line in height. The exponent is exposed as a
    parameter so it can be changed.
    """
    n = P.WEIGHT_HEIGHT_EXPONENT if exponent is None else exponent
    return w0_kg * (height_cm / h0_cm) ** n


def simulate_growth_dynamic(weight_grid, f_grid, i_grid, harm_grid,
                            alpha=P.ALPHA_PER_CM,
                            beta=P.BETA_PUBERTY_ACCEL,
                            age0=None,
                            h0=None,
                            w0=None,
                            dt=P.DT_GROWTH_YEARS,
                            subj=None,
                            exponent=None):
    """
    Like simulate_growth, but body weight changes as the child grows, and
    the dose follows that weight.

    HOW THE DOSE FOLLOWS THE WEIGHT
    -------------------------------
    The dose is prescribed in mg per kg per day, so the actual milligrams
    injected each day rise as the child gets heavier. That is handled
    before this function is called: `weight_grid` and the three `*_grid`
    arrays are a lookup table built by running the fast GH/IGF-1 model at
    the SAME mg/kg dose across a range of body weights. Here we simply
    look up the right row for the child's current weight.

    Note the two effects pull in opposite directions and nearly cancel:
      * a heavier child receives more total hormone (dose x weight), but
      * it is diluted into a bigger volume (Vd x weight).
    What does NOT cancel is the body's own GH output, which is an
    absolute amount per day and so gets more dilute as the child grows.
    So a growing child drifts slightly DOWN in IGF-1 at a fixed mg/kg
    dose, and the drift is biggest for an untreated child.

    A FOURTH SLOW STATE
    -------------------
    Harm is now accumulated as it happens, because the instantaneous harm
    fraction changes as weight changes:
        dHarmAccum/dt = harm(W(t))
    and the reported harm is HarmAccum divided by the time grown.
    """
    if subj is None:
        subj = S.DEFAULT
    curve = subj.curve
    if age0 is None:
        age0 = subj.age_years
    if h0 is None:
        h0 = subj.height_cm
    if w0 is None:
        w0 = subj.weight_kg
    if exponent is None:
        exponent = subj.weight_exponent

    phi_target = curve["t_puberty"] - age0
    end_age = max(P.SIM_END_AGE_YEARS, curve["t_puberty"] + 1.0)
    max_steps = int(np.ceil((end_age - age0) / dt)) + 1

    ages    = np.empty(max_steps + 1)
    heights = np.empty(max_steps + 1)
    weights = np.empty(max_steps + 1)
    fuels   = np.empty(max_steps + 1)
    speeds  = np.empty(max_steps + 1)
    doses   = np.empty(max_steps + 1)
    igfs    = np.empty(max_steps + 1)

    def lookups(height_cm):
        """Current weight, and the IGF-1 quantities that go with it."""
        w = weight_from_height(height_cm, h0, w0, exponent)
        return (w,
                float(np.interp(w, weight_grid, f_grid)),
                float(np.interp(w, weight_grid, i_grid)),
                float(np.interp(w, weight_grid, harm_grid)))

    def deriv(age, y):
        """y = [H, B, Phi, HarmAccum]."""
        _, f_eff, i_mean, harm = lookups(y[0])
        speed = baseline_speed(age, curve) * f_eff
        return np.array([speed,
                         -(P.C0_PER_YEAR + alpha * speed),
                         1.0 + beta * (i_mean / P.I_FEEDBACK_NG_PER_ML),
                         harm]), speed

    y = np.array([h0, P.B0_FUEL, 0.0, 0.0])
    age = age0

    w, f_eff, i_mean, _ = lookups(y[0])
    ages[0], heights[0], weights[0], fuels[0] = age, y[0], w, y[1]
    speeds[0] = baseline_speed(age) * f_eff
    igfs[0] = i_mean
    doses[0] = w          # mg/day is filled in by the caller's dose/kg

    closure_age, closure_reason, n = None, "simulation ended", 0

    for _ in range(max_steps):
        k1, _ = deriv(age, y)
        k2, _ = deriv(age + 0.5 * dt, y + 0.5 * dt * k1)
        k3, _ = deriv(age + 0.5 * dt, y + 0.5 * dt * k2)
        k4, _ = deriv(age + dt, y + dt * k3)
        y_next = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        age_next = age + dt

        frac_tank = _crossing_fraction(y[1], y_next[1], 0.0)
        frac_timer = _crossing_fraction(y[2], y_next[2], phi_target)

        hit = reason = None
        if frac_tank is not None and frac_timer is not None:
            hit, reason = ((frac_tank, "fuel tank empty")
                           if frac_tank <= frac_timer
                           else (frac_timer, "puberty timer"))
        elif frac_tank is not None:
            hit, reason = frac_tank, "fuel tank empty"
        elif frac_timer is not None:
            hit, reason = frac_timer, "puberty timer"

        if hit is not None:
            y = y + hit * (y_next - y)
            age = age + hit * dt
            closure_age, closure_reason = age, reason

        else:
            y, age = y_next, age_next

        n += 1
        w, f_eff, i_mean, _ = lookups(y[0])
        ages[n], heights[n], weights[n], fuels[n] = age, y[0], w, y[1]
        speeds[n] = baseline_speed(age) * f_eff
        igfs[n] = i_mean
        doses[n] = w

        if hit is not None:
            break

    if closure_age is None:
        closure_age = ages[n]

    grown_years = max(closure_age - age0, 1e-12)

    return {
        "age": ages[:n + 1],
        "height": heights[:n + 1],
        "weight": weights[:n + 1],
        "fuel": fuels[:n + 1],
        "speed": speeds[:n + 1],
        "igf": igfs[:n + 1],
        "weight_track": doses[:n + 1],
        "final_height": float(heights[n]),
        "final_weight": float(weights[n]),
        "closure_age": float(closure_age),
        "closure_reason": closure_reason,
        "harm": float(y[3] / grown_years),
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


# ---------------------------------------------------------------------
# The batch growth solver: every dose at once
# ---------------------------------------------------------------------
#
# Same reasoning as pk_igf.daily_steady_cycle_batch: the doses do not
# interact, so one (n x 3) system costs barely more than one 3-element
# system, and the Python loop overhead is paid once per step instead of
# once per step per dose.
#
# The one wrinkle is that each dose closes its growth plates at a
# DIFFERENT time, so the loop cannot stop when "the" child is finished.
# Instead every dose is integrated over the full window and closure is
# located afterwards, by scanning the stored trajectories. Fuel and the
# puberty clock are both monotonic, so this finds exactly the same
# instant that simulate_growth's step-by-step check would, with the
# same linear interpolation within the step. There is a test comparing
# the two.

def simulate_growth_batch(f_effs,
                          i_means,
                          alpha=P.ALPHA_PER_CM,
                          beta=P.BETA_PUBERTY_ACCEL,
                          dt=P.DT_GROWTH_YEARS,
                          subj=None):
    """
    Grow one child forward once per dose.

    Parameters
    ----------
    f_effs : array (n,)
        Day-averaged f(I) for each dose, from effective_f.
    i_means : array (n,)
        Mean IGF-1 for each dose (used only by the beta dial).

    Returns
    -------
    dict with 'age' (shared), 'heights' (n x steps), 'speeds' (n x steps),
    'final_height' (n,), 'closure_age' (n,), 'closure_reason' (list),
    and 'valid' (n x steps) marking which samples are before closure.
    """
    if subj is None:
        subj = S.DEFAULT
    curve = subj.curve
    age0 = subj.age_years
    h0 = subj.height_cm

    f_effs = np.atleast_1d(np.asarray(f_effs, dtype=float))
    i_means = np.atleast_1d(np.asarray(i_means, dtype=float))
    n = f_effs.size

    phi_target = curve["t_puberty"] - age0
    end_age = max(P.SIM_END_AGE_YEARS, curve["t_puberty"] + 1.0)
    n_steps = int(np.ceil((end_age - age0) / dt)) + 1

    ages = age0 + dt * np.arange(n_steps + 1)
    heights = np.empty((n, n_steps + 1))
    fuels = np.empty((n, n_steps + 1))
    phis = np.empty((n, n_steps + 1))
    speeds = np.empty((n, n_steps + 1))

    # y columns: [H, B, Phi]
    y = np.empty((n, 3))
    y[:, 0] = h0
    y[:, 1] = P.B0_FUEL
    y[:, 2] = 0.0

    dphi = 1.0 + beta * (i_means / P.I_FEEDBACK_NG_PER_ML)   # constant in time

    def deriv(age, state):
        speed = baseline_speed(age, curve) * f_effs
        out = np.empty_like(state)
        out[:, 0] = speed
        out[:, 1] = -(P.C0_PER_YEAR + alpha * speed)
        out[:, 2] = dphi
        return out, speed

    heights[:, 0] = y[:, 0]
    fuels[:, 0] = y[:, 1]
    phis[:, 0] = y[:, 2]
    speeds[:, 0] = baseline_speed(age0, curve) * f_effs

    for i in range(n_steps):
        age = ages[i]
        k1, _ = deriv(age, y)
        k2, _ = deriv(age + 0.5 * dt, y + 0.5 * dt * k1)
        k3, _ = deriv(age + 0.5 * dt, y + 0.5 * dt * k2)
        k4, _ = deriv(age + dt, y + dt * k3)
        y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        heights[:, i + 1] = y[:, 0]
        fuels[:, i + 1] = y[:, 1]
        phis[:, i + 1] = y[:, 2]
        _, sp = deriv(ages[i + 1], y)
        speeds[:, i + 1] = sp

    # --- locate closure, per dose -------------------------------------
    final_height = np.empty(n)
    closure_age = np.empty(n)
    reasons = []
    valid = np.zeros((n, n_steps + 1), dtype=bool)

    for j in range(n):
        tank_hits = np.flatnonzero(fuels[j] <= 0.0)
        timer_hits = np.flatnonzero(phis[j] >= phi_target)
        i_tank = tank_hits[0] if tank_hits.size else None
        i_timer = timer_hits[0] if timer_hits.size else None

        if i_tank is None and i_timer is None:
            final_height[j] = heights[j, -1]
            closure_age[j] = ages[-1]
            reasons.append("simulation ended")
            valid[j, :] = True
            continue

        if i_timer is None or (i_tank is not None and i_tank <= i_timer):
            idx, reason = i_tank, "fuel tank empty"
            frac = _crossing_fraction(fuels[j, idx - 1], fuels[j, idx], 0.0)
        else:
            idx, reason = i_timer, "puberty timer"
            frac = _crossing_fraction(phis[j, idx - 1], phis[j, idx],
                                      phi_target)

        closure_age[j] = ages[idx - 1] + frac * dt
        final_height[j] = (heights[j, idx - 1]
                           + frac * (heights[j, idx] - heights[j, idx - 1]))
        reasons.append(reason)
        valid[j, :idx] = True

    return {
        "age": ages,
        "heights": heights,
        "speeds": speeds,
        "valid": valid,
        "final_height": final_height,
        "closure_age": closure_age,
        "closure_reason": reasons,
    }
