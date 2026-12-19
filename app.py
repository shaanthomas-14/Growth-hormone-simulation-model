"""
app.py
======

Stage 5: the interactive app.

Run it with:   streamlit run app.py

WHAT THIS IS
------------
A front end onto the same model the Stage 1-4 scripts use. Nothing is
recalculated differently here; app.py collects the inputs, calls
simulation.py, and draws. All the arithmetic lives in the modules that
test_model.py covers.

A NOTE ON LANGUAGE
------------------
The dose the app marks is called the MODEL SWEET SPOT, and nowhere in
this file, or anywhere else in the project, is any dose described as
recommended or prescribed. The model is built out of invented
constants; it is not entitled to that vocabulary. See DISCLAIMER below,
which is shown on every screen and cannot be dismissed.
"""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import streamlit as st

import params as P
import simulation as SIM
import subject as S
import sweetspot as SS

DISCLAIMER = (
    "Educational simulation with placeholder parameters. "
    "Not medical advice. Real dosing is set by an endocrinologist "
    "using the patient's own IGF-1 and growth response."
)

# The project palette, kept the same as the Stage 1-4 figures.
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
YELLOW, MAGENTA, VIOLET, RED = "#f2a600", "#ee7fac", "#6a4ce2", "#ec4647"
TEXT_PRIMARY, TEXT_SECONDARY = "#191919", "#666666"
FAINT = "#b8b8b8"

TREATED, UNTREATED = BLUE, FAINT

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": TEXT_SECONDARY, "axes.labelcolor": TEXT_PRIMARY,
    "axes.spines.top": False, "axes.spines.right": False,
    "text.color": TEXT_PRIMARY, "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY, "font.size": 9,
    "grid.color": "#e8e8e8", "grid.linewidth": 0.8, "lines.linewidth": 1.8,
})

CM_PER_INCH = 2.54
KG_PER_LB = 0.45359237


# ---------------------------------------------------------------------
# The cached sweep
# ---------------------------------------------------------------------
# Keyed on the Subject, which is a frozen dataclass and so hashable.
# Changing any input makes a new Subject and therefore a new cache
# entry; moving the dose slider does not, because the dose is not part
# of the Subject. That is the whole trick behind the slider feeling
# live: every dose it can select has already been simulated.

@st.cache_data(show_spinner="Running the simulation across every dose...")
def cached_sweep(subj, alpha, beta):
    return SIM.run_sweep(subj, alpha=alpha, beta=beta)


# ---------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------

def collect_inputs():
    st.sidebar.header("The child")

    units = st.sidebar.radio(
        "Units", ["Metric (cm, kg)", "US (ft/in, lb)"], index=0,
        help="Changes only how you type height and weight in.")
    us = units.startswith("US")

    sex = st.sidebar.selectbox("Sex", ["male", "female"], index=0)
    age = st.sidebar.slider("Age (years)", 6.0, 16.0, 11.0, 0.5)

    if us:
        c1, c2 = st.sidebar.columns(2)
        feet = c1.number_input("Height (ft)", 2, 7, 4, 1)
        inches = c2.number_input("in", 0.0, 11.5, 4.0, 0.5)
        height_cm = (feet * 12 + inches) * CM_PER_INCH
        weight_lb = st.sidebar.number_input("Weight (lb)", 20.0, 300.0,
                                            63.0, 1.0)
        weight_kg = weight_lb * KG_PER_LB
        st.sidebar.caption(f"= {height_cm:.1f} cm, {weight_kg:.1f} kg")
    else:
        height_cm = st.sidebar.number_input("Height (cm)", 70.0, 200.0,
                                            132.1, 0.1)
        weight_kg = st.sidebar.number_input("Weight (kg)", 10.0, 140.0,
                                            28.6, 0.1)

    severity = st.sidebar.selectbox(
        "GH deficiency severity", S.SEVERITY_ORDER,
        index=S.SEVERITY_ORDER.index("severe"),
        help="How much of a typical child's own GH output is left. "
             "An ASSUMED scale, not a clinical grading.")

    puberty = st.sidebar.selectbox(
        "Pubertal stage", S.PUBERTY_ORDER,
        index=S.PUBERTY_ORDER.index("prepubertal"),
        help="Moves the growth spurt and plate closure earlier or later "
             "relative to this child's age. Also ASSUMED.")

    st.sidebar.markdown("---")
    use_parents = st.sidebar.checkbox("I know both parents' heights")
    father = mother = None
    if use_parents:
        if us:
            c1, c2 = st.sidebar.columns(2)
            ff = c1.number_input("Father (ft)", 3, 7, 5, 1)
            fi = c2.number_input("in ", 0.0, 11.5, 10.0, 0.5)
            father = (ff * 12 + fi) * CM_PER_INCH
            c3, c4 = st.sidebar.columns(2)
            mf = c3.number_input("Mother (ft)", 3, 7, 5, 1)
            mi = c4.number_input("in  ", 0.0, 11.5, 5.0, 0.5)
            mother = (mf * 12 + mi) * CM_PER_INCH
        else:
            father = st.sidebar.number_input("Father's height (cm)",
                                             120.0, 220.0, 178.0, 0.5)
            mother = st.sidebar.number_input("Mother's height (cm)",
                                             120.0, 220.0, 165.0, 0.5)
        st.sidebar.caption(
            "Used only to draw a target-height line. It feeds into no "
            "calculation, and it is a rule of thumb, not a fitted result.")

    subj = S.Subject(age_years=age, sex=sex, weight_kg=weight_kg,
                     height_cm=height_cm, severity=severity,
                     puberty_stage=puberty,
                     father_height_cm=father, mother_height_cm=mother)

    st.sidebar.markdown("---")
    st.sidebar.header("Model dials")
    st.sidebar.caption(
        "Both hypotheses about growth-plate wear. Default 0, i.e. off.")
    alpha = st.sidebar.select_slider(
        "alpha - faster growth burns the plate",
        options=[0.0, P.ALPHA_MEDIUM, P.ALPHA_HIGH],
        value=0.0,
        format_func=lambda v: {0.0: "off",
                               P.ALPHA_MEDIUM: "medium",
                               P.ALPHA_HIGH: "high"}.get(v, str(v)))
    beta = st.sidebar.select_slider(
        "beta - high IGF-1 brings puberty forward",
        options=[0.0, 0.1, 0.25, 0.5, 1.0], value=0.0)

    return subj, alpha, beta


# ---------------------------------------------------------------------
# Charts
# ---------------------------------------------------------------------

def chart_igf1(sweep, idx, subj):
    fig, ax = plt.subplots(figsize=(5.0, 3.1))
    u = sweep["untreated_index"]
    hours = sweep["hours"]

    ax.plot(hours, sweep["I_cycles"][u], color=UNTREATED, linewidth=1.5)
    ax.annotate("untreated", xy=(hours[-1], sweep["I_cycles"][u][-1]),
                xytext=(-4, 6), textcoords="offset points", ha="right",
                fontsize=8, color=TEXT_SECONDARY)

    if idx != u:
        ax.plot(hours, sweep["I_cycles"][idx], color=TREATED)
        ax.annotate("at this dose",
                    xy=(hours[int(len(hours) * 0.55)],
                        sweep["I_cycles"][idx][int(len(hours) * 0.55)]),
                    xytext=(0, 7), textcoords="offset points",
                    ha="center", fontsize=8, fontweight="bold",
                    color=TREATED)

    limit = float(SS.igf1_upper_normal(subj.age_years, subj.sex))
    ax.axhline(limit, color=RED, linewidth=1.0, linestyle=":")
    ax.annotate(f"ASSUMED upper normal for a {subj.sex} of "
                f"{subj.age_years:g} ({limit:.0f})",
                xy=(0.4, limit), xytext=(0, 4),
                textcoords="offset points", fontsize=8, color=RED)

    ax.set_xlabel("hours since the injection")
    ax.set_ylabel("IGF-1 (ng/mL)")
    ax.set_xlim(0, 24)
    ax.set_xticks([0, 6, 12, 18, 24])
    ax.set_title("IGF-1 over one settled day", loc="left", fontsize=11,
                 pad=8)
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


def chart_height(sweep, idx, subj, sweet=None):
    fig, ax = plt.subplots(figsize=(5.0, 3.1))
    u = sweep["untreated_index"]

    au, hu = SIM.curve_for(sweep, u)
    ax.plot(au, hu, color=UNTREATED, linewidth=1.5)
    ax.annotate("untreated", xy=(au[-1], hu[-1]), xytext=(4, 0),
                textcoords="offset points", fontsize=8, va="center",
                color=TEXT_SECONDARY)

    if idx != u:
        at, ht = SIM.curve_for(sweep, idx)
        ax.plot(at, ht, color=TREATED)
        ax.annotate("at this dose", xy=(at[-1], ht[-1]), xytext=(4, 0),
                    textcoords="offset points", fontsize=8, va="center",
                    fontweight="bold", color=TREATED)

    mph = subj.mid_parental_height_cm
    if mph is not None:
        ax.axhline(mph, color=VIOLET, linewidth=1.0, linestyle="--")
        ax.annotate(f"mid-parental target {mph:.0f} cm",
                    xy=(au[0], mph), xytext=(2, 4),
                    textcoords="offset points", fontsize=8, color=VIOLET)

    ax.set_xlabel("age (years)")
    ax.set_ylabel("height (cm)")
    ax.set_xlim(subj.age_years - 0.2, subj.t_puberty_years + 1.6)
    ax.set_title("Height vs age", loc="left", fontsize=11, pad=8)
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


def chart_final_height(sweep, idx, subj, sweet=None):
    fig, ax = plt.subplots(figsize=(5.0, 3.1))
    doses, fh = sweep["doses"], sweep["final_height"]
    u = sweep["untreated_index"]

    ax.axhline(fh[u], color=UNTREATED, linewidth=1.5)
    ax.annotate("untreated", xy=(doses[-1], fh[u]), xytext=(-2, 5),
                textcoords="offset points", ha="right", fontsize=8,
                color=TEXT_SECONDARY)

    ax.plot(doses, fh, color=TREATED)
    ax.plot([doses[idx]], [fh[idx]], marker="o", markersize=8,
            color=TREATED, markeredgecolor="white", markeredgewidth=1.5,
            zorder=5)

    if sweet is not None and sweet.get("dose") is not None:
        ax.axvline(sweet["dose"], color=ORANGE, linewidth=1.2,
                   linestyle="--")
        ax.annotate("model sweet spot", xy=(sweet["dose"], fh.min()),
                    xytext=(4, 2), textcoords="offset points",
                    fontsize=8, color=ORANGE, fontweight="bold")

    ax.set_xlabel("dose (mg/kg/day)")
    ax.set_ylabel("predicted final height (cm)")
    ax.set_title("Predicted final height vs dose", loc="left",
                 fontsize=11, pad=8)
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


def chart_harm(sweep, idx, subj, sweet=None):
    fig, ax = plt.subplots(figsize=(5.0, 3.1))
    doses, harm = sweep["doses"], sweep["harm"]

    ax.plot(doses, harm, color=RED)
    ax.fill_between(doses, 0, harm, color=RED, alpha=0.10)
    ax.plot([doses[idx]], [harm[idx]], marker="o", markersize=8,
            color=RED, markeredgecolor="white", markeredgewidth=1.5,
            zorder=5)

    if sweet is not None and sweet.get("dose") is not None:
        ax.axvline(sweet["dose"], color=ORANGE, linewidth=1.2,
                   linestyle="--")
        ax.annotate("model sweet spot", xy=(sweet["dose"], 1.0),
                    xytext=(4, 0), textcoords="offset points",
                    fontsize=8, color=ORANGE, fontweight="bold",
                    va="top")

    ax.set_xlabel("dose (mg/kg/day)")
    ax.set_ylabel("fraction of the day\nIGF-1 is above normal")
    ax.set_ylim(-0.04, 1.08)
    ax.set_title("Harm metric vs dose", loc="left", fontsize=11, pad=8)
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------------
# The model sweet spot
# ---------------------------------------------------------------------
# Called a SWEET SPOT and never a recommended dose or a prescription.
# The model's hormone constants are invented; it has not earned that
# vocabulary, and the wording here is part of the project's honesty
# rules rather than a stylistic preference.

RULE_LABEL = {
    "height": "extra hormone stopped buying height",
    "igf1": "IGF-1 left the assumed normal range",
    None: "neither rule fired",
}

# Short enough to fit a metric tile without being truncated.
RULE_SHORT = {"height": "Height plateau", "igf1": "IGF-1 limit", None: "none"}


def render_sweet_spot(sweet, subj, current_dose):
    st.markdown("### Model sweet spot")

    if sweet["dose"] is None:
        st.info(sweet["why"], icon=":material/info:")
        return

    c1, c2, c3 = st.columns([1, 1, 2])
    c1.metric("Sweet spot (mg/kg/day)", f"{sweet['dose']:.3f}",
              help="A landmark on a curve, not a recommendation. "
                   f"= {SIM.daily_mg(subj, sweet['dose']):.2f} mg/day at "
                   f"this child's current weight.")
    c2.metric("Which rule fired", RULE_SHORT[sweet["rule"]],
              help=RULE_LABEL[sweet["rule"]])

    delta = current_dose - sweet["dose"]
    where = ("the same as" if abs(delta) < SIM.DOSE_STEP / 2
             else ("above" if delta > 0 else "below"))
    c3.markdown(
        f"{sweet['why']}\n\n"
        f"The slider is currently **{where}** the sweet spot"
        + ("" if where == "the same as" else f" by {abs(delta):.3f} mg/kg/day")
        + ".")

    both = []
    if sweet["dose_height_rule"] is not None:
        both.append(f"height rule at {sweet['dose_height_rule']:.3f}")
    else:
        both.append("height rule never fires")
    if sweet["dose_igf1_rule"] is not None:
        both.append(f"IGF-1 rule at {sweet['dose_igf1_rule']:.3f}")
    else:
        both.append("IGF-1 rule never fires")
    st.caption(
        "Both rules, for comparison: " + "; ".join(both)
        + f". The IGF-1 limit used is {sweet['igf1_limit']:.0f} ng/mL, an "
          f"ASSUMED value for this age and sex - no real reference table "
          f"was available, so the curve's shape is invented and anchored "
          f"on this project's own threshold. Real published limits are "
          f"higher, which makes the IGF-1 rule fire earlier here than it "
          f"would against real data.")


# ---------------------------------------------------------------------

def main():
    st.set_page_config(page_title="GH dose simulation",
                       page_icon=":material/show_chart:",
                       layout="wide")

    st.warning(DISCLAIMER, icon=":material/warning:")

    st.title("Growth hormone dose simulation")
    st.caption(
        "Move the dose slider and watch what the model predicts. "
        "Every constant in the hormone half of this model is an invented "
        "placeholder; the growth half is fitted to CDC growth charts.")

    subj, alpha, beta = collect_inputs()
    sweep = cached_sweep(subj, alpha, beta)

    st.markdown("### Dose")
    dose = st.slider(
        "Dose (mg per kg per day)",
        min_value=float(SIM.DOSE_MIN), max_value=float(SIM.DOSE_MAX),
        value=float(P.BASE_DOSE_MG_PER_KG_PER_DAY), step=float(SIM.DOSE_STEP),
        format="%.3f",
        help="Weight-based, as real GH dosing is. The milligrams actually "
             "injected rise as the child grows.")

    idx = SIM.nearest_dose_index(sweep, dose)
    info = SIM.summarise(sweep, idx, subj)
    sweet = SS.sweet_spot(sweep, subj)

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Dose in mg/day", f"{info['mg_per_day']:.2f}",
              help="At the starting weight.")
    c2.metric("Mean IGF-1", f"{info['igf1']:.0f} ng/mL")
    c3.metric("Predicted final height", f"{info['final_height']:.1f} cm",
              delta=f"{info['gain_vs_untreated']:+.1f} cm vs untreated")
    c4.metric("Harm metric", f"{info['harm']:.2f}",
              help="Fraction of the day IGF-1 spends above the assumed "
                   "upper-normal threshold.")

    st.caption(
        f"Growth plates close at age {info['closure_age']:.1f} "
        f"({info['closure_reason']}). Subject: {subj.describe()}.")

    render_sweet_spot(sweet, subj, dose)

    g1, g2 = st.columns(2)
    g1.pyplot(chart_igf1(sweep, idx, subj), use_container_width=True)
    g2.pyplot(chart_height(sweep, idx, subj), use_container_width=True)
    g3, g4 = st.columns(2)
    g3.pyplot(chart_final_height(sweep, idx, subj, sweet),
              use_container_width=True)
    g4.pyplot(chart_harm(sweep, idx, subj, sweet), use_container_width=True)

    with st.expander("What this model does and does not know"):
        st.markdown(f"""
**Fitted to real data (CDC 2000 growth charts, both sexes):** the shape
of the growth-speed curve, the weight-height power law, and the age
growth effectively stops.

**Invented placeholders:** every constant in the hormone half — how
fast injected GH is absorbed and cleared, how much IGF-1 a given GH
level produces, what counts as an above-normal IGF-1, and how strongly
IGF-1 drives growth. The dose answers are only as good as those.

**Also assumed:** the GH-deficiency severity scale and the pubertal
stage shift. Neither can be pinned down by growth-chart data.

**A known limitation:** growth speed here does not depend on how short
the child already is, so the model never catches up lost ground. A
child starting 7 cm behind finishes 7 cm behind. Real catch-up growth
is faster than normal for a while.

{DISCLAIMER}
""")


if __name__ == "__main__":
    main()
