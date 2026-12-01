"""Local Streamlit frontend for interval-specific COBRA exchange calibration."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import pandas as pd
import streamlit as st

from calibration import (Mapping, UNITS, demo_model, evaluate, exchange_factors, export_model,
                         interval_rates, plan, read_model, read_samples)

HERE = Path(__file__).resolve().parent
EXAMPLE = (HERE / "example.csv").read_bytes()
EXAMPLE_MAP = {"Glucose": ("R_EX_glc__D_e", "Constrain", 0.5),
               "Oxygen": ("R_EX_o2_e", "Constrain", 0.5),
               "Acetate": ("R_EX_ac_e", "Hold out", 0.4)}

st.set_page_config(page_title="Exchange calibration", page_icon="🧪", layout="wide")
st.markdown("""<style>
.block-container {max-width:78rem; padding-top:3.3rem}
h1 {font-family:Georgia,serif!important; font-weight:500!important; letter-spacing:-.045em}
h2,h3 {letter-spacing:-.025em}
[data-testid="stSidebar"] {border-right:1px solid #dbe2db}
[data-testid="stCaptionContainer"] {color:#50615a}
</style>""", unsafe_allow_html=True)


def fingerprint(raw):
    return hashlib.sha256(raw).hexdigest()


def safe_numbers(value):
    # The audit uses strings for an unbounded side so it remains standard JSON.
    if isinstance(value, dict):
        return {k: safe_numbers(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [safe_numbers(v) for v in value]
    if isinstance(value, float) and math.isinf(value):
        return "+infinity" if value > 0 else "-infinity"
    return value


def model_input():
    if st.radio("Model source", ["Example model", "Upload SBML"], horizontal=True) == "Example model":
        st.caption("E. coli core · bundled with COBRApy")
        return demo_model(), "e_coli_core.xml"
    upload = st.file_uploader("Steady-state model · SBML FBC v2", type=["xml", "sbml"])
    return (upload.getvalue(), upload.name) if upload else (None, "")


def data_input():
    if st.radio("Run data", ["Example run", "Upload CSV"], horizontal=True) == "Example run":
        st.caption("Synthetic measurements · 3 intervals")
        return EXAMPLE, "example.csv"
    upload = st.file_uploader("Measurements · UTF-8 CSV", type=["csv"])
    return (upload.getvalue(), upload.name) if upload else (None, "")


def input_guide():
    with st.expander("CSV format and units"):
        st.markdown("""
Use one row per sample from a single run, in increasing time order.

| Column | Value |
|---|---|
| `time_h` | Elapsed hours |
| `volume_L` | Working volume in litres |
| `biomass_gDW_L` | Dry biomass concentration in g/L |
| `conc:Name` | Broth concentration in mmol/L |
| `added:Name`, `removed:Name` | Total mmol delivered or withdrawn since the previous row. Enter 0 when absent. |
| `rate:Name` | Alternative input for a measured specific rate in mmol/(gDW·h). Positive = secretion, negative = uptake. |

For each concentration signal, include both amount columns. Calculate added mmol from delivered
feed volume × feed concentration. Include sample withdrawals in removed mmol. For an oxygen
uptake rate reported as a positive magnitude, enter its negative in a rate column.
Leave first-row interval values blank or zero. Use each signal name with only one input method.
""")
        st.download_button("Download example CSV", EXAMPLE, "example.csv", "text/csv", on_click="ignore")


def show_preview(rows):
    preview = pd.DataFrame([{"Signal": r["signal"], "Use": r["role"], "Reaction": r["reaction"],
                             "Original lower": r["old_lower"], "Original upper": r["old_upper"],
                             "Proposed lower": r["new_lower"], "Proposed upper": r["new_upper"]}
                            for r in rows])
    st.dataframe(preview, hide_index=True, width="stretch")
    st.caption("Bounds use the model reaction direction. Held-out signals keep their original bounds.")


def main():
    with st.sidebar:
        st.header("Run inputs")
        model_raw, model_name = model_input()
        st.caption("Exchange rate units · mmol/(gDW·h)")
        st.divider()
        csv_raw, csv_name = data_input()
        input_guide()

    st.title("Exchange calibration")
    st.write("Use one sampling interval to fit exchange bounds and check an independent measurement.")
    if model_raw is None or csv_raw is None:
        st.info("Add a model and a run file in the sidebar to start.")
        return
    model_hash, csv_hash = fingerprint(model_raw), fingerprint(csv_raw)
    if st.session_state.get("model_hash") != model_hash:
        doc, model = read_model(model_raw)
        st.session_state.update(model_hash=model_hash, loaded=(doc, model))
    doc, model = st.session_state.loaded
    samples, names = read_samples(csv_raw)
    factors = {rid: factor for rid, factor in exchange_factors(model).items()
               if doc.getModel().getReaction(rid) is not None}
    if not factors:
        raise ValueError("COBRApy could not identify a single-metabolite exchange in this model.")
    prefix = model_hash + csv_hash
    with st.container(border=True):
        left, right = st.columns([2, 1])
        left.markdown("**Model**")
        left.write(model.id)
        left.caption(f"{len(model.reactions):,} reactions · {len(factors):,} eligible exchanges")
        idx = right.selectbox("Sampling interval", range(len(samples)-1),
                              format_func=lambda i: f"{samples[i]['time_h']:g} – {samples[i+1]['time_h']:g} h",
                              key="window" + prefix)
        start, end = samples[idx:idx+2]
        rates = interval_rates(start, end, names)
        with st.expander("Inspect run measurements"):
            st.dataframe(pd.DataFrame(samples), hide_index=True)
            st.caption("Interval rates use the change in broth amount minus additions plus removals, "
                       "divided by elapsed time × mean endpoint biomass mass. Use short intervals "
                       "when biomass or feed changes rapidly.")
    st.subheader("Measurement mapping")
    st.caption(f"Match each signal to a model exchange. Rates and absolute ± tolerances use {UNITS}.")
    mappings = []
    demo = model_raw == demo_model() and csv_raw == EXAMPLE
    options = sorted(factors)
    def label(rid):
        reaction = model.reactions.get_by_id(rid)
        return f"{rid} · {next(iter(reaction.metabolites)).name}"
    for name in names:
        default_id, default_role, default_tol = EXAMPLE_MAP[name] if demo else (None, "Ignore", 0.0)
        key = prefix + ":" + name
        a, b, c, d = st.columns([1.25, 2.9, 1.25, 1.0], vertical_alignment="center")
        a.metric(name, f"{rates[name]:+.3g}")
        rid = b.selectbox(f"{name} exchange", options, index=options.index(default_id) if default_id else None,
                          format_func=label, placeholder="Select exchange", key="map" + key)
        roles = ["Constrain", "Hold out", "Ignore"]
        role = c.selectbox(f"{name} use", roles, index=roles.index(default_role), key="role" + key)
        tol = d.number_input(f"{name} ±", min_value=0.0, value=default_tol, step=0.01,
                             format="%.6f", key="tol" + key,
                             help="Absolute allowance around the calculated rate, in mmol/(gDW·h).")
        if role != "Ignore":
            mappings.append(Mapping(name, rid or "", role, tol))

    st.subheader("Review bounds")
    mode = st.radio("How to apply measured bands", ["Intersect original bounds", "Replace mapped bounds"],
                    horizontal=True, help="Replacement can open a previously closed exchange or reverse its direction.",
                    key="mode" + prefix)
    if not mappings or not all(m.reaction for m in mappings):
        st.info("Select an exchange for every active signal and mark at least one signal as Constrain.")
        return
    rows = plan(model, rates, mappings, replace=mode.startswith("Replace"))
    show_preview(rows)
    conflicts = [r["signal"] for r in rows if r["conflict"]]
    if conflicts:
        st.error("Bounds do not overlap for " + ", ".join(conflicts) +
                 ". Check units, exchange mapping, and the original medium before changing the bound policy.")
        return
    if not any(m.role == "Constrain" for m in mappings):
        st.info("Mark at least one signal as Constrain to run the fit.")
        return
    audit = dict(model=model_name, model_sha256=model_hash, data=csv_name, data_sha256=csv_hash,
                 interval_h=[start["time_h"], end["time_h"]], start_sample=start, end_sample=end,
                 inputs=names, rates=rates, rate_units=UNITS, bound_policy=mode, exchanges=rows)
    signature = fingerprint(json.dumps(safe_numbers(audit), sort_keys=True, allow_nan=False).encode())
    if st.button("Check model and prepare export", type="primary"):
        st.session_state.pop("fit", None)
        with st.spinner("Checking constraints and reopening the exported model…"):
            baseline, objective, checks = evaluate(model, rows)
            payload = export_model(doc, model, rows, objective)
            audit.update(original_status=baseline[0], original_objective=baseline[1],
                         fitted_objective=objective, objective_direction=model.objective_direction,
                         held_out_checks=checks, held_out_method="Individual feasible ranges across all objective values",
                         output_sha256=fingerprint(payload))
            st.session_state.fit = (signature, payload, audit)
    fit = st.session_state.get("fit")
    if not fit or fit[0] != signature:
        return
    _, payload, audit = fit
    st.success("Feasible model · exported bounds and objective verified after reload.")
    before, after = st.columns(2)
    base = audit["original_objective"]
    before.metric("Original objective", f"{base:.6g}" if base is not None else audit["original_status"])
    after.metric("Fitted objective", f"{audit['fitted_objective']:.6g}")
    if audit["held_out_checks"]:
        st.markdown("**Held-out measurements**")
        for check in audit["held_out_checks"]:
            sig = check["signal"]
            text = (f"{sig} · measured {rates[sig]:+.4g} ± {next(m.tolerance for m in mappings if m.signal == sig):g}. "
                    f"feasible range [{check['feasible_lower']:.4g}, {check['feasible_upper']:.4g}] {UNITS}.")
            if check["overlap"]:
                st.info(text + " The ranges overlap.")
            else:
                st.warning(text + " The ranges do not overlap.")
        st.caption("Each range spans all feasible fluxes. Wide ranges give weak evidence. "
                   "Multiple held-out signals are checked individually.")
    else:
        st.caption("This fit has no held-out measurement.")
    stem = f"{Path(model_name).stem}_interval_{idx+1}"
    first, second = st.columns(2)
    first.download_button("Download fitted SBML", payload, stem + ".xml", "application/xml",
                          type="primary", on_click="ignore")
    second.download_button("Download calibration record", json.dumps(safe_numbers(audit), indent=2, allow_nan=False),
                           stem + "_audit.json", "application/json", on_click="ignore")


try:
    main()
except Exception as exc:
    st.error(f"Calibration could not continue. {exc}")
