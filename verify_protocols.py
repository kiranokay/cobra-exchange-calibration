"""Reproduce the chemostat benchmark and the modeled glycine capacity comparison."""
import gzip
from importlib.resources import files
from math import isclose
from pathlib import Path

from cobra.flux_analysis import flux_variability_analysis

from calibration import (
    Mapping, demo_model, evaluate, export_model, interval_rates, plan,
    read_model, read_samples, solve,
)


def expect(value, expected, tolerance=1e-4):
    if value is None or not isclose(value, expected, abs_tol=tolerance, rel_tol=0):
        raise RuntimeError(f"Expected {expected:g} ± {tolerance:g}, got {value}")


def chemostat():
    doc, model = read_model(demo_model())
    path = Path(__file__).with_name("sauer1999_chemostat.csv")
    samples, signals = read_samples(path.read_bytes())
    rates = interval_rates(samples[0], samples[1], signals)
    rows = plan(model, rates, [
        Mapping("Glucose", "R_EX_glc__D_e", "Constrain", 0),
        Mapping("Oxygen", "R_EX_o2_e", "Constrain", 0),
        Mapping("CO2", "R_EX_co2_e", "Hold out", 0),
    ])
    _, growth, (check,) = evaluate(model, rows)
    if not check["overlap"]:
        raise RuntimeError("The measured CO2 rate falls outside the computed range.")
    expect(growth, 0.19446)
    expect(check["feasible_lower"], 3.2800)
    expect(check["feasible_upper"], 11.13333)
    _, exported = read_model(export_model(doc, model, rows, growth))
    reaction_id = "R_EX_co2_e"
    optimal = flux_variability_analysis(
        exported, reaction_list=[reaction_id], fraction_of_optimum=1.0, processes=1,
    ).loc[reaction_id]
    expect(optimal.minimum, 8.52481)
    expect(optimal.maximum, 8.52481)
    print(f"Chemostat growth {growth:.5f} per hour (observed 0.200).")
    print(f"CO2 at optimal growth {optimal.minimum:.5f} (observed {rates['CO2']:.2f}).")
    print(f"Held-out CO2 range {check['feasible_lower']:.3f} to {check['feasible_upper']:.3f}.")


def glycine_capacity():
    resource = files("cobra.data") / "iJO1366.xml.gz"
    _, model = read_model(gzip.decompress(resource.read_bytes()))
    reactions = model.reactions
    # iJO1366 already encodes functional serA. Disable glyA and sdaA through gene rules.
    for gene_id in ("G_b2551", "G_b1814"):
        model.genes.get_by_id(gene_id).knock_out()
    if reactions.R_PGCD.upper_bound <= 0 or reactions.R_GHMT2r.bounds != (0, 0):
        raise RuntimeError("Unexpected genotype mapping in iJO1366.")
    reactions.R_EX_glc__D_e.lower_bound = 0
    reactions.R_EX_gly_e.lower_bound = 0
    reactions.R_EX_cbl1_e.lower_bound = 0
    reactions.R_EX_for_e.bounds = (-10, -10)
    for reverse, expected in ((False, 0.376190), (True, 1.316667)):
        with model:
            if reverse:
                reactions.R_GLYCL.lower_bound = -1000
            model.objective = reactions.R_EX_gly_e
            model.objective_direction = "max"
            state, upper = solve(model)
            if state != "optimal":
                raise RuntimeError(f"Glycine maximization returned {state}.")
            expect(upper, expected)
            model.objective_direction = "min"
            state, lower = solve(model)
            if state != "optimal":
                raise RuntimeError(f"Glycine minimization returned {state}.")
            expect(lower, 0)
            print(f"Reverse GLYCL {'enabled' if reverse else 'disabled'}: "
                  f"glycine range {lower:.3f} to {upper:.3f} mmol/(gDW·h).")


if __name__ == "__main__":
    chemostat()
    glycine_capacity()
