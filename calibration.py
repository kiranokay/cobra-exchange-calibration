"""Interval mass balances and measured exchange constraints for steady-state COBRA models."""
from __future__ import annotations

import csv
import gzip
import io
import math
from dataclasses import dataclass
from importlib.resources import files

import libsbml
from cobra.io import read_sbml_model

BASE = ("time_h", "volume_L", "biomass_gDW_L")
UNITS = "mmol/(gDW·h)"


def demo_model():
    return gzip.decompress((files("cobra.data") / "textbook.xml.gz").read_bytes())


def read_model(raw):
    doc = libsbml.readSBMLFromString(raw.decode("utf-8-sig"))
    errors = [doc.getError(i).getMessage() for i in range(doc.getNumErrors())
              if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
    if errors:
        raise ValueError("SBML import failed. " + errors[0])
    network = doc.getModel()
    fbc = network.getPlugin("fbc") if network else None
    if not fbc or fbc.getPackageVersion() != 2:
        raise ValueError("Choose a steady-state SBML Level 3 model with FBC version 2.")
    extensions = {network.getPlugin(i).getPackageName() for i in range(network.getNumPlugins())}
    if (network.getNumRules() or network.getNumEvents() or network.getNumInitialAssignments()
            or network.getNumConstraints() or extensions - {"fbc", "groups"}):
        raise ValueError("This model uses SBML features outside the supported steady-state FBC workflow.")
    objective = fbc.getActiveObjective()
    if not objective or not objective.getNumFluxObjectives():
        raise ValueError("The SBML model needs an active, linear FBA objective.")
    for rxn in network.getListOfReactions():
        plugin = rxn.getPlugin("fbc")
        for param_id in (plugin.getLowerFluxBound(), plugin.getUpperFluxBound()):
            p = network.getParameter(param_id)
            if p is None or not p.getConstant() or not p.isSetValue() or math.isnan(p.getValue()):
                raise ValueError(f"{rxn.getId()} needs explicit, constant FBC bounds.")
    # Keep exact SBML IDs so the export can update the original document directly.
    model = read_sbml_model(io.StringIO(raw.decode("utf-8-sig")), f_replace={})
    model.solver = "glpk"
    if model.objective.expression == 0:
        raise ValueError("The active objective must have a nonzero linear term.")
    return doc, model


def exchange_factors(model):
    """Convert a reaction flux into physical net secretion for a single metabolite."""
    return {r.id: -next(iter(r.metabolites.values())) for r in model.exchanges
            if len(r.metabolites) == 1}


def read_samples(raw):
    rows = csv.reader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
    header = next(rows, [])
    if len(set(header)) != len(header) or not set(BASE).issubset(header):
        raise ValueError("CSV headers must be unique and include " + ", ".join(BASE) + ".")
    names = {}
    allowed = set(BASE)
    for field in header:
        prefix, _, name = field.partition(":")
        if prefix in {"conc", "rate"} and name:
            if name in names:
                raise ValueError(f"Choose one measurement method for {name}.")
            names[name] = prefix
            allowed.add(field)
            if prefix == "conc":
                allowed.update((f"added:{name}", f"removed:{name}"))
    if not names:
        raise ValueError("Include at least one conc:Name or rate:Name column.")
    missing, extra = allowed - set(header), set(header) - allowed
    if missing:
        raise ValueError("Missing columns (enter zero for no additions or removals): " + ", ".join(sorted(missing)))
    if extra:
        raise ValueError("Unrecognized columns: " + ", ".join(sorted(extra)))
    samples = []
    for line, cells in enumerate(rows, 2):
        if not cells:
            continue
        if len(cells) != len(header):
            raise ValueError(f"CSV row {line} has the wrong number of fields.")
        sample = {}
        for field, cell in zip(header, cells):
            is_interval = field.startswith(("added:", "removed:", "rate:"))
            if not samples and is_interval and not cell.strip():
                sample[field] = 0.0
                continue
            try:
                value = float(cell)
            except ValueError as exc:
                raise ValueError(f"Row {line}, {field}: enter a number.") from exc
            if not math.isfinite(value) or (value < 0 and not field.startswith("rate:")):
                raise ValueError(f"Row {line}, {field}: invalid value.")
            if field in BASE[1:] and value <= 0:
                raise ValueError(f"Row {line}, {field}: enter a positive value.")
            if not samples and is_interval and value != 0:
                raise ValueError(f"First row, {field}: use zero or blank. There is no preceding interval.")
            sample[field] = value
        if samples and sample["time_h"] <= samples[-1]["time_h"]:
            raise ValueError("Time must increase strictly within one run.")
        samples.append(sample)
    if len(samples) < 2:
        raise ValueError("At least two sample times are required.")
    return samples, names


def interval_rates(start, end, names):
    duration = end["time_h"] - start["time_h"]
    exposure = duration * (start["biomass_gDW_L"] * start["volume_L"]
                           + end["biomass_gDW_L"] * end["volume_L"]) / 2
    if not math.isfinite(exposure) or exposure <= 0:
        raise ValueError("Check interval duration, biomass, and volume.")
    result = {}
    for name, method in names.items():
        if method == "rate":
            rate = end[f"rate:{name}"]
        else:
            key = f"conc:{name}"
            change = end[key] * end["volume_L"] - start[key] * start["volume_L"]
            rate = (change - end[f"added:{name}"] + end[f"removed:{name}"]) / exposure
        if not math.isfinite(rate):
            raise ValueError(f"Calculated rate for {name} is outside the numeric range.")
        result[name] = rate
    return result


@dataclass(frozen=True)
class Mapping:
    signal: str
    reaction: str
    role: str
    tolerance: float


def plan(model, rates, mappings, replace=False):
    factors = exchange_factors(model)
    seen = set()
    rows = []
    for item in mappings:
        rid = item.reaction
        if rid in seen:
            raise ValueError(f"{rid} is mapped twice. Use a distinct exchange for each signal.")
        seen.add(rid)
        if rid not in factors or item.role not in {"Constrain", "Hold out"}:
            raise ValueError("Select a single-metabolite exchange and measurement role.")
        if not math.isfinite(item.tolerance) or item.tolerance < 0:
            raise ValueError("Rate tolerances must be finite and nonnegative.")
        q = rates[item.signal]
        lo, hi = sorted(((q - item.tolerance) / factors[rid], (q + item.tolerance) / factors[rid]))
        if not all(map(math.isfinite, (lo, hi))):
            raise ValueError("Measured bounds exceed the numeric range.")
        old_lo, old_hi = model.reactions.get_by_id(rid).bounds
        new_lo, new_hi = old_lo, old_hi
        if item.role == "Constrain":
            new_lo, new_hi = (lo, hi) if replace else (max(lo, old_lo), min(hi, old_hi))
        rows.append(dict(signal=item.signal, reaction=rid, role=item.role, rate=q,
                         tolerance=item.tolerance, factor=factors[rid], measured_lower=lo,
                         measured_upper=hi, old_lower=old_lo, old_upper=old_hi,
                         new_lower=new_lo, new_upper=new_hi, conflict=new_lo > new_hi))
    return rows


def solve(model):
    value = model.slim_optimize()
    status = model.solver.status
    return status, float(value) if status == "optimal" and math.isfinite(value) else None


def evaluate(model, rows):
    if not any(r["role"] == "Constrain" for r in rows):
        raise ValueError("Choose at least one measurement to constrain.")
    if any(r["conflict"] for r in rows):
        raise ValueError("A measurement band and an original bound do not overlap.")
    baseline = solve(model)
    checks = []
    with model:
        for r in rows:
            if r["role"] == "Constrain":
                model.reactions.get_by_id(r["reaction"]).bounds = r["new_lower"], r["new_upper"]
        status, objective = solve(model)
        if status != "optimal" or objective is None:
            raise ValueError(f"The fitted model has solver status '{status}'. Review mappings, units, and bounds.")
        # Hold-outs are never applied. Compute each flux range across the feasible network.
        for r in rows:
            if r["role"] != "Hold out":
                continue
            model.objective = model.reactions.get_by_id(r["reaction"])
            endpoints = []
            for direction in ("min", "max"):
                model.objective_direction = direction
                state, value = solve(model)
                if state == "unbounded":
                    value = -math.inf if direction == "min" else math.inf
                elif value is None:
                    raise ValueError(f"Could not evaluate {r['reaction']}: {state}.")
                endpoints.append(value * r["factor"])
            low, high = sorted(endpoints)
            epsilon = model.tolerance * abs(r["factor"])
            overlap = low <= r["rate"] + r["tolerance"] + epsilon and high >= r["rate"] - r["tolerance"] - epsilon
            checks.append(dict(signal=r["signal"], feasible_lower=low, feasible_upper=high, overlap=overlap))
    return baseline, objective, checks


def export_model(doc, model, rows, expected):
    """Change bound references in a clone, preserving shared parameters and annotations."""
    copy = doc.clone()
    net = copy.getModel()
    for row in rows:
        if row["role"] != "Constrain":
            continue
        rxn = net.getReaction(row["reaction"])
        fbc = rxn.getPlugin("fbc")
        for side, getter, setter in (("lower", fbc.getLowerFluxBound, fbc.setLowerFluxBound),
                                     ("upper", fbc.getUpperFluxBound, fbc.setUpperFluxBound)):
            if row["old_" + side] == row["new_" + side]:
                continue
            root = f"cal_{rxn.getId()}_{side}"
            name, index = root, 1
            while net.getElementBySId(name) is not None:
                index += 1
                name = f"{root}_{index}"
            original = net.getParameter(getter())
            param = net.createParameter()
            param.setId(name)
            param.setConstant(True)
            if original.isSetUnits():
                param.setUnits(original.getUnits())
            param.setValue(row["new_" + side])
            if setter(name) != libsbml.LIBSBML_OPERATION_SUCCESS:
                raise ValueError("Could not write bound for " + rxn.getId())
    data = libsbml.writeSBMLToString(copy).encode()
    _, reloaded = read_model(data)
    changed = {r["reaction"]: (r["new_lower"], r["new_upper"]) for r in rows if r["role"] == "Constrain"}
    for reaction in model.reactions:
        target = changed.get(reaction.id, reaction.bounds)
        actual = reloaded.reactions.get_by_id(reaction.id).bounds
        if not all(math.isclose(x, y, abs_tol=1e-12) for x, y in zip(actual, target)):
            raise ValueError("Reloaded bounds differ for " + reaction.id)
    state, value = solve(reloaded)
    if state != "optimal" or value is None or not math.isclose(value, expected, abs_tol=1e-7, rel_tol=1e-7):
        raise ValueError("The reloaded model did not reproduce the fitted objective.")
    return data
