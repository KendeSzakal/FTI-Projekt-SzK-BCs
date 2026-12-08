"""Run: python Optim/Reaktor_Optim.py [--output path.json]
Close the recycle with a material-balance splitter, then design a column at RM times its minimum reflux ratio. Minimize
annual fresh-feed, reactor heating, and column utility costs.
With kolonna pontos enabled, rate each feasible column at the specified product draw, score its rated duties,
and save the run in Results Pontos/Results_N.json. In estimated mode, save the run in Results/Results_N.json
and rate the winner for export. Update both types of runs after each start.
The seed is chosen randomly unless search.seed is set to an integer.
"""

import argparse
from collections import Counter, deque
from datetime import timedelta
from functools import lru_cache
import json
import math
from pathlib import Path
from secrets import randbelow
import sys
from tempfile import NamedTemporaryFile
from time import monotonic

import numpy as np
from scipy.optimize import differential_evolution


PROJECT_DIR = Path(__file__).resolve().parents[1]
if not __package__:
    sys.path.insert(0, str(PROJECT_DIR))
sys.path.insert(0, str(PROJECT_DIR / "McCabe-Thiele"))

from Flowsheet.Flowsheet import estimate_operating_cost, simulate_flowsheet
from Kolonna_Design import (
    DELTA_H_VAP_EDC, DELTA_H_VAP_VCM, EDC_MOLAR_MASS, VCM_MOLAR_MASS, calculate_equilibrium,
)
from Kolonna_Design_Pull import DesignInputs, design_column
from Kolonna_Modell import ComponentProperties, SimulationCase, simulate_column
from Reaktor.Modell_Outlet import solve_reactor_outlet


# 1. Decision variables, fixed inputs and economic objective
CONFIG = Path(__file__).with_name("Reaktor_Optim_conf.json")
RESULTS_DIR = Path(__file__).with_name("Results")
RATED_RESULTS_DIR = Path(__file__).with_name("Results Pontos")

# Reactor bounds
FREE_BOUNDS = {
    "T [K]": (700, 800),
    "Vrea [m3]": (0.08, 470),
    "Fmakeup [kg/h]": (9_875, 36_600),
    "recirk arany [tömegtört]": (0.5, 1.0),
}
UNITS = {"T [K]": "K", "Vrea [m3]": "m3",
         "Fmakeup [kg/h]": "kg/h", "recirk arany [tömegtört]": "tömegtört"}
COST_FIELD = "cost_EUR_per_year"
# Saved candidate from Results Pontos/Results_2.json.
REFERENCE_POINT = {
    "T [K]": 700.1297472673,
    "Vrea [m3]": 18.504477857992164,
    "Fmakeup [kg/h]": 9910.5490168402,
    "recirk arany [tömegtört]": 0.9287914761027249
}

# 2. Evaluate one candidate and read its constraints and objective
def economic_value(result):
    value = result.get(COST_FIELD)
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise RuntimeError(f"A feasible flowsheet point must return a finite {COST_FIELD} in EUR/year.")
    return value


def evaluate_case(inputs, equilibrium, *, use_rated_duties=False, reactor_worker=None):
    """Score a splitter-mode flowsheet point with estimated or rated column duties."""
    result = simulate_flowsheet(
        report_iterations=False, parameters=inputs, reactor_worker=reactor_worker,
        reactor_outlet=solve_reactor_outlet if reactor_worker is None else None,
    )
    if not result["feasible"]:
        return result

    feed = result["intermediate_streams"]["column_feed"]
    column_inputs = DesignInputs(
        F=feed["flow_kg_h"], xF=feed["zF"], D=inputs["DReq [kg/h]"],
        xD=inputs["xDReq [tömegtört]"], p=inputs["p [Pa]"], q=inputs["q"],
        RM=inputs["RM"],
    )
    try:
        design, _ = design_column(column_inputs, equilibrium=equilibrium)
    except ValueError as error:
        return result | {
            "feasible": False, "status": "column_design_failed", "error": str(error), COST_FIELD: None,
        }

    result["column_design"] = {
        "pressure_Pa": column_inputs.p,
        "q": column_inputs.q,
        "reflux_multiplier": column_inputs.RM,
        "minimum_reflux_ratio": design.R_min,
        "reflux_ratio": design.R,
        "theoretical_stages": design.theoretical_stages,
        "feed_stage": design.feed_stage,
        "duties": design.duties,
    }
    duties = design.duties
    if use_rated_duties:
        rating = rate_column_design(inputs, result, equilibrium)
        result["column_rating"] = rating
        if rating["status"] == "failed":
            return result | {
                "feasible": False, "status": "column_rating_failed", "error": rating["error"], COST_FIELD: None,
            }
        meets_purity = rating["status"] == "ok"
        result["constraints_met"]["product_purity"] = meets_purity
        result["constraint_margins"]["product_purity"] = rating["distillate_VCM_mass_fraction"] - column_inputs.xD
        if not meets_purity:
            return result | {
                "feasible": False, "status": "column_off_spec", COST_FIELD: None,
                "error": "Rated column product does not meet the required purity at the specified draw.",
            }
        duties = rating["duties"]
    costs = estimate_operating_cost(
        result["fresh_feed"]["flow_kg_h"], result["reactor_heating_duty_kW"],
        duties["reboiler_duty_kW"], duties["condenser_duty_kW"],
        cost_basis=inputs, include_column=True,
    )
    return result | {
        COST_FIELD: costs["total"],
        "operating_cost_breakdown_EUR_per_year": costs,
    }


def rate_column_design(inputs, result, equilibrium):
    """Rate the whole-stage design at the splitter's converged feed and product draw."""
    feed = result["intermediate_streams"]["column_feed"]
    design = result["column_design"]
    properties = ComponentProperties(VCM_MOLAR_MASS, EDC_MOLAR_MASS, DELTA_H_VAP_VCM, DELTA_H_VAP_EDC)
    case = SimulationCase(
        F=feed["flow_kg_h"] / properties.molar_mass(feed["zF"]), zF=feed["zF"],
        pressure=design["pressure_Pa"], q=design["q"],
        theoretical_stages=design["theoretical_stages"], feed_stage=design["feed_stage"],
        distillate_kg_h=inputs["DReq [kg/h]"], required_mass_fraction=inputs["xDReq [tömegtört]"],
        reflux=design["reflux_ratio"],
    )
    try:
        rating = simulate_column(case, equilibrium, properties)
    except ValueError as error:
        return {"status": "failed", "error": str(error)}
    return {
        "status": rating["status"],
        "duties": rating["duties"],
        "distillate_VCM_mass_fraction": rating["streams"]["distillate"]["VCM_mass_fraction"],
    }


# 3. Normalized, bounded multi-start search
def multistart_search(objective, bounds, reference, *, start_count, population_factor,
                      max_generations, relative_tolerance, seed, integrality=None):
    """Yield each bounded search. SciPy scales its population to the unit interval."""
    for name, value, minimum in (
        ("start_count", start_count, 1),
        ("population_factor", population_factor, 1),
        ("max_generations", max_generations, 0),
        ("seed", seed, 0),
    ):
        if type(value) is not int or value < minimum:
            raise ValueError(f"search.{name} must be an integer >= {minimum}.")
    if (isinstance(relative_tolerance, bool) or not isinstance(relative_tolerance, (int, float))
            or not math.isfinite(relative_tolerance) or relative_tolerance < 0):
        raise ValueError("search.relative_tolerance must be finite and nonnegative.")

    low, high = np.asarray(bounds, dtype=float).T
    rng = np.random.default_rng(seed)
    starts = [np.clip(reference, low, high), *rng.uniform(low, high, size=(start_count - 1, len(low)))]
    completed_evaluations = 0
    best_cost = math.inf
    for start_number, start in enumerate(starts, 1):
        if integrality is not None:
            start[integrality] = np.rint(start[integrality])
        evaluations = generation = 0
        timings = deque([(0, monotonic())], maxlen=6)

        def score(z):
            nonlocal evaluations, best_cost
            value = objective(z)
            evaluations += 1
            best_cost = min(best_cost, value)
            return value

        def report_generation(_x, _convergence):
            nonlocal generation
            generation += 1
            now = monotonic()
            # Count the initial population as one generation's worth of work.
            # SciPy can re-evaluate populations whose scores are all infinite.
            batches_completed = generation + 1
            timings.append((batches_completed, now))
            earlier_batches, earlier_time = timings[0]
            seconds_per_batch = (now - earlier_time) / (batches_completed - earlier_batches)
            remaining_batches = (start_count - start_number) * (max_generations + 1) + max_generations - generation
            eta = timedelta(seconds=round(remaining_batches * seconds_per_batch))
            best = f"{best_cost:,.2f} EUR/year" if math.isfinite(best_cost) else "none yet"
            print(f"Start {start_number}/{start_count}, generation {generation}/{max_generations} | "
                  f"{completed_evaluations + evaluations:,} evaluations | "
                  f"best feasible cost {best} | ETA {eta} at generation limit", flush=True)

        run = differential_evolution(
            score, bounds, x0=start, seed=seed + start_number - 1, integrality=integrality,
            popsize=population_factor, maxiter=max_generations, tol=relative_tolerance, polish=False,
            callback=report_generation,
        )
        completed_evaluations += run.nfev
        print(f"Start {start_number}: {run.message} ({run.nfev} evaluations)", flush=True)
        yield run


def optimize(config, output_path=None):
    use_rated_duties = config.get("kolonna pontos", False)
    if not isinstance(use_rated_duties, bool):
        raise ValueError('Optimizer setting "kolonna pontos" must be a JSON boolean.')
    results_dir = RATED_RESULTS_DIR if use_rated_duties else RESULTS_DIR
    search_settings = config["search"]
    if not isinstance(search_settings, dict):
        raise ValueError("search must be a JSON object.")
    start_count = search_settings["start_count"]
    if type(start_count) is not int or not 1 <= start_count <= 2**32:
        raise ValueError("search.start_count must be an integer between 1 and 2**32.")
    # SciPy's integer seed must fit in 32 bits for every start.
    max_seed = 2**32 - start_count
    seed = search_settings.get("seed")
    if seed is None:
        seed = randbelow(max_seed + 1)
    elif type(seed) is not int or not 0 <= seed <= max_seed:
        raise ValueError(f"search.seed must be null or an integer between 0 and {max_seed}.")
    search_settings = search_settings | {"seed": seed}

    if output_path is not None:
        output_path = Path(output_path)
        resolved_output = output_path.resolve()
        if any(resolved_output.is_relative_to(directory.resolve()) for directory in (RESULTS_DIR, RATED_RESULTS_DIR)):
            raise ValueError("Use --output outside Results and Results Pontos, which store numbered runs.")

    base = {key: value for key, value in config.items() if key not in ("search", "kolonna pontos")}
    # Use the flowsheet's target names so the saved inputs can also be replayed.
    for design_key, flowsheet_key in (("D [kg/h]", "DReq [kg/h]"),
                                     ("xD [tömegtört]", "xDReq [tömegtört]")):
        if design_key in base:
            base[flowsheet_key] = base.pop(design_key)
    # Both objective modes close the recycle with the splitter.
    base.update({"kolonna pontos": False, "file": False})
    handoff = {"search": search_settings, "kolonna pontos": use_rated_duties,
               "starts_completed": 0, "starts_total": start_count,
               "starts_agree": None}
    result_path = create_result_file(results_dir, handoff)
    print(f"Search seed: {seed}. Recording run in {result_path}", flush=True)
    # The VLE curve depends on the fixed column pressure, so all cases reuse it.
    equilibrium = calculate_equilibrium(base["p [Pa]"], verbose=False)
    keys = list(FREE_BOUNDS)
    lower, upper = np.array(list(FREE_BOUNDS.values()), dtype=float).T
    span = upper - lower
    reference = np.array([REFERENCE_POINT[key] for key in keys])
    first_start = (reference - lower) / span
    rejected = Counter()
    rejection_examples = {}

    def inputs_for(z):
        physical = (lower + np.asarray(z) * span).tolist()
        return base | dict(zip(keys, physical))

    # Keep rated scores for the entire run so repeat visits and exports reuse the same rating.
    @lru_cache(maxsize=None if use_rated_duties else 128)
    def evaluate(z):
        result = evaluate_case(inputs_for(z), equilibrium, use_rated_duties=use_rated_duties)
        if not result["feasible"]:
            return {key: result[key] for key in ("feasible", "status", "constraints_met", "error")}
        summary = {key: result[key] for key in (
            "feasible", "constraints_met", "constraint_margins", "column_design",
            "operating_cost_breakdown_EUR_per_year", COST_FIELD,
        )}
        summary["intermediate_streams"] = {"column_feed": result["intermediate_streams"]["column_feed"]}
        if use_rated_duties:
            summary["column_rating"] = result["column_rating"]
        return summary

    def objective(z):
        result = evaluate(tuple(z))
        if not result["feasible"]:
            failed = [name for name, met in result["constraints_met"].items() if not met]
            rejection = (result["status"], ", ".join(failed))
            rejected[rejection] += 1
            rejection_examples.setdefault(rejection, result.get("error"))
            return math.inf
        return economic_value(result)

    # Failed recycle solves, column designs and required column ratings are infeasible.
    # A population search can explore across infeasible regions without derivatives.
    runs = []
    best = best_result = None
    search = multistart_search(objective, [(0, 1)] * len(keys), first_start, **search_settings)
    for starts_completed, run in enumerate(search, 1):
        if math.isfinite(run.fun):
            result = evaluate(tuple(run.x))
            physical = inputs_for(run.x)
            best_inputs = {key: physical[key] for key in keys}
            print(f"  {COST_FIELD} = {economic_value(result):.8g}; "
                  f"inputs = {best_inputs}", flush=True)
            runs.append(run)
            if best is None or run.fun < best.fun:
                best, best_result = run, result
                handoff.update(handoff_result(physical, result))
        handoff["starts_completed"] = starts_completed
        write_result(result_path, handoff)
        print(f"Saved progress after start {starts_completed} to {result_path}", flush=True)
    for (status, failed), count in rejected.items():
        print(f"Rejected evaluations: {count} ({status}; failed checks: {failed or 'none reported'})")
        example = rejection_examples[status, failed]
        if example:
            print(f"  Example: {example}")
    if best is None:
        handoff["starts_agree"] = False
        write_result(result_path, handoff)
        print("No feasible operating point found.")
        return 1

    result = best_result
    agreement = (len(runs) == start_count and all(
        run.success and np.max(np.abs(run.x - best.x)) <= 1e-3 for run in runs))
    print(f"All starts converged within 0.001 of the same normalized point: {agreement}")
    print(f"Best feasible {COST_FIELD} = {economic_value(result):.8g} EUR/year")
    costs = result["operating_cost_breakdown_EUR_per_year"]
    utility_basis = "Rated" if use_rated_duties else "Estimated"
    print(f"{utility_basis} column utilities: reboiler {costs['reboiler_heating']:.8g}, "
          f"condenser {costs['condenser_cooling']:.8g} EUR/year")
    print(f"Fixed reactor pressure: {base['P [Pa]']:g} Pa")
    print(f"Fixed column pressure: {base['p [Pa]']:g} Pa")
    print(f"{'Input':<17} {'Unit':<8} {'Lower':>12} {'Reference':>12} {'Best':>12} {'Upper':>12}")
    optimum = inputs_for(best.x)
    active = []
    for key, (low, high) in FREE_BOUNDS.items():
        unit = UNITS[key]
        name = key.rsplit(" [", 1)[0]
        print(f"{name:<17} {unit:<8} {low:12.7g} {REFERENCE_POINT[key]:12.7g} {optimum[key]:12.7g} {high:12.7g}")
    for key, z in zip(keys, best.x):
        if z <= 1e-4 or z >= 1 - 1e-4:
            active.append(f"{key} ({'lower' if z <= 1e-4 else 'upper'} bound)")
    margins = result.get("constraint_margins", {})
    # The splitter fixes product purity by construction in estimated mode.
    active.extend(key for key, slack in margins.items()
                  if (use_rated_duties or key != "product_purity") and slack is not None and abs(slack) <= 1e-6)
    if result["constraints_met"].get("nominal_capacity"):
        active.append("nominal_capacity (equality)")
    print("Active bounds and constraints:", ", ".join(active) or "none identified")
    for key in result["constraints_met"]:
        if margins.get(key) is None and key != "nominal_capacity":
            print(f"  {key}: only a pass/fail flag is available; activity is unknown.")
    feed = result["intermediate_streams"]["column_feed"]
    rating = result["column_rating"] if use_rated_duties else rate_column_design(optimum, result, equilibrium)
    handoff["column_rating"] = rating
    if rating["status"] == "failed":
        print(f"Winning column rating failed: {rating['error']}", file=sys.stderr)
    else:
        print(f"Rated reboiler duty = {rating['duties']['reboiler_duty_kW']:.12g} kW; "
              f"product purity = {rating['distillate_VCM_mass_fraction']:.8%} ({rating['status']})")
    handoff["starts_agree"] = agreement
    write_result(result_path, handoff)
    print(f"Column feed: {feed['flow_kg_h']:.8g} kg/h, zVCM = {feed['zF']:.8g} mol/mol. Saved {result_path}")
    if output_path is not None:
        write_result(output_path, handoff)
        print(f"Exported {output_path}")
    return 0 if agreement and rating["status"] != "failed" else 1


def handoff_result(inputs, result):
    handoff = {
        "flowsheet_inputs": inputs,
        "column_feed": result["intermediate_streams"]["column_feed"],
        "reactor_bounds": FREE_BOUNDS,
        "reactor_objective": {"field": COST_FIELD, "direction": "min", "EUR_per_year": economic_value(result)},
        "column_design": result["column_design"],
        "operating_cost_breakdown_EUR_per_year": result["operating_cost_breakdown_EUR_per_year"],
    }
    if "column_rating" in result:
        handoff["column_rating"] = result["column_rating"]
    return handoff


def create_result_file(results_dir, handoff):
    results_dir.mkdir(parents=True, exist_ok=True)
    suffixes = (path.stem.removeprefix("Results_") for path in results_dir.glob("Results_*.json"))
    number = max((int(suffix) for suffix in suffixes if suffix.isdecimal()), default=0) + 1
    payload = json.dumps(handoff, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    while True:
        path = results_dir / f"Results_{number}.json"
        try:
            stream = path.open("x", encoding="utf-8")
        except FileExistsError:
            number += 1
            continue
        with stream:
            stream.write(payload)
        return path


def write_result(output_path, handoff):
    # Publish a complete handoff even if another process is reading the previous one.
    payload = json.dumps(handoff, ensure_ascii=False, indent=2, allow_nan=False)
    tmp = NamedTemporaryFile(mode="w", encoding="utf-8", dir=output_path.parent, delete=False)
    temp_path = Path(tmp.name)
    try:
        with tmp:
            tmp.write(payload + "\n")
        temp_path.replace(output_path)
    finally:
        temp_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Also export the finished feasible result to this path.")
    args = parser.parse_args()
    try:
        config = json.loads(CONFIG.read_text(encoding="utf-8"))
        if not isinstance(config, dict):
            raise ValueError("optimizer config must be a JSON object.")
        return optimize(config, args.output)
    except (KeyError, TypeError, RuntimeError, ValueError, OSError) as error:
        print(f"Optimization stopped: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
