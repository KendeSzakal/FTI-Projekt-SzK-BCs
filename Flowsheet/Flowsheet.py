import argparse
from contextlib import ExitStack
import json
import math
import subprocess
import sys
from pathlib import Path

if __package__:
    from .ModelWorker import ModelWorker, ModelWorkerError
else:
    from ModelWorker import ModelWorker, ModelWorkerError

FLOWSHEETFOLDER = Path(__file__).resolve().parent

SCRIPTREACTOR = FLOWSHEETFOLDER.parent / "Reaktor" / "Modell.py"
SCRIPTCOLUMN = FLOWSHEETFOLDER.parent / "McCabe-Thiele" / "Kolonna_Modell.py"
OUTPUTFILE = FLOWSHEETFOLDER / "Flowsheet_results.json"
CONFIG = FLOWSHEETFOLDER / "Flowsheet_conf.json"
R_GAS = 8.314

CONVERSION_GUESS = 0.90

# index sorban
M_EDC = 0.098959  # kg/mol, forrás: NIST
M_VCM = 0.062498
M_HCL = 0.036461
M_ETHYLENE = 0.0280532
M_CL2 = 0.070906

# Order matches Reaktor/Modell.py: A, B, C, D, E. Masses in kg/mol.
COMPONENTS = ("EDC", "VCM", "HCl", "ethylene", "Cl2")
MOLAR_MASSES = {
    "EDC": M_EDC,
    "VCM": M_VCM,
    "HCl": M_HCL,
    "ethylene": M_ETHYLENE,
    "Cl2": M_CL2,
}
DELTAH1 = 60.068 # kJ/mol
DELTAH2 = 182.839 # kJ/mol
COLUMN_COMPONENTS = COMPONENTS[:2]
BYPRODUCTS = COMPONENTS[2:]
STAGE_EFFICIENCY = 0.75
OPERATING_HOURS_PER_YEAR = 8_000
NOMINAL_CAPACITY_KG_H = 6_237.5
REBOILER_DUTY_INPUT = "Qreb [kW]"

def load_parameters():
    return json.loads(CONFIG.read_text(encoding="utf-8"))


def detailed_column_enabled(parameters):
    enabled = parameters.get("kolonna pontos", True)
    if isinstance(enabled, str) and enabled.strip().lower() in ("true", "false"):
        enabled = enabled.strip().lower() == "true"
    if not isinstance(enabled, bool):
        raise ValueError('"kolonna pontos" must be true or false (a JSON boolean or string).')
    return enabled


def estimate_initial_reactor_feed(fresh_feed, recycle, distillate, distillate_purity):
    """Estimate the first reactor inlet flow [kg/h] from the nominal product balance."""
    # Optim/Korlátok.xlsx, Tömegáram!B11:G12. At 100% selectivity, one mole
    # of converted EDC forms one mole of VCM, all assigned to the distillate.
    vcm_in_distillate = distillate * distillate_purity
    edc_inlet = (vcm_in_distillate / M_VCM) * M_EDC / CONVERSION_GUESS
    edc_in_distillate = distillate * (1 - distillate_purity)
    edc_in_bottoms = max(0.0, edc_inlet * (1 - CONVERSION_GUESS) - edc_in_distillate)
    return fresh_feed + recycle * edc_in_bottoms


class FlowsheetCase:
    """Keep each simulation's settings and mutable model arguments local to that case."""

    def __init__(self, parameters):
        self.parameters = parameters
        self.detailed_column = detailed_column_enabled(parameters)
        self.max_iterations = parameters["max iteraciok"]
        self.recycle = parameters["recirk arany [tömegtört]"]
        self.abs_tol = parameters["absz tolerancia [m3/h, Pa]"]
        self.rel_tol = parameters["relativ tolerancia"]
        self.fresh_feed = parameters["Fmakeup [kg/h]"]
        self.required_mass_fraction = parameters["xDReq [tömegtört]"]
        self.column_args = {}
        if self.detailed_column:
            self.nominal_capacity = NOMINAL_CAPACITY_KG_H
            duty = parameters.get(REBOILER_DUTY_INPUT)
            if isinstance(duty, bool) or not isinstance(duty, (int, float)) or not math.isfinite(duty) or duty <= 0:
                raise ValueError(f"Detailed column mode requires a finite, positive {REBOILER_DUTY_INPUT}.")
            settings = ("p [Pa]", "q", "Elmfokozat", "Betap", "R")
            self.column_args = {name: parameters.get(name) for name in settings}
            if any(value is None for value in self.column_args.values()):
                raise ValueError("Detailed column mode requires p [Pa], q, Elmfokozat, Betap, and R.")
            self.column_args.update({REBOILER_DUTY_INPUT: duty, "xDReq [tömegtört]": self.required_mass_fraction})
        else:
            self.nominal_capacity = parameters["DReq [kg/h]"]

        self.initial_flow = parameters["Fteljes tipp [kg/h]"]
        if self.initial_flow is None:
            if self.detailed_column:
                # Start from an EDC recycle balance at 50% single-pass conversion.
                self.initial_flow = self.fresh_feed / (1 - self.recycle * 0.5)
            else:
                self.initial_flow = estimate_initial_reactor_feed(
                    self.fresh_feed, self.recycle, self.nominal_capacity, self.required_mass_fraction,
                )
        self.reactor_args = [
            parameters["T [K]"],
            None,  # Inlet volumetric flow, calculated in m3/s.
            parameters["Vrea [m3]"],
            None,  # Inlet partial pressures, calculated in Pa.
            parameters["P [Pa]"],
            parameters["reakciok"],
            parameters["Reaktor felbontas RES"],
        ]


def RunRecycle(case, W, xW, verbose):
    """Mix pure EDC makeup with recycled bottoms; return PP [Pa], Vpont [m3/h].

    W is the bottoms mass flow [kg/h]; xW is its VCM mass fraction.
    """
    nEDC = (case.fresh_feed + case.recycle * W * (1 - xW)) / M_EDC  # mol/h
    nVCM = case.recycle * W * xW / M_VCM  # mol/h
    nTotal = nEDC + nVCM
    T = case.reactor_args[0]
    P = case.reactor_args[4]
    PP = [P * nEDC / nTotal, P * nVCM / nTotal, 0.0, 0.0, 0.0]
    Vpont = nTotal * R_GAS * T / P
    purge = W * (1 - case.recycle)
    if verbose:
        print("Purge [kg/h] PPbe [Pa], Vpont [m3/h]")
        print(purge)
        print(PP)
        print(Vpont)
    else:
        return [PP, Vpont]

def run_model(script, inputs, worker=None):
    if worker is not None:
        return worker.run(inputs)
    return subprocess.run(
        [sys.executable, str(script), "--programmaticargs", json.dumps(inputs)],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )


def RunReactor(case, PPbe, Vpont, verbose=False, *, worker=None, reactor_outlet=None):
    """Return zF and Fki, with outlet flows and single-pass selectivity in verbose mode."""
    reactorargs = case.reactor_args
    reactorargs[1] = Vpont / 3600
    reactorargs[3] = PPbe # a parciális nyomások a megadott össznyomásból számítottak, konstans a reaktor nyomása

    if reactor_outlet is None:
        result = run_model(SCRIPTREACTOR, reactorargs, worker)
        result.check_returncode()
        reaoutput = [float(line) for line in result.stdout.splitlines()]
    else:
        try:
            outlet = reactor_outlet(reactorargs)
        except Exception as error:
            # The CLI worker also reports reactor exceptions as model failures.
            raise ValueError(f"Reactor model failed: {error}") from error
        # Match the precision of the CLI for recycle convergence and feasibility.
        reaoutput = [float(f"{value:.8g}") for value in outlet]
    if len(reaoutput) != 7 or not all(math.isfinite(value) for value in reaoutput):
        raise ValueError("Reactor must return five finite concentrations followed by conversion and selectivity.")

    T = reactorargs[0]
    P = reactorargs[4]

    EDC = reaoutput[0]
    VCM = reaoutput[1]
    HCl = reaoutput[2]
    Ethylene = reaoutput[3]
    Cl2 = reaoutput[4]
    Ctotal = EDC + VCM + HCl + Ethylene + Cl2

    Conversion = reaoutput[5]
    Selectivity = reaoutput[6]

    if min(EDC, VCM, HCl, Ethylene, Cl2) < 0 or not (0 <= Conversion <= 1 and 0 <= Selectivity <= 1):
        raise ValueError("Reactor concentrations must be nonnegative; conversion and selectivity must be fractions in [0, 1].")
    if EDC + VCM <= 0:
        raise ValueError("Reactor outlet must contain a positive EDC/VCM concentration.")

    zF = VCM / (EDC + VCM)
    Vki = Vpont * Ctotal * R_GAS * T / P
    # HCl, ethylene és Cl2 nem megy a kolonnára
    Vki = Vki * (EDC + VCM) / Ctotal
    Mki = (1 - zF) * M_EDC + zF * M_VCM
    Fki = Vki * P / (R_GAS * T) * Mki

    if verbose:
        # Convert mol/m3 to kmol/h using the reactor's hourly inlet flow.
        outlet_flows = {
            "EDC": EDC * Vpont / 1000,
            "VCM": VCM * Vpont / 1000,
            "HCl": HCl * Vpont / 1000,
            "ethylene": Ethylene * Vpont / 1000,
            "Cl2": Cl2 * Vpont / 1000,
        }
        return {
            "zF": zF,
            "feed_kg_h": Fki,
            "component_flows_kmol_h": outlet_flows,
            "edc_conversion": Conversion,
            "vcm_selectivity_mol_per_mol": Selectivity,
        }
    return [zF, Fki]

def RunColumnSimplified(case, zF, Fkgh, verbose):
    """Assume the design separation; balance the residual EDC/VCM bottoms.

    zF is a VCM mole fraction, whereas xDReq and xW are mass fractions.
    Return W [kg/h], xW [kg/kg], or the original column reporting schema.
    No equilibrium, stage, reflux, or heat-duty calculation is performed.
    """
    D, xD = case.nominal_capacity, case.required_mass_fraction
    if not all(math.isfinite(value) for value in (zF, Fkgh, D, xD)):
        raise ValueError("Column feed and design targets must be finite.")
    if not (0 <= zF <= 1 and 0 <= xD <= 1):
        raise ValueError("zF and xDReq must be fractions in [0, 1].")
    if not 0 < D < Fkgh:
        raise ValueError("DReq [kg/h] must be positive and below feed mass flow to leave a bottoms stream.")

    feed_mass_fraction = zF * M_VCM / (zF * M_VCM + (1 - zF) * M_EDC)
    W = Fkgh - D
    bottoms_vcm = Fkgh * feed_mass_fraction - D * xD
    bottoms_edc = Fkgh * (1 - feed_mass_fraction) - D * (1 - xD)
    # Permit only floating-point roundoff at a zero-component boundary.
    mass_tolerance = 1e-12 * Fkgh
    if min(bottoms_vcm, bottoms_edc) < -mass_tolerance:
        raise ValueError("Column feed does not contain enough VCM or EDC to meet DReq and xDReq.")
    xW = min(1.0, max(0.0, bottoms_vcm / W))
    if verbose:
        # binary_stream expects kmol/h; the design and balances use kg/h.
        Dkmolh = D * (xD / M_VCM + (1 - xD) / M_EDC) / 1000
        Wkmolh = W * (xW / M_VCM + (1 - xW) / M_EDC) / 1000
        return {
            "distillate": binary_stream(Dkmolh, xD),
            "bottoms": binary_stream(Wkmolh, xW),
            "bottoms_VCM_mass_fraction": xW,
            "product_VCM_mass_fraction": xD,
            "cooling_duty_kW": None,
            "heating_duty_kW": None,
            "meets_purity": True,
        }
    return [W, xW]


def RunColumn(case, zF, Fkgh, verbose, *, worker=None):
    """Use kolonna pontos to select the detailed or simplified column model."""
    if not case.detailed_column:
        return RunColumnSimplified(case, zF, Fkgh, verbose)
    columnargs = case.column_args | {"zF [móltört]": zF, "F [kg/h]": Fkgh}
    result = run_model(SCRIPTCOLUMN, columnargs, worker)
    result.check_returncode()
    coloutput = [float(line) for line in result.stdout.splitlines()]
    if len(coloutput) != 7 or not all(math.isfinite(value) for value in coloutput):
        raise ValueError("Column must return seven finite output values.")
    D, W, xD, xW, cooling, heating, purity_met = coloutput
    if min(D, W, cooling, heating) < 0 or not (0 <= xD <= 1 and 0 <= xW <= 1) or purity_met not in (0, 1):
        raise ValueError("Column returned invalid flows, compositions, duties, or purity flag.")
    meets_purity = bool(purity_met)
    if verbose:
        return {
            "distillate": binary_stream(D, xD),
            "bottoms": binary_stream(W, xW),
            "bottoms_VCM_mass_fraction": xW,
            "product_VCM_mass_fraction": xD,
            "cooling_duty_kW": cooling,
            "heating_duty_kW": heating,
            "meets_purity": meets_purity,
        }
    if meets_purity:
        Wkgh = W * 1000 / (xW / M_VCM + (1 - xW) / M_EDC)
        return [Wkgh, xW]
    raise ValueError("does not meet purity standard")


def component_stream(component_flows):
    """Describe a stream using kmol/h and mole fractions; masses are kg/h."""
    total = sum(component_flows.values())
    return {
        "flow_kmol_h": total,
        "mole_fractions": {
            name: flow / total for name, flow in component_flows.items()
        } if total > 0 else {},
        "component_flows_kmol_h": dict(component_flows),
        "flow_kg_h": sum(flow * 1000 * MOLAR_MASSES[name] for name, flow in component_flows.items()),
    }


def binary_stream(flow, VCM_mass_fraction):
    """Convert the column's VCM mass fraction to the required mole fractions."""
    vcm_moles = VCM_mass_fraction / M_VCM
    edc_moles = (1 - VCM_mass_fraction) / M_EDC
    xVCM = vcm_moles / (vcm_moles + edc_moles)
    return component_stream({"EDC": flow * (1 - xVCM), "VCM": flow * xVCM})


def estimate_operating_cost(fresh_feed_kg_h, reactor_heat_kW, reboiler_heat_kW, cooling_kW,
                            *, cost_basis=None, include_column=None):
    """Price the flowsheet duties in EUR/year, including any separately designed column."""
    if cost_basis is None or include_column is None:
        defaults = load_parameters()
    if cost_basis is None:
        cost_basis = defaults
    if include_column is None:
        include_column = detailed_column_enabled(defaults)

    def utility_cost(duty_kW, price_EUR_per_GJ):
        # One kWh is 0.0036 GJ of delivered heating or cooling.
        return None if duty_kW is None else duty_kW * 0.0036 * price_EUR_per_GJ * OPERATING_HOURS_PER_YEAR

    costs = {
        "fresh_feed": fresh_feed_kg_h * cost_basis["friss EDC [EUR/kg]"] * OPERATING_HOURS_PER_YEAR,
        "reactor_heating": utility_cost(reactor_heat_kW, cost_basis["reaktor fűtőgáz [EUR/GJ]"]),
        "reboiler_heating": None,
        "condenser_cooling": None,
    }
    if include_column:
        costs["reboiler_heating"] = utility_cost(reboiler_heat_kW, cost_basis["kiforraló gőzára [EUR/GJ]"])
        costs["condenser_cooling"] = utility_cost(cooling_kW, cost_basis["kondenzátor hűtési díja [EUR/GJ]"])
        modeled_costs = costs.values()
    else:
        modeled_costs = (costs["fresh_feed"], costs["reactor_heating"])
    costs["total"] = sum(modeled_costs) if None not in modeled_costs else None
    return costs


def build_result(case, converged, iterations, status, reactor=None, column=None, error=None, streams=None):
    columnargs = case.column_args
    theoretical_stages = columnargs.get("Elmfokozat")
    theoretical_trays = theoretical_stages - 1 if theoretical_stages is not None else None
    fresh_feed = component_stream({"EDC": case.fresh_feed / M_EDC / 1000})
    waste = {name: None for name in (*BYPRODUCTS, "purge")}
    if reactor is not None:
        for name in BYPRODUCTS:
            waste[name] = component_stream({name: reactor["component_flows_kmol_h"][name]})
    if column is not None:
        waste["purge"] = component_stream({
            name: (1 - case.recycle) * flow
            for name, flow in column["bottoms"]["component_flows_kmol_h"].items()
        })

    balance = None
    if reactor is not None and column is not None:
        outlet_mass = column["distillate"]["flow_kg_h"] + sum(stream["flow_kg_h"] for stream in waste.values())
        residual = fresh_feed["flow_kg_h"] - outlet_mass
        relative_error = abs(residual) / fresh_feed["flow_kg_h"] if fresh_feed["flow_kg_h"] > 0 else None
        balance = {
            "inlet_kg_h": fresh_feed["flow_kg_h"],
            "outlet_kg_h": outlet_mass,
            "residual_kg_h": residual,
            "relative_error": relative_error,
            "tolerance": 0.01,
        }

    column_heating_kW = column["heating_duty_kW"] if column is not None else None
    column_cooling_kW = column["cooling_duty_kW"] if column is not None else None
    reactor_heating_kW = total_heating_kW = None
    if converged and reactor is not None:
        # Neither byproduct is recycled. Each mole of HCl tracks r1, each mole of ethylene r2.
        outlet = reactor["component_flows_kmol_h"]
        reactor_heating_kW = (outlet["HCl"] * DELTAH1 + outlet["ethylene"] * DELTAH2) * 1000 / 3600
        if column_heating_kW is not None:
            total_heating_kW = reactor_heating_kW + column_heating_kW

    costs = estimate_operating_cost(
        fresh_feed["flow_kg_h"], reactor_heating_kW, column_heating_kW, column_cooling_kW,
        cost_basis=case.parameters, include_column=case.detailed_column,
    ) if converged else None

    constraints = {
        "product_purity": column is not None and column["meets_purity"],
        "nominal_capacity": column is not None and math.isclose(
            column["distillate"]["flow_kg_h"], case.nominal_capacity, rel_tol=1e-6, abs_tol=1e-6,
        ),
        "mass_balance": converged and balance is not None and balance["relative_error"] is not None
        and balance["relative_error"] <= balance["tolerance"],
    }
    return {
        "converged": converged,
        "feasible": converged and all(constraints.values()),
        "iterations": iterations,
        "status": status,
        "error": error,
        "product": column["distillate"] if column is not None else None,
        "byproduct_and_waste_streams": waste,
        "fresh_feed": fresh_feed,
        "reactor_volume_m3": case.reactor_args[2],
        "theoretical_stages": theoretical_stages,
        "theoretical_trays": theoretical_trays,
        "real_trays": math.ceil(theoretical_trays / STAGE_EFFICIENCY) if theoretical_trays is not None else None,
        "feed_stage": columnargs.get("Betap"),
        "reflux_ratio": columnargs.get("R"),
        "heating_duty_kW": column_heating_kW,
        "reactor_heating_duty_kW": reactor_heating_kW,
        "total_heating_duty_kW": total_heating_kW,
        "cooling_duty_kW": column_cooling_kW,
        "operating_cost_breakdown_EUR_per_year": costs,
        "cost_EUR_per_year": costs["total"] if costs is not None else None,
        "constraints_met": constraints,
        # Dimensionless distance to each inequality limit, positive on the feasible side.
        "constraint_margins": {
            "product_purity": column["product_VCM_mass_fraction"] - case.required_mass_fraction if column else None,
            "mass_balance": 1 - balance["relative_error"] / balance["tolerance"]
            if balance and balance["relative_error"] is not None else None,
        },
        "mass_balance": balance,
        "intermediate_streams": streams,
    }


def simulate_flowsheet(report_iterations=True, *, parameters=None, reactor_worker=None, reactor_outlet=None):
    """Run a flowsheet case, optionally with a caller-owned reactor worker or outlet function."""
    case = FlowsheetCase(load_parameters() if parameters is None else parameters)
    reactor_args = case.reactor_args
    shared_reactor = reactor_worker is not None
    iteration = 0
    reactor_result = column_result = None
    streams = {}
    workers = ExitStack()
    try:
        if reactor_worker is None and reactor_outlet is None:
            reactor_worker = workers.enter_context(ModelWorker(SCRIPTREACTOR))
        column_worker = workers.enter_context(ModelWorker(SCRIPTCOLUMN)) if case.detailed_column else None
        # A teljes áram tippjét csak az első run használja, tiszta EDC-ként
        P = reactor_args[4]
        PPbe = [P, 0.0, 0.0, 0.0, 0.0]
        Vpont = (case.initial_flow / M_EDC) * R_GAS * reactor_args[0] / P

        for iteration in range(1, case.max_iterations + 1):
            reactor_result = column_result = None
            # Keep only the values passed between methods in this iteration.
            streams = {"reactor_inlet": {
                "partial_pressures_Pa": dict(zip(COMPONENTS, PPbe)),
                "volumetric_flow_m3_h": Vpont,
            }}
            reactor_result = RunReactor(case, PPbe, Vpont, verbose=True, worker=reactor_worker,
                                        reactor_outlet=reactor_outlet)
            streams["reactor_outlet"] = {
                "component_flows_kmol_h": reactor_result["component_flows_kmol_h"],
                "edc_conversion": reactor_result["edc_conversion"],
                "vcm_selectivity_mol_per_mol": reactor_result["vcm_selectivity_mol_per_mol"],
            }
            streams["column_feed"] = {"zF": reactor_result["zF"], "flow_kg_h": reactor_result["feed_kg_h"]}
            column_result = RunColumn(case, reactor_result["zF"], reactor_result["feed_kg_h"], verbose=True,
                                      worker=column_worker)
            streams["column_bottoms"] = column_result["bottoms"]
            W = column_result["bottoms"]["flow_kg_h"]
            xW = column_result["bottoms_VCM_mass_fraction"]
            next_PPbe, next_Vpont = RunRecycle(case, W, xW, verbose=False)
            streams["recycle_outlet"] = {
                "partial_pressures_Pa": dict(zip(COMPONENTS, next_PPbe)),
                "volumetric_flow_m3_h": next_Vpont,
            }

            current_state = [Vpont, *PPbe]
            next_state = [next_Vpont, *next_PPbe]
            if report_iterations:
                print(f"Recycle iteration {iteration} complete.", flush=True)
            if len(current_state) == len(next_state) and all(
                math.isfinite(current) and math.isfinite(next_value)
                and math.isclose(current, next_value, rel_tol=case.rel_tol, abs_tol=case.abs_tol)
                for current, next_value in zip(current_state, next_state)
            ):
                # A trial column rating still supplies the bottoms for the next recycle pass.
                if not column_result["meets_purity"]:
                    return build_result(case, True, iteration, "off_spec", reactor_result, column_result,
                                        "Distillate does not meet the required purity at recycle convergence.",
                                        streams=streams)
                return build_result(case, True, iteration, "converged", reactor_result, column_result, streams=streams)
            PPbe, Vpont = next_PPbe, next_Vpont
    except (ValueError, ArithmeticError, OSError, subprocess.CalledProcessError) as error:
        if shared_reactor and isinstance(error, ModelWorkerError):
            raise
        reason = error.stderr.strip() if isinstance(error, subprocess.CalledProcessError) and error.stderr else str(error)
        return build_result(case, False, iteration, "model_error", reactor_result, column_result, reason, streams=streams)
    finally:
        workers.close()

    return build_result(case, False, iteration, "iteration_limit", reactor_result, column_result,
                        "Maximum recycle iterations reached.", streams=streams)


def format_output(result, standard_out):
    """Select the assignment's JSON fields, or retain diagnostics when disabled."""
    if not standard_out:
        return result

    product = result["product"]
    return {
        "product": {
            key: product[key] for key in ("flow_kmol_h", "mole_fractions")
        } if product is not None else None,
        "byproduct_and_waste_streams": {
            name: {"flow_kmol_h": stream["flow_kmol_h"]} if stream is not None else None
            for name, stream in result["byproduct_and_waste_streams"].items()
        },
        "fresh_feed": {"flow_kmol_h": result["fresh_feed"]["flow_kmol_h"]},
        "reactor_volume_m3": result["reactor_volume_m3"],
        "theoretical_stages": result["theoretical_stages"],
        "real_trays": result["real_trays"],
        "feed_stage": result["feed_stage"],
        "reflux_ratio": result["reflux_ratio"],
        "heating_duty_kW": result["heating_duty_kW"],
        "cooling_duty_kW": result["cooling_duty_kW"],
        "cost_EUR_per_year": result["cost_EUR_per_year"],
        "constraints_met": result["constraints_met"],
    }


def main(output_file=OUTPUTFILE, *, parameters=None):
    parameters = load_parameters() if parameters is None else parameters
    write_file = parameters.get("file", True)
    if not isinstance(write_file, bool):
        raise ValueError('"file" must be a JSON boolean.')
    result = simulate_flowsheet(report_iterations=write_file, parameters=parameters)
    if not write_file:
        # An infeasible or nonconverged case is a valid reply to the optimizer.
        print(json.dumps(result, allow_nan=False))
        return 0
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open("w", encoding="utf-8") as stream:
        json.dump(format_output(result, parameters.get("standard out", True)),
                  stream, ensure_ascii=False, allow_nan=False, indent=2)
        stream.write("\n")
    if result["converged"]:
        print(f"Converged after {result['iterations']} iterations.")
    if result["status"] == "off_spec":
        print(result["error"], file=sys.stderr)
    return 0 if result["status"] == "converged" else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run the EDC/VCM flowsheet.")
    parser.add_argument("--programmaticargs", type=json.loads, metavar="JSON", default=argparse.SUPPRESS)
    args = parser.parse_args()
    parameters = getattr(args, "programmaticargs", None)
    if hasattr(args, "programmaticargs") and not isinstance(parameters, dict):
        parser.error("--programmaticargs expects a JSON object of flowsheet inputs.")
    sys.exit(main(parameters=parameters))
