"""Fixed-R column simulation with the reactor model's line-based CLI interface."""

import argparse
from dataclasses import dataclass
import json
import math
import sys

from Kolonna_Design import (
    DELTA_H_VAP_EDC, DELTA_H_VAP_VCM, EDC_MOLAR_MASS, VCM_MOLAR_MASS,
    calculate_equilibrium, mass_to_mole_fraction, mixture_latent_heat,
    mixture_molar_mass, mole_to_mass_fraction,
)


# Legacy fixed-draw CLI array. Duty-controlled calls use named inputs.
PROGRAMMATIC_INPUTS = (
    "zF [móltört]", "zFtomegtort [tömegtört]", "p [Pa]", "q", "Elmfokozat", "Betap", "R",
    "DReq [kg/h]", "xDReq [tömegtört]", "F [kmol/h]", "F [kg/h]",
)
REBOILER_DUTY_INPUT = "Qreb [kW]"


class SimulationInputError(ValueError):
    pass


class InfeasibleCapacity(ValueError):
    pass


class InfeasibleFlows(ValueError):
    pass


class SimulationConvergenceError(ValueError):
    pass


@dataclass(frozen=True)
class ComponentProperties:
    vcm_molar_mass: float  # kg/kmol
    edc_molar_mass: float
    vcm_latent_heat: float  # kJ/mol
    edc_latent_heat: float

    def molar_mass(self, x):
        return mixture_molar_mass(x, self.vcm_molar_mass, self.edc_molar_mass)

    def mole_fraction(self, w):
        return mass_to_mole_fraction(w, self.vcm_molar_mass, self.edc_molar_mass)

    def mass_fraction(self, x):
        return mole_to_mass_fraction(x, self.vcm_molar_mass, self.edc_molar_mass)

    def latent_heat(self, x):
        return mixture_latent_heat(x, self.vcm_latent_heat, self.edc_latent_heat)


def _number(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise SimulationInputError(f"{name} must be a finite number.")
    return value


@dataclass(frozen=True)
class SimulationCase:
    F: float
    zF: float
    pressure: float
    q: float
    theoretical_stages: int  # Includes the equilibrium reboiler; no total condenser.
    feed_stage: int  # From the top, on the same theoretical-stage basis.
    distillate_kg_h: float | None
    required_mass_fraction: float
    reflux: float  # Fixed external reflux ratio, L/D.
    reboiler_duty_kW: float | None = None

    @classmethod
    def from_parameters(cls, parameters, properties):
        if isinstance(parameters, list):
            if len(parameters) != len(PROGRAMMATIC_INPUTS):
                raise SimulationInputError(
                    "Simulation expects an 11-value array: " + ", ".join(PROGRAMMATIC_INPUTS)
                )
            parameters = dict(zip(PROGRAMMATIC_INPUTS, parameters))
        if not isinstance(parameters, dict):
            raise SimulationInputError("Simulation inputs must be a JSON object or an 11-value array.")
        try:
            zF = parameters.get("zF [móltört]")
            if zF is None:
                wF = _number("zFtomegtort [tömegtört]", parameters.get("zFtomegtort [tömegtört]"))
                if not 0 <= wF <= 1:
                    raise SimulationInputError("zFtomegtort [tömegtört] must be a mass fraction in [0, 1].")
                zF = properties.mole_fraction(wF)
            zF = _number("zF [móltört]", zF)
            if not 0 <= zF <= 1:
                raise SimulationInputError("zF [móltört] must be a mole fraction in [0, 1].")
            F = parameters.get("F [kmol/h]")
            if F is None:
                F = _number("F [kg/h]", parameters.get("F [kg/h]")) / properties.molar_mass(zF)
            case = cls(
                F=F, zF=zF, pressure=parameters["p [Pa]"], q=parameters["q"],
                theoretical_stages=parameters["Elmfokozat"], feed_stage=parameters["Betap"],
                distillate_kg_h=parameters.get("DReq [kg/h]"),
                required_mass_fraction=parameters["xDReq [tömegtört]"],
                reflux=parameters["R"],
                reboiler_duty_kW=parameters.get(REBOILER_DUTY_INPUT),
            )
        except KeyError as error:
            raise SimulationInputError(f"Missing simulation input: {error.args[0]}") from error
        case.validate(properties)
        return case

    def validate(self, properties):
        for name in ("F", "zF", "pressure", "q", "required_mass_fraction"):
            _number(name, getattr(self, name))
        if self.F <= 0 or self.pressure <= 0:
            raise SimulationInputError("Feed flow and pressure must be positive.")
        if not 0 <= self.zF <= 1 or not 0 <= self.required_mass_fraction <= 1:
            raise SimulationInputError("Feed and required product fractions must be in [0, 1].")
        for name in ("theoretical_stages", "feed_stage"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise SimulationInputError(f"{name} must be a positive integer.")
        if self.feed_stage > self.theoretical_stages:
            raise SimulationInputError("Betap cannot exceed Elmfokozat (reboiler included).")
        if _number("R", self.reflux) < 0:
            raise SimulationInputError("R must be nonnegative.")
        if (self.distillate_kg_h is None) == (self.reboiler_duty_kW is None):
            raise SimulationInputError(f"Specify exactly one of {REBOILER_DUTY_INPUT} and DReq [kg/h].")
        if self.reboiler_duty_kW is not None:
            if _number(REBOILER_DUTY_INPUT, self.reboiler_duty_kW) <= 0:
                raise SimulationInputError(f"{REBOILER_DUTY_INPUT} must be positive.")
        else:
            if _number("DReq [kg/h]", self.distillate_kg_h) <= 0:
                raise SimulationInputError("DReq [kg/h] must be positive.")
            if self.distillate_kg_h >= self.F * properties.molar_mass(self.zF):
                raise InfeasibleCapacity("DReq [kg/h] must be below feed mass flow to leave a bottoms stream.")


@dataclass
class OperatingPoint:
    R: float
    xD: float
    xW: float
    flows: dict
    stages: list
    feed_matching_residual: float


def rectifying_profile(case, equilibrium, xD):
    top = []
    y = xD
    for number in range(1, case.feed_stage + 1):
        x = equilibrium.x_at(y)
        top.append((number, x))
        y = (case.reflux * x + xD) / (case.reflux + 1)
    return top


def column_profiles(case, equilibrium, xD, xW, D, W):
    L, V = case.reflux * D, (case.reflux + 1) * D
    L_strip, V_strip = L + case.q * case.F, V - (1 - case.q) * case.F
    if L_strip <= 0 or V_strip <= 0:
        raise InfeasibleFlows("Nonpositive stripping flow at the trial operating point.")
    top = rectifying_profile(case, equilibrium, xD)
    bottom = [(case.theoretical_stages, xW)]
    x = xW
    for number in range(case.theoretical_stages - 1, case.feed_stage - 1, -1):
        x = (V_strip * equilibrium.y_at(x) + W * xW) / L_strip
        bottom.append((number, x))
    residual = top[-1][1] - bottom[-1][1]
    flows = dict(D=D, W=W, L=L, V=V, L_strip=L_strip, V_strip=V_strip)
    return residual, xD, flows, top[:-1] + list(reversed(bottom))


def operating_point(case, equilibrium, xW, profile_result):
    residual, xD, flows, profile = profile_result
    if abs(residual) > 1e-9:
        raise SimulationConvergenceError(f"Feed-stage matching residual is too large: {residual:g}.")
    stages = [dict(stage=n, is_feed_stage=n == case.feed_stage,
                   is_reboiler=n == case.theoretical_stages, x_VCM=x,
                   y_VCM=equilibrium.y_at(x), temperature_C=equilibrium.temperature_at(x))
              for n, x in profile]
    return OperatingPoint(case.reflux, xD, xW, flows, stages, residual)


def reboiler_duty(vapor_flow, xW, equilibrium, properties):
    return vapor_flow * 1000 / 3600 * properties.latent_heat(equilibrium.y_at(xW))


def rate_column(case, equilibrium, properties):
    """Find both outlet compositions at fixed mass draw, R, stages, and feed stage.

    Rectifying stages are stepped down from the condenser. Stripping stages
    are stepped up from the balanced bottoms stream. Their liquid compositions
    must coincide on the specified feed stage. No design calculation is used.
    """
    from scipy.optimize import brentq

    reflux = _number("R", case.reflux)
    if reflux < 0:
        raise SimulationInputError("R must be nonnegative.")
    feed_vcm_mass = case.F * case.zF * properties.vcm_molar_mass
    feed_edc_mass = case.F * (1 - case.zF) * properties.edc_molar_mass
    bottoms_mass = feed_vcm_mass + feed_edc_mass - case.distillate_kg_h
    lower = properties.mole_fraction(max(0.0, (feed_vcm_mass - case.distillate_kg_h) / bottoms_mass))
    upper = properties.mole_fraction(min(1.0, feed_vcm_mass / bottoms_mass))

    # Restrict trial compositions to positive internal flows, including q != 1.
    flow_tolerance = 1e-12 * case.F
    xD_upper = properties.mole_fraction(min(1.0, feed_vcm_mass / case.distillate_kg_h))
    D_upper = case.distillate_kg_h / properties.molar_mass(xD_upper)
    if ((reflux + 1) * D_upper - (1 - case.q) * case.F <= flow_tolerance
            or reflux * D_upper + case.q * case.F <= flow_tolerance):
        raise InfeasibleFlows("Reflux is too low for positive stripping liquid and vapor flows.")
    D_min = max(0.0, ((1 - case.q) * case.F + flow_tolerance) / (reflux + 1))
    if case.q <= 0:
        D_min = max(D_min, (-case.q * case.F + flow_tolerance) / reflux)
    if D_min > 0:
        xD_min = (properties.edc_molar_mass - case.distillate_kg_h / D_min) / (
            properties.edc_molar_mass - properties.vcm_molar_mass
        )
        if xD_min > 0:
            wW_max = (feed_vcm_mass - case.distillate_kg_h * properties.mass_fraction(xD_min)) / bottoms_mass
            upper = min(upper, properties.mole_fraction(min(1.0, max(0.0, wW_max))))

    def profiles(xW):
        # Solve in xW to avoid subtracting nearly equal component molar flows
        # when the bottoms contain only traces of VCM.
        wD = (feed_vcm_mass - bottoms_mass * properties.mass_fraction(xW)) / case.distillate_kg_h
        if not -1e-10 <= wD <= 1 + 1e-10:
            raise SimulationConvergenceError("Trial product composition left its material-balance bounds.")
        xD = properties.mole_fraction(min(1.0, max(0.0, wD)))
        D = case.distillate_kg_h / properties.molar_mass(xD)
        W = bottoms_mass / properties.molar_mass(xW)
        return column_profiles(case, equilibrium, xD, xW, D, W)

    low_residual, high_residual = profiles(lower)[0], profiles(upper)[0]
    if low_residual < -1e-12 or high_residual > 1e-12:
        raise InfeasibleFlows("No balanced column solution with positive internal flows at this reflux.")
    if lower == upper:
        xW = lower
    elif low_residual == 0:
        xW = lower
    elif high_residual == 0:
        xW = upper
    else:
        try:
            xW = brentq(lambda x: profiles(x)[0], lower, upper, xtol=1e-300, rtol=1e-14, maxiter=300)
        except (ValueError, RuntimeError) as error:
            raise SimulationConvergenceError(f"Column composition solve failed: {error}") from error
    return operating_point(case, equilibrium, xW, profiles(xW))


def rate_column_at_duty(case, equilibrium, properties):
    """Rate fixed R and reboiler duty by solving for the molar product draw."""
    from scipy.optimize import brentq

    # V_strip = (R + 1)D - (1 - q)F must be positive, with 0 < D < F.
    vapor_feed = (1 - case.q) * case.F
    min_draw = max(0.0, vapor_feed / (case.reflux + 1))
    if min_draw >= case.F:
        raise InfeasibleFlows("No distillate draw can leave positive stripping vapor and bottoms flows.")

    # At the low-draw limit either V_strip vanishes or all feed goes to bottoms.
    min_duty = reboiler_duty(max(0.0, -vapor_feed), case.zF, equilibrium, properties)
    # At D = F, xD = zF and the stripping line is the diagonal as W goes to zero.
    xW_limit = rectifying_profile(case, equilibrium, case.zF)[-1][1]
    for _ in range(case.theoretical_stages - case.feed_stage):
        xW_limit = equilibrium.x_at(xW_limit)
    max_duty = reboiler_duty((case.reflux + 1) * case.F - vapor_feed, xW_limit, equilibrium, properties)
    duty = case.reboiler_duty_kW
    if not min_duty < duty < max_duty:
        raise InfeasibleCapacity(
            f"{REBOILER_DUTY_INPUT} must be between {min_duty:.8g} and {max_duty:.8g} kW "
            "to leave positive distillate, bottoms, and stripping vapor flows."
        )

    def balanced_profiles(D):
        W = case.F - D
        if case.zF in (0, 1):
            return case.zF, column_profiles(case, equilibrium, case.zF, case.zF, D, W)
        # Solve in the smaller stream's composition to limit cancellation near either draw limit.
        solve_bottoms = W < D
        smaller, larger = (W, D) if solve_bottoms else (D, W)
        feed_vcm = case.F * case.zF
        lower = max(0.0, (feed_vcm - larger) / smaller)
        upper = min(1.0, feed_vcm / smaller)

        def profiles(x):
            other = min(1.0, max(0.0, (feed_vcm - smaller * x) / larger))
            xD, xW = (other, x) if solve_bottoms else (x, other)
            return xW, column_profiles(case, equilibrium, xD, xW, D, W)

        x = brentq(lambda x: profiles(x)[1][0], lower, upper, xtol=1e-300, rtol=1e-14, maxiter=300)
        return profiles(x)

    def duty_residual(D):
        if D == min_draw:
            return min_duty - duty
        if D == case.F:
            return max_duty - duty
        xW, (_, _, flows, _) = balanced_profiles(D)
        return reboiler_duty(flows["V_strip"], xW, equilibrium, properties) - duty

    try:
        D = brentq(duty_residual, min_draw, case.F, xtol=1e-14, rtol=1e-14)
        if not min_draw < D < case.F:
            raise SimulationConvergenceError("Distillate draw is too close to the feasible flow limit.")
        xW, profile_result = balanced_profiles(D)
    except (ValueError, RuntimeError) as error:
        raise SimulationConvergenceError(f"Duty-controlled column solve failed: {error}") from error
    point = operating_point(case, equilibrium, xW, profile_result)
    actual_duty = reboiler_duty(point.flows["V_strip"], point.xW, equilibrium, properties)
    if not math.isclose(actual_duty, duty, rel_tol=1e-9, abs_tol=1e-9):
        raise SimulationConvergenceError(f"Reboiler duty residual is too large: {actual_duty - duty:g} kW.")
    return point


def simulate_column(case, equilibrium, properties):
    """Predict the outlet streams at fixed reflux and one column operating input."""
    case.validate(properties)
    purity_tolerance = 1e-10
    if case.reboiler_duty_kW is None:
        point = rate_column(case, equilibrium, properties)
        reason = "Specified reflux evaluated at fixed distillate mass capacity."
    else:
        point = rate_column_at_duty(case, equilibrium, properties)
        reason = "Specified reflux evaluated at fixed reboiler duty."
    meets = properties.mass_fraction(point.xD) + purity_tolerance >= case.required_mass_fraction
    status = "ok" if meets else "off_spec"
    return simulation_output(case, point, equilibrium, properties, status, meets, reason)


def simulation_output(case, point, equilibrium, properties, status, meets, reason):
    def stream(flow, x):
        components = {
            "VCM": dict(flow_kmol_h=flow * x, flow_kg_h=flow * x * properties.vcm_molar_mass),
            "EDC": dict(flow_kmol_h=flow * (1 - x), flow_kg_h=flow * (1 - x) * properties.edc_molar_mass),
        }
        return dict(flow_kmol_h=flow, flow_kg_h=sum(c["flow_kg_h"] for c in components.values()),
                    VCM_mole_fraction=x, VCM_mass_fraction=properties.mass_fraction(x), components=components)

    flows = point.flows
    streams = dict(feed=stream(case.F, case.zF), distillate=stream(flows["D"], point.xD),
                   bottoms=stream(flows["W"], point.xW))
    balances = {}
    for name, unit in (("total_molar", "kmol_h"), ("total_mass", "kg_h")):
        balances[f"{name}_{unit}"] = (streams["feed"][f"flow_{unit}"]
            - streams["distillate"][f"flow_{unit}"] - streams["bottoms"][f"flow_{unit}"])
    for component in ("VCM", "EDC"):
        for unit in ("kmol_h", "kg_h"):
            balances[f"{component}_{unit}"] = (streams["feed"]["components"][component][f"flow_{unit}"]
                - streams["distillate"]["components"][component][f"flow_{unit}"]
                - streams["bottoms"]["components"][component][f"flow_{unit}"])
    stage_residuals = []
    stages = point.stages
    for j, stage in enumerate(stages):
        number, x, y = stage["stage"], stage["x_VCM"], stage["y_VCM"]
        liquid_in = flows["L"] * point.xD if j == 0 else (
            flows["L"] if number - 1 < case.feed_stage else flows["L_strip"]
        ) * stages[j - 1]["x_VCM"]
        vapor_in = 0.0 if j == len(stages) - 1 else (
            flows["V"] if number + 1 <= case.feed_stage else flows["V_strip"]
        ) * stages[j + 1]["y_VCM"]
        liquid_out = flows["W"] * x if stage["is_reboiler"] else (
            flows["L"] if number < case.feed_stage else flows["L_strip"]
        ) * x
        vapor_out = (flows["V"] if number <= case.feed_stage else flows["V_strip"]) * y
        feed = case.F * case.zF if stage["is_feed_stage"] else 0.0
        stage_residuals.append(liquid_in + vapor_in + feed - liquid_out - vapor_out)
    balances["maximum_stage_VCM_kmol_h"] = max(abs(r) for r in stage_residuals)
    balances["condenser_VCM_kmol_h"] = flows["V"] * (stages[0]["y_VCM"] - point.xD)
    balances["feed_matching_mole_fraction"] = point.feed_matching_residual
    if max(balances["maximum_stage_VCM_kmol_h"], abs(balances["condenser_VCM_kmol_h"])) > (
        1e-9 * max(case.F, flows["V"], flows["L_strip"])
    ):
        raise SimulationConvergenceError("Stage component balances did not converge.")
    duties = dict(condenser_duty_kW=flows["V"] * 1000 / 3600 * properties.latent_heat(point.xD),
                  reboiler_duty_kW=reboiler_duty(flows["V_strip"], point.xW, equilibrium, properties))
    specified_input = {"D_required_kg_h": case.distillate_kg_h} if case.reboiler_duty_kW is None else {
        "reboiler_duty_specified_kW": case.reboiler_duty_kW,
    }
    return dict(
        mode="simulation", status=status, converged=True, meets_purity=meets, reason=reason,
        column=dict(theoretical_stages=case.theoretical_stages,
                    theoretical_trays=case.theoretical_stages - 1,
                    feed_stage=case.feed_stage, pressure_Pa=case.pressure),
        operating=dict(R=point.R, control="fixed_reflux",
                       **specified_input,
                       purity_required_mass_fraction=case.required_mass_fraction,
                       purity_required_mole_fraction=properties.mole_fraction(case.required_mass_fraction),
                       purity_tolerance_mass_fraction=1e-10),
        streams=streams, internal_flows_kmol_h=flows, duties=duties,
        balance_residuals=balances, stage_profile=stages,
    )


def output_values(result):
    """D, W [kmol/h], xD, xW [VCM mass fraction, kg/kg], cooling, heating [kW], purity met."""
    return (
        result["streams"]["distillate"]["flow_kmol_h"],
        result["streams"]["bottoms"]["flow_kmol_h"],
        result["streams"]["distillate"]["VCM_mass_fraction"],
        result["streams"]["bottoms"]["VCM_mass_fraction"],
        result["duties"]["condenser_duty_kW"],
        result["duties"]["reboiler_duty_kW"],
        int(result["meets_purity"]),
    )


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="Run Flowsheet/Flowsheet.py to use Flowsheet_conf.json and the reactor outlet.",
    )
    parser.add_argument("--programmaticargs", type=json.loads, required=True)
    args = parser.parse_args(argv)
    properties = ComponentProperties(
        VCM_MOLAR_MASS, EDC_MOLAR_MASS, DELTA_H_VAP_VCM, DELTA_H_VAP_EDC,
    )
    try:
        case = SimulationCase.from_parameters(args.programmaticargs, properties)
        equilibrium = calculate_equilibrium(case.pressure, verbose=False)
        result = simulate_column(case, equilibrium, properties)
    except (ValueError, OSError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1

    for value in output_values(result):
        print(f"{value:.8g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
