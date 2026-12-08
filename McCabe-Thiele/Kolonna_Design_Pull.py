"""Design a VCM/EDC column for a specified distillate draw at R = RM * Rmin.

F and D are in kg/h. xF is the VCM mole fraction in the feed and xD is
the VCM mass fraction in the distillate. p is absolute pressure in Pa and
q is the feed thermal condition (1 for saturated liquid, 0 for saturated vapor).
"""

import argparse
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
import sys

from Kolonna_Design import (
    Case, DELTA_H_VAP_EDC, DELTA_H_VAP_VCM, EDC_MOLAR_MASS, STAGE_EFFICIENCY,
    VCM_MOLAR_MASS, calculate, calculate_equilibrium, export_result,
    mass_to_mole_fraction, minimum_reflux, mixture_molar_mass,
    mole_to_mass_fraction, plot_result,
)
from Kolonna_Modell import ComponentProperties, SimulationCase, simulate_column


@dataclass(frozen=True)
class DesignInputs:
    F: float   # kg/h
    xF: float  # mol/mol
    D: float   # kg/h
    xD: float  # kg/kg
    p: float   # Pa absolute
    q: float
    RM: float

    @classmethod
    def from_file(cls, path):
        with path.open(encoding="utf-8-sig") as stream:
            data = json.load(stream)
        if not isinstance(data, dict):
            raise ValueError("Expected a JSON object containing the seven design inputs.")
        try:
            return cls(F=data["F [kg/h]"], xF=data["xF [móltört]"],
                       D=data["D [kg/h]"], xD=data["xD [tömegtört]"],
                       p=data["p [Pa]"], q=data["q"], RM=data["RM"])
        except KeyError as error:
            raise ValueError(f"Missing design input {error.args[0]!r}.") from error

    def balanced_case(self):
        for name, value in vars(self).items():
            if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value):
                raise ValueError(f"{name} must be a finite number.")
        if not 0 < self.D < self.F:
            raise ValueError("Require 0 < D < F in kg/h to leave a positive bottoms flow.")
        if not (0 < self.xF < 1 and 0 < self.xD < 1):
            raise ValueError("xF (mol/mol) and xD (kg/kg) must both be strictly between 0 and 1.")
        if self.p <= 0 or self.RM < 0:
            raise ValueError("Pressure must be positive and RM must be nonnegative.")

        feed_mass_fraction = mole_to_mass_fraction(self.xF)
        if self.xD <= feed_mass_fraction:
            raise ValueError("The specified distillate must be richer in VCM than the feed.")
        bottoms_kg_h = self.F - self.D
        bottoms_vcm_kg_h = self.F * feed_mass_fraction - self.D * self.xD
        if bottoms_vcm_kg_h <= 0:
            raise ValueError("The specified D and xD must leave some VCM in the bottoms.")

        case = Case(F=self.F / mixture_molar_mass(self.xF), zF=self.xF,
                    xD=mass_to_mole_fraction(self.xD),
                    xW=mass_to_mole_fraction(bottoms_vcm_kg_h / bottoms_kg_h),
                    q=self.q, R=0.0)
        case.validate()
        return case


def design_column(inputs, *, max_stages=500, equilibrium=None):
    """Design a column, optionally reusing the equilibrium curve at inputs.p."""
    case = inputs.balanced_case()
    if equilibrium is None:
        equilibrium = calculate_equilibrium(inputs.p)
    r_min, _ = minimum_reflux(case, equilibrium)
    if r_min > 0 and inputs.RM <= 1:
        raise ValueError(f"Rmin = {r_min:.8g}. Use RM > 1 for a finite-stage design.")
    case.R = inputs.RM * r_min
    return calculate(case, equilibrium, max_stages), equilibrium


def achieved_product_streams(inputs, result, equilibrium):
    """Rate the whole-stage design at its operating reflux and specified mass draw."""
    case = SimulationCase(
        F=result.case.F, zF=inputs.xF, pressure=inputs.p, q=inputs.q,
        theoretical_stages=result.theoretical_stages, feed_stage=result.feed_stage,
        distillate_kg_h=inputs.D, required_mass_fraction=inputs.xD, reflux=result.R,
    )
    properties = ComponentProperties(VCM_MOLAR_MASS, EDC_MOLAR_MASS, DELTA_H_VAP_VCM, DELTA_H_VAP_EDC)
    return simulate_column(case, equilibrium, properties)["streams"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path(__file__).with_name("Kolonna_Design_Pull_conf.json"))
    parser.add_argument("--output", type=Path, help="Stage CSV path (default: results/design_pull.csv beside the config)")
    parser.add_argument("--max-stages", type=int, default=500, help="Maximum number of theoretical stages")
    plot = parser.add_mutually_exclusive_group()
    plot.add_argument("--show", action="store_true", help="Also display the saved McCabe-Thiele plot")
    plot.add_argument("--no-plot", action="store_true", help="Write only the CSV files")
    args = parser.parse_args()
    try:
        inputs = DesignInputs.from_file(args.config)
        result, equilibrium = design_column(inputs, max_stages=args.max_stages)
        streams = achieved_product_streams(inputs, result, equilibrium)
        bottoms_kg_h = inputs.F - inputs.D
        bottoms_mass_fraction = mole_to_mass_fraction(result.case.xW)
        output = args.output or args.config.parent / "results" / "design_pull.csv"
        stages, summary, diagram = export_result(output, result, equilibrium, inputs.p)
        with summary.open("a", newline="", encoding="utf-8") as stream:
            csv.writer(stream).writerows([
                ("F_kg_h", inputs.F, "feed mass flow, kg/h"),
                ("D_kg_h", inputs.D, "specified distillate mass flow, kg/h"),
                ("xD_mass_fraction", inputs.xD, "specified distillate VCM mass fraction"),
                ("W_kg_h", bottoms_kg_h, "balanced bottoms mass flow, kg/h"),
                ("xW_mass_fraction", bottoms_mass_fraction, "balanced bottoms VCM mass fraction"),
                ("RM", inputs.RM, "multiplier applied to minimum reflux"),
            ])
        print(f"Bottoms W = {bottoms_kg_h:.8g} kg/h ({result.lines.flows['W']:.8g} kmol/h)")
        print(f"Bottoms VCM design target = {result.case.xW:.8g} mol/mol ({bottoms_mass_fraction:.8g} kg/kg)")
        print(f"Design staircase (VCM mol/mol) starts at xD = {result.case.xD:.8g} "
              f"and ends at xW = {result.real_xW:.8g}")
        for label, stream in (("top (distillate)", streams["distillate"]), ("bottoms", streams["bottoms"])):
            print(f"Achieved {label} VCM = {stream['VCM_mole_fraction']:.8g} mol/mol "
                  f"({stream['VCM_mass_fraction']:.8g} kg/kg)")
        print(f"Rmin = {result.R_min:.8g}, RM = {inputs.RM:g}, operating R = {result.R:.8g}")
        print(f"Theoretical stages = {result.theoretical_stages} including the partial reboiler "
              f"(fractional estimate {result.fractional_theoretical_stages:.4f})")
        print(f"Theoretical trays = {result.theoretical_trays}, actual trays = {result.real_stages} "
              f"at {STAGE_EFFICIENCY:.0%} efficiency")
        print(f"Feed stage = {result.feed_stage} (theoretical, counted from the top)")
        print(f"Condenser cooling = {result.duties['condenser_duty_kW']:.6g} kW, "
              f"reboiler heating = {result.duties['reboiler_duty_kW']:.6g} kW")
        for path in (stages, summary, diagram):
            print(f"Saved {path.resolve()}")
        if not args.no_plot:
            plot_path = output.with_name(output.stem + "_plot.png")
            plot_result(plot_path, args.show, result, equilibrium)
            print(f"Saved {plot_path.resolve()}")
    except (ValueError, OSError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
