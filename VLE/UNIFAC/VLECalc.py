"""Binary T-x-y CSV for vinyl chloride (1) / ethylene dichloride (2).

Original UNIFAC and vapor pressures come from thermo. The VLE approximation
is modified Raoult's law: P*y_i = x_i*gamma_i*Psat_i(T), with ideal vapor
and no Poynting correction. Suitable for low-pressure calculations.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

CAS = ["75-01-4", "107-06-2"]  # VCM, EDC; component order is fixed.


def temperatures(t_min=None, t_max=None, points=None, extra=()):
    """Select exactly points temperatures, reserving both bounds and extras."""
    values = list(extra)
    if not all(math.isfinite(t) for t in values):
        raise ValueError("temperatures must be finite")
    if any(v is not None for v in (t_min, t_max, points)):
        if any(v is None for v in (t_min, t_max, points)):
            raise ValueError("--t-min, --t-max and --points must be supplied together")
        if not all(math.isfinite(t) for t in (t_min, t_max)):
            raise ValueError("range endpoints must be finite")
        if points < 2 or t_min >= t_max:
            raise ValueError("the range requires t-min < t-max and points >= 2")
        required = set(values) | {t_min, t_max}
        if len(required) > points:
            raise ValueError(f"--points must be at least {len(required)} to include "
                             "both range endpoints and all specified temperatures")
        # Assign bounds directly to avoid floating-point drift at either edge.
        grid = {t_min, t_max}
        for i in range(1, points - 1):
            fraction = i / (points - 1)
            grid.add((1.0 - fraction) * t_min + fraction * t_max)
        if len(grid) != points:
            raise ValueError("range is too narrow for the requested number of distinct temperatures")
        for t in sorted(required - grid):
            nearest = min(grid - required, key=lambda candidate: (abs(candidate - t), candidate))
            grid.remove(nearest)
            grid.add(t)
        return sorted(grid)
    if not values:
        raise ValueError("supply a finite temperature range and/or --temperatures")
    return sorted(set(values))


class BinaryVLE:
    """Load thermo data once, then solve compositions at fixed T [K], P [Pa]."""

    def __init__(self):
        from scipy.optimize import brentq
        from thermo import ChemicalConstantsPackage
        from thermo.unifac import UFIP, UFSG, UNIFAC

        self._brentq = brentq
        self.constants, correlations = ChemicalConstantsPackage.from_IDs(CAS)
        groups = self.constants.UNIFAC_groups
        if any(not g for g in groups):
            raise ValueError("thermo has no original UNIFAC assignment for this pair")
        main_groups = {UFSG[s].main_group_id for g in groups for s in g}
        missing = [(m, n) for m in main_groups for n in main_groups
                   if m != n and n not in UFIP.get(m, {})]
        if missing:
            raise ValueError(f"missing original UNIFAC interactions: {missing}")
        self.activity = UNIFAC.from_subgroups(
            T=298.15, xs=[0.5, 0.5], chemgroups=groups,
            subgroups=UFSG, interaction_data=UFIP, version=0,
        )
        self.vapor_pressures = correlations.VaporPressures
        for vp in self.vapor_pressures:
            vp.extrapolation = None

    def solve(self, temperature_k, pressure_pa):
        """Return (x1, y1) roots; reject states outside this model's domain."""
        if not math.isfinite(pressure_pa) or pressure_pa <= 0:
            raise ValueError("pressure must be finite and positive (Pa)")
        if not math.isfinite(temperature_k) or temperature_k <= 0:
            raise ValueError("temperature must be finite and above absolute zero")
        if temperature_k >= min(self.constants.Tcs):
            raise ValueError("temperature reaches a component's critical temperature")
        psats = [vp.T_dependent_property(temperature_k) for vp in self.vapor_pressures]
        if any(p is None or not math.isfinite(p) or p <= 0 for p in psats):
            raise ValueError("vapor-pressure data unavailable at this temperature")
        activity = self.activity.to_T_xs(T=temperature_k, xs=[0.5, 0.5])

        def partial_pressures(x1):
            xs = [x1, 1.0 - x1]
            gammas = activity.to_T_xs(T=temperature_k, xs=xs).gammas()
            return [x * gamma * psat for x, gamma, psat in zip(xs, gammas, psats)]

        def residual(x1):
            value = sum(partial_pressures(x1)) / pressure_pa - 1.0
            if not math.isfinite(value):
                raise ValueError("nonfinite bubble-pressure residual")
            return value

        # A composition scan also finds separate branches if pressure is nonmonotone.
        grid = [i / 1000 for i in range(1001)]
        residuals = [residual(x) for x in grid]
        roots = [x for x, r in zip(grid, residuals) if abs(r) <= 1e-10]
        for a, b, fa, fb in zip(grid, grid[1:], residuals, residuals[1:]):
            if fa * fb < 0:
                roots.append(self._brentq(residual, a, b, xtol=1e-13, rtol=1e-13))
        unique = []
        for x1 in sorted(roots):
            if not unique or abs(x1 - unique[-1]) > 1e-8:
                unique.append(x1)
        if not unique:
            raise ValueError("no liquid-vapor equilibrium composition at this T and P")
        result = []
        for x1 in unique:
            p1, p2 = partial_pressures(x1)
            if abs((p1 + p2) / pressure_pa - 1.0) > 1e-8:
                raise ValueError("bubble-pressure solution failed its residual check")
            y1 = p1 / pressure_pa
            if not 0 <= y1 <= 1.0 + 1e-8:
                raise ValueError("calculated vapor fraction is outside [0, 1]")
            result.append((x1, min(y1, 1.0)))
        return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pressure", type=float, required=True, help="absolute pressure [Pa]")
    parser.add_argument("--t-min", type=float)
    parser.add_argument("--t-max", type=float)
    parser.add_argument("--points", type=int,
                        help="total temperature count, including both range endpoints and specified temperatures")
    parser.add_argument("--temperatures", nargs="+", type=float, default=[],
                        help="required temperatures counted within --points; also allowed without a range")
    parser.add_argument("--unit", choices=["C", "K"], default="C", help="input/output unit (default: C)")
    parser.add_argument("--output", type=Path, default=Path("vle.csv"), help="CSV path; - for stdout")
    parser.add_argument("--skip-invalid", action="store_true",
                        help="omit invalid/ambiguous temperatures with a warning (allows fewer output points)")
    args = parser.parse_args(argv)
    try:
        if not math.isfinite(args.pressure) or args.pressure <= 0:
            raise ValueError("pressure must be finite and positive (Pa)")
        selected = temperatures(args.t_min, args.t_max, args.points, args.temperatures)
        if any(t + (273.15 if args.unit == "C" else 0) <= 0 for t in selected):
            raise ValueError("temperatures must be above absolute zero")
        model = BinaryVLE()
        rows, failures = [], []
        for t in selected:
            try:
                kelvin = t + 273.15 if args.unit == "C" else t
                solutions = model.solve(kelvin, args.pressure)
                if len(solutions) != 1:
                    raise ValueError(f"expected one equilibrium composition, found {len(solutions)}; "
                                     "cannot output one datapoint for this temperature")
                x, y = solutions[0]
                rows.append((t, x, y))
            except (ValueError, ArithmeticError) as exc:
                failures.append(f"{t:g} {args.unit}: {exc}")
        if failures:
            for failure in failures:
                print(f"{'Warning' if args.skip_invalid else 'Error'}: {failure}", file=sys.stderr)
            if not args.skip_invalid:
                print("CSV not written. Use --skip-invalid to keep valid points.", file=sys.stderr)
                return 2
        if not rows:
            raise ValueError("no valid datapoints; CSV not written")
        output = sys.stdout if str(args.output) == "-" else args.output.open("w", newline="", encoding="utf-8")
        try:
            writer = csv.writer(output)
            writer.writerow([f"temperature_{args.unit}", "x1", "y1"])
            writer.writerows(rows)
        finally:
            if output is not sys.stdout:
                output.close()
        print(f"Wrote {len(rows)} datapoints to {args.output}", file=sys.stderr)
        return 0
    except ImportError as exc:
        requirements = Path(__file__).with_name("requirements.txt")
        parser.exit(2, f'Error: {exc}. Install dependencies with: python -m pip install -r "{requirements}"\n')
    except (ValueError, ArithmeticError, OSError) as exc:
        parser.exit(2, f"Error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
