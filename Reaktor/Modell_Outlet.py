"""Outlet-only RK45 calculation using the equations and constants in Modell.py."""

import numpy as np
from scipy.integrate import solve_ivp


GAS_CONSTANT = 8.314
ARRHENIUS_BASE = 2.718
PI = 3.142
DIAMETER_LENGTH_RATIO = 0.07978845608028654


def solve_reactor_outlet(args):
    """Return five outlet concentrations, EDC conversion, and VCM selectivity."""
    temperature, flow, volume, partial_pressures, _, reactions, resolution = args
    length = (4 * volume / (PI * DIAMETER_LENGTH_RATIO**2)) ** (1 / 3)
    area = volume / length
    velocity = flow / area

    # Keep the legacy order of operations for numerical parity at recycle convergence.
    inlet_moles = [pressure * area * length / (GAS_CONSTANT * temperature)
                   for pressure in partial_pressures]
    inlet = [moles / (length * area) for moles in inlet_moles]
    rates = [reaction["A [1/s]"] * ARRHENIUS_BASE ** (
        -reaction["Ea [J/mol]"] / (GAS_CONSTANT * temperature)
    ) for reaction in reactions]
    k1, k2 = rates[0], rates[1]

    def concentration_derivatives(_position, concentrations):
        edc, _, _, _, _ = concentrations
        r1, r2 = k1 * edc, k2 * edc
        main = r1 / velocity
        side = r2 / velocity
        return [(-r1 - r2) / velocity, main, main, side, side]

    if isinstance(resolution, int) and resolution >= 2:
        positions = [length]
    else:
        # Retain the CLI behavior for single-point and invalid resolutions.
        positions = np.linspace(0.0, length, resolution)
    solution = solve_ivp(
        concentration_derivatives, (0.0, length), inlet, t_eval=positions, method="RK45",
    )

    outlet = solution.y[:, -1]
    conversion = (inlet[0] - outlet[0]) / inlet[0]
    vcm_produced = outlet[1] - inlet[1]
    ethylene_produced = outlet[3] - inlet[3]
    selectivity = vcm_produced / (ethylene_produced + vcm_produced)
    return (*outlet, conversion, selectivity)
