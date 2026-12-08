"""McCabe–Thiele-számítás belső, állandó nyomású VLE-modellel.

A beállításokat a Kolonna_conf.json tartalmazza. A VCM/EDC UNIFAC egyensúlyi
görbe minden futáskor a memóriában készül el.
"""

import csv
import argparse
import json
import math
from bisect import bisect_left
from dataclasses import dataclass
from pathlib import Path
import sys

# A teljes összetételi tartomány VLE-pontjainak száma.
VLE_POINTS = 1000

# A termodinamikai modell állandói.
CAS = ["75-01-4", "107-06-2"]  # VCM, EDC; a komponensek sorrendje rögzített.
STAGE_EFFICIENCY = 0.75
DELTA_H_VAP_VCM = 21.0  # kJ/mol; ideiglenes Wikipediaról
DELTA_H_VAP_EDC = 35.0 # kJ/mol; ideiglenes Wikipediaról
VCM_MOLAR_MASS = 62.498  # g/mol; NIST Chemistry WebBook, CAS 75-01-4.
EDC_MOLAR_MASS = 98.959  # g/mol; NIST Chemistry WebBook, CAS 107-06-2.


def mixture_molar_mass(mole_fraction, vcm_molar_mass=VCM_MOLAR_MASS, edc_molar_mass=EDC_MOLAR_MASS):
    """Binary VCM/EDC mixture molar mass [kg/kmol, numerically equal to g/mol]."""
    return mole_fraction * vcm_molar_mass + (1 - mole_fraction) * edc_molar_mass


def mass_to_mole_fraction(mass_fraction, vcm_molar_mass=VCM_MOLAR_MASS, edc_molar_mass=EDC_MOLAR_MASS):
    """Convert the VCM mass fraction to its mole fraction."""
    vcm_amount = mass_fraction / vcm_molar_mass
    edc_amount = (1 - mass_fraction) / edc_molar_mass
    return vcm_amount / (vcm_amount + edc_amount)


def mole_to_mass_fraction(mole_fraction, vcm_molar_mass=VCM_MOLAR_MASS, edc_molar_mass=EDC_MOLAR_MASS):
    """Convert the VCM mole fraction to its mass fraction."""
    return mole_fraction * vcm_molar_mass / mixture_molar_mass(
        mole_fraction, vcm_molar_mass, edc_molar_mass,
    )


def mixture_latent_heat(mole_fraction, vcm_latent_heat=DELTA_H_VAP_VCM, edc_latent_heat=DELTA_H_VAP_EDC):
    """Mole-fraction-weighted latent heat [kJ/mol], using the constant-heat model."""
    return mole_fraction * vcm_latent_heat + (1 - mole_fraction) * edc_latent_heat


#nem teljesen egyezik az eredetivel, hogy lefedje a szélső konentrációkat is
class BinaryVLE:
    """UNIFAC és módosított Raoult-törvény állandó nyomáson."""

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
        self.temperature_bounds = (
            max(vp.Tmin for vp in self.vapor_pressures),
            min(min(vp.Tmax for vp in self.vapor_pressures),
                math.nextafter(min(self.constants.Tcs), 0.0)),
        )
        if self.temperature_bounds[0] >= self.temperature_bounds[1]:
            raise ValueError("vapor-pressure correlations have no common subcritical temperature range")

    def solve_bubble(self, x1, pressure_pa):
        """Adott folyadékösszetétel és P [Pa] mellett (T [K], y1) értéket ad."""
        if not math.isfinite(pressure_pa) or pressure_pa <= 0:
            raise ValueError("pressure must be finite and positive (Pa)")
        if not math.isfinite(x1) or not 0 <= x1 <= 1:
            raise ValueError("liquid mole fraction must be finite and between 0 and 1")
        xs = [x1, 1.0 - x1]

        def partial_pressures(temperature_k):
            psats = [vp.T_dependent_property(temperature_k) for vp in self.vapor_pressures]
            if any(p is None or not math.isfinite(p) or p <= 0 for p in psats):
                raise ValueError("vapor-pressure data unavailable at this temperature")
            gammas = self.activity.to_T_xs(T=temperature_k, xs=xs).gammas()
            return [x * gamma * psat for x, gamma, psat in zip(xs, gammas, psats)]

        def residual(temperature_k):
            value = sum(partial_pressures(temperature_k)) / pressure_pa - 1.0
            if not math.isfinite(value):
                raise ValueError("nonfinite bubble-pressure residual")
            return value

        lower, upper = self.temperature_bounds
        if residual(lower) * residual(upper) > 0:
            raise ValueError(
                f"no bubble temperature for x1 = {x1:.8g} at {pressure_pa:g} Pa "
                f"within the common vapor-pressure correlation range "
                f"({lower - 273.15:.6g} to {upper - 273.15:.6g} C); "
                "pressure/composition is outside this model's supported range"
            )
        temperature_k = self._brentq(residual, lower, upper, xtol=1e-10, rtol=1e-13)
        p1, p2 = partial_pressures(temperature_k)
        if abs((p1 + p2) / pressure_pa - 1.0) > 1e-8:
            raise ValueError("bubble-temperature solution failed its pressure residual check")
        y1 = p1 / pressure_pa
        if not 0 <= y1 <= 1.0 + 1e-8:
            raise ValueError("calculated vapor fraction is outside [0, 1]")
        # A tiszta végpontokat is a telítési egyenletből számítjuk, nem extrapoláljuk.
        return temperature_k, x1 if x1 in (0.0, 1.0) else min(y1, 1.0)

@dataclass
class Case:
    zF: float  # A VCM móltörtje a betáplálásban.
    xD: float  # A desztillátum móltörtje.
    xW: float  # A fenéktermék móltörtje.
    q: float   # A betáplálás hőállapota; 1 = telített folyadék, 0 = telített gőz.
    R: float   # A refluxarány, L/D.
    F: float = 1.0  # A betáplálás moláris árama, kmol/h.

    def validate(self):
        if not all(math.isfinite(value) for value in vars(self).values()):
            raise ValueError("All case inputs must be finite numbers.")
        if not 0 < self.xW < self.zF < self.xD < 1:
            raise ValueError("Require 0 < xW < zF < xD < 1 (mole fractions).")
        if self.F <= 0:
            raise ValueError("F must be positive.")
        if self.R < 0:
            raise ValueError("R must be nonnegative.")


def interpolate(value, coordinates, values):
    if value < coordinates[0] - 1e-12 or value > coordinates[-1] + 1e-12:
        raise ValueError(
            f"VLE data do not cover composition {value:.8g} "
            f"(available: {coordinates[0]:.8g} to {coordinates[-1]:.8g}). "
            "Recalculate VLE data over the required liquid and vapor compositions."
        )
    value = min(max(value, coordinates[0]), coordinates[-1])
    index = max(1, bisect_left(coordinates, value))
    fraction = (value - coordinates[index - 1]) / (
        coordinates[index] - coordinates[index - 1]
    )
    return values[index - 1] + fraction * (values[index] - values[index - 1])


@dataclass
class Equilibrium:
    x: list[float]
    y: list[float]
    temperature_C: list[float] | None = None

    @classmethod
    def from_points(cls, points):
        """Ellenőrzi és rendezi a memóriában lévő (x1, y1, temperature_C) pontokat."""
        points = sorted(points, key=lambda point: point[0])
        for x, y, temperature in points:
            if not all(math.isfinite(v) and 0 <= v <= 1 for v in (x, y)):
                raise ValueError("VLE mole fractions must be finite and between 0 and 1.")
            if temperature is not None and not math.isfinite(temperature):
                raise ValueError("VLE temperatures must be finite.")
        if len(points) < 2:
            raise ValueError("Supply at least two VLE points.")
        for previous, current in zip(points, points[1:]):
            if current[0] <= previous[0] or current[1] <= previous[1]:
                raise ValueError(
                    "VLE x1 and y1 must both increase strictly after sorting by x1. "
                    "This calculator requires a single monotone equilibrium branch."
                )
        return cls(
            x=[point[0] for point in points],
            y=[point[1] for point in points],
            temperature_C=[point[2] for point in points] if all(p[2] is not None for p in points) else None,
        )

    def y_at(self, x):
        return interpolate(x, self.x, self.y)

    def x_at(self, y):
        return interpolate(y, self.y, self.x)

    def temperature_at(self, x):
        if self.temperature_C is None:
            return None
        return interpolate(x, self.x, self.temperature_C)


@dataclass
class Line:
    slope: float
    intercept: float

    def __call__(self, x):
        return self.slope * x + self.intercept


@dataclass
class OperatingLines:
    rectifying: Line
    stripping: Line
    feed_x: float
    feed_y: float
    flows: dict[str, float]

    def y_at(self, x):
        line = self.rectifying if x > self.feed_x else self.stripping
        return line(x)


def operating_lines(case, reflux):
    """Anyagmérlegek teljes kondenzátorral és állandó moláris áramokkal."""
    R = reflux
    D = case.F * (case.zF - case.xW) / (case.xD - case.xW)
    W = case.F - D
    L = R * D
    V = L + D
    L_strip = L + case.q * case.F
    V_strip = V - (1 - case.q) * case.F
    if V_strip <= 0 or L_strip <= 0:
        raise ValueError("R and q give nonpositive stripping flows; check q and the VLE data.")
    rectifying = Line(R / (R + 1), case.xD / (R + 1))
    stripping = Line(L_strip / V_strip, -W * case.xW / V_strip)
    feed_x = (rectifying.intercept - stripping.intercept) / (
        stripping.slope - rectifying.slope
    )
    return OperatingLines(
        rectifying, stripping, feed_x, rectifying(feed_x),
        dict(D=D, W=W, L=L, V=V, L_strip=L_strip, V_strip=V_strip),
    )


def estimate_duties(case, equilibrium, lines):
    """A fűtés és a hűtés is pozitív."""
    # A megadott fenékösszetételt használjuk, nem az utolsó lépés végpontját.
    reboiler_y1 = equilibrium.y_at(case.xW)
    condenser_latent_heat = mixture_latent_heat(case.xD)
    reboiler_latent_heat = mixture_latent_heat(reboiler_y1)
    kmol_per_hour_to_mol_per_second = 1000 / 3600
    return {
        "condenser_duty_kW": lines.flows["V"] * kmol_per_hour_to_mol_per_second * condenser_latent_heat,
        "reboiler_duty_kW": lines.flows["V_strip"] * kmol_per_hour_to_mol_per_second * reboiler_latent_heat,
        "reboiler_y1": reboiler_y1,
        "condenser_deltaH_vap_kJ_per_mol": condenser_latent_heat,
        "reboiler_deltaH_vap_kJ_per_mol": reboiler_latent_heat,
    }


def curve_coordinates(case, equilibrium):
    """A végpontokat is bevesszük a szakaszonként lineáris görbe vizsgálatához."""
    return [case.xW] + [x for x in equilibrium.x if case.xW < x < case.xD] + [case.xD]


def operating_gap(case, equilibrium, lines):
    """Az egyensúlyi görbe és az aktív munkavonal legkisebb függőleges távolsága."""
    coordinates = curve_coordinates(case, equilibrium)
    if case.xW < lines.feed_x < case.xD:
        coordinates.append(lines.feed_x)
    # Lineáris interpolációnál elegendő a VLE-csúcsokat és a munkavonalak
    # metszését ellenőrizni; ez a betáplálástól távoli becsípődést is felismeri.
    return min((equilibrium.y_at(x) - lines.y_at(x), x) for x in coordinates)


def minimum_reflux(case, equilibrium):
    """Felezéssel keresi a refluxarányt, ahol a munkavonal érinti a VLE-görbét."""
    D = case.F * (case.zF - case.xW) / (case.xD - case.xW)
    low = max(0.0, (1 - case.q) * case.F / D - 1)  # V_strip csak pozitív lehet.

    def gap_at(reflux):
        try:
            return operating_gap(case, equilibrium, operating_lines(case, reflux))
        except ValueError:
            return -math.inf, case.zF

    if gap_at(low)[0] > 0:
        return low, None  # Nincs becsípődés; a nulla reflux megvalósítható.
    high = max(1.0, low + 1.0)
    for _ in range(60):
        if gap_at(high)[0] > 0:
            break
        high *= 2
    else:
        raise ValueError("Could not find a feasible reflux ratio for this separation.")
    for _ in range(60):
        middle = (low + high) / 2
        if gap_at(middle)[0] > 0:
            high = middle
        else:
            low = middle
    _, pinch_x = gap_at(high)
    return high, (pinch_x, equilibrium.y_at(pinch_x))


@dataclass
class Stage:
    number: int
    section: str
    x_start: float
    y_equilibrium: float
    x_equilibrium: float
    temperature_C: float | None
    y_next: float | None
    fraction: float


@dataclass
class Result:
    case: Case
    lines: OperatingLines
    stages: list[Stage]
    feed_stage: int | None
    R_min: float
    R: float
    pinch: tuple[float, float] | None
    duties: dict[str, float]

    @property
    def theoretical_stages(self):
        return len(self.stages)

    @property
    def theoretical_trays(self):
        return self.theoretical_stages - 1  # A részleges kiforraló nélkül.

    @property
    def real_stages(self):
        return math.ceil(self.theoretical_trays / STAGE_EFFICIENCY)

    @property
    def fractional_theoretical_stages(self):
        return len(self.stages) - 1 + self.stages[-1].fraction

    @property
    def real_xW(self):
        """Az utolsó teljes grafikus fokozat folyadékoldali VCM-móltörtje."""
        return self.stages[-1].x_equilibrium


def calculate(case, equilibrium, max_stages=500):
    """Vízszintesen az egyensúlyig, majd függőlegesen a munkavonalig lép."""
    case.validate()
    if max_stages < 1:
        raise ValueError("max_stages must be positive.")
    for x in curve_coordinates(case, equilibrium):
        if equilibrium.y_at(x) <= x + 1e-12:
            raise ValueError(
                "Component 1 must be the more volatile component throughout xW to xD. "
                "The separation crosses a diagonal/azeotropic pinch or has reversed component order."
            )
    R_min, pinch = minimum_reflux(case, equilibrium)
    R = case.R
    lines = operating_lines(case, R)
    gap, _ = operating_gap(case, equilibrium, lines)
    # R = R_min = 0 is megengedett, ha a nulla refluxnál pozitív a távolság.
    if R < R_min or gap <= 1e-12:
        raise ValueError(f"R = {R:g} is at/below minimum reflux ({R_min:.8g}); check R and the VLE data.")

    stages = []
    feed_stage = None
    x_start = y = case.xD  # A teljes kondenzátor nem egyensúlyi fokozat.
    for number in range(1, max_stages + 1):
        x = equilibrium.x_at(y)
        if x >= x_start - 1e-12:
            raise ValueError("Stage stepping stalled at a pinch; check R and the VLE data.")
        section = "rectifying" if x > lines.feed_x else "stripping"
        if section == "stripping" and feed_stage is None:
            feed_stage = number
        last_stage = x <= case.xW + 1e-12
        # Az utolsó teljes vízszintes lépést megtartjuk. A tört azt becsüli,
        # hogy xW a lépés mekkora részénél található; a fokozatszámot felfelé kerekítjük.
        fraction = min(1.0, (x_start - case.xW) / (x_start - x)) if last_stage else 1.0
        y_next = None if last_stage else lines.y_at(x)
        stages.append(Stage(number, section, x_start, y, x,
                            equilibrium.temperature_at(x), y_next, fraction))
        if last_stage:
            return Result(case, lines, stages, feed_stage, R_min, R, pinch,
                          estimate_duties(case, equilibrium, lines))
        x_start, y = x, y_next
    raise ValueError(f"More than {max_stages} stages needed; increase N_max.")


def summary_rows(result, column_pressure):
    case, lines = result.case, result.lines
    rows = [(name, value, "converted mole fraction" if name in ("zF", "xD", "xW")
             else "kmol/h" if name == "F"
             else "external reflux ratio L/D" if name == "R" else "")
            for name, value in vars(case).items()]
    rows += [
        ("column_pressure_Pa", column_pressure, "absolute Pa"),
        ("R_min", result.R_min, "minimum reflux for the interpolated VLE curve"),
        ("theoretical_stages", result.theoretical_stages, "includes partial reboiler; excludes total condenser"),
        ("fractional_theoretical_stages", result.fractional_theoretical_stages, "horizontal last-step estimate"),
        ("theoretical_trays", result.theoretical_trays, "theoretical stages minus one reboiler"),
        ("stage_efficiency", STAGE_EFFICIENCY, "fixed overall tray efficiency"),
        ("real_stages", result.real_stages, "ceil(theoretical_trays / stage_efficiency); excludes reboiler"),
        ("feed_stage", result.feed_stage, "theoretical stage from the top; first stripping step"),
        ("real_xW", result.real_xW, "VCM mole fraction at final full graphical step; flows still use input xW"),
    ]
    rows += [(name, value, "kmol/h") for name, value in lines.flows.items()]
    rows += [
        (name, result.duties[name], "positive latent-heat load; kW")
        for name in ("condenser_duty_kW", "reboiler_duty_kW")
    ]
    return rows


def diagram_series(result, equilibrium):
    """Ugyanazokat a pontsorokat használja a CSV-export és az ábra."""
    case, lines = result.case, result.lines
    series = {
        "equilibrium": list(zip(equilibrium.x, equilibrium.y)),
        "diagonal": [(0, 0), (1, 1)],
        "rectifying": [(lines.feed_x, lines.feed_y), (case.xD, case.xD)],
        "stripping": [(case.xW, case.xW), (lines.feed_x, lines.feed_y)],
    }
    # q*x - (q-1)*y = zF; ez a paraméterezés q = 0 és q = 1 esetén is működik.
    series["q_line"] = [(case.zF + t * (case.q - 1), case.zF + t * case.q)
                        for t in (-2.0, 2.0)]
    if result.R_min > 0:
        minimum = operating_lines(case, result.R_min + 1e-10)
        series["minimum_rectifying"] = [(minimum.feed_x, minimum.feed_y), (case.xD, case.xD)]
        series["minimum_stripping"] = [(case.xW, case.xW), (minimum.feed_x, minimum.feed_y)]
    steps = [(case.xD, case.xD)]
    for stage in result.stages:
        steps.append((stage.x_equilibrium, stage.y_equilibrium))
        if stage.y_next is not None:
            steps.append((stage.x_equilibrium, stage.y_next))
    series["steps"] = steps
    return series


def write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def export_result(output, result, equilibrium, column_pressure):
    summary = output.with_name(output.stem + "_summary.csv")
    diagram = output.with_name(output.stem + "_diagram.csv")
    write_csv(output,
              ["theoretical_stage", "section", "is_feed_stage", "x_start", "y_equilibrium",
               "x_equilibrium", "temperature_C", "y_next", "stage_fraction"],
              [(s.number, s.section, int(s.number == result.feed_stage), s.x_start,
                s.y_equilibrium, s.x_equilibrium, s.temperature_C, s.y_next, s.fraction)
               for s in result.stages])
    write_csv(summary, ["quantity", "value", "description"], summary_rows(result, column_pressure))
    write_csv(diagram, ["series", "point", "x1", "y1"],
              [(name, i, x, y) for name, points in diagram_series(result, equilibrium).items()
               for i, (x, y) in enumerate(points)])
    return output, summary, diagram


def plot_result(path, show, result, equilibrium):
    try:
        import matplotlib
        if not show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as error:
        raise ValueError("Plotting needs matplotlib: python -m pip install -r requirements.txt") from error

    styles = {
        "equilibrium": ("#176b9b", "-", "Equilibrium"),
        "diagonal": ("#777777", "--", "y = x"),
        "rectifying": ("#17885a", "-", "Rectifying line"),
        "stripping": ("#9257a5", "-", "Stripping line"),
        "q_line": ("#db8a14", "--", f"q-line (q = {result.case.q:g})"),
        "minimum_rectifying": ("#aaaaaa", ":", "Operating lines at minimum reflux"),
        "minimum_stripping": ("#aaaaaa", ":", "_nolegend_"),
        "steps": ("#bf3342", "-", "Theoretical stage stepping"),
    }
    fig, ax = plt.subplots(figsize=(9, 8), layout="constrained")
    for name, points in diagram_series(result, equilibrium).items():
        color, style, label = styles[name]
        ax.plot([x for x, _ in points], [y for _, y in points],
                color=color, linestyle=style, label=label,
                linewidth=1.3 if name == "steps" else 1.8)
    for name, x in (("xW", result.case.xW), ("zF", result.case.zF), ("xD", result.case.xD)):
        ax.plot([x, x], [0, x], color="#999999", linestyle=":", linewidth=0.8)
        ax.scatter([x], [x], color="#333333", s=22, zorder=5)
        ax.annotate(f"{name} = {x:g}", (x, 0), xytext=(0, -22),
                    textcoords="offset points", ha="center", fontsize=9)
    ax.scatter([result.lines.feed_x], [result.lines.feed_y], color="#db8a14", s=35, zorder=5)
    if result.pinch is not None:
        ax.scatter([result.pinch[0]], [result.pinch[1]], marker="x",
                   color="#777777", label="Minimum-reflux pinch")
    # Sok fokozat esetén is olvasható maradjon a számozás.
    label_interval = max(1, math.ceil(len(result.stages) / 25))
    for stage in result.stages:
        if stage.number % label_interval == 0 or stage.number == result.feed_stage:
            label = f"{stage.number} (feed)" if stage.number == result.feed_stage else str(stage.number)
            ax.annotate(label, ((stage.x_start + stage.x_equilibrium) / 2, stage.y_equilibrium),
                        xytext=(0, 4), textcoords="offset points", fontsize=8, color="#9d2633")
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="x1 - liquid mole fraction of component 1",
           ylabel="y1 - vapor mole fraction of component 1",
           title=(f"{result.theoretical_stages} theoretical stages (incl. reboiler); "
                  f"{result.real_stages} real stages (excl. reboiler)\n"
                  f"R = {result.R:.4g}; Rmin = {result.R_min:.4g}; feed stage {result.feed_stage}\n"
                  f"Condenser = {result.duties['condenser_duty_kW']:.1f} kW; "
                  f"reboiler = {result.duties['reboiler_duty_kW']:.1f} kW"))
    ax.set_aspect("equal", adjustable="box")
    ax.grid(alpha=0.2)
    ax.legend(loc="upper left", fontsize=8)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    if show:
        plt.show()
    plt.close(fig)


def calculate_equilibrium(pressure, points=VLE_POINTS, *, verbose=True):
    if not math.isfinite(pressure) or pressure <= 0:
        raise ValueError("pressure must be finite and positive (Pa)")
    if not isinstance(points, int) or points < 2:
        raise ValueError("VLE grid requires an integer point count >= 2")
    try:
        model = BinaryVLE()
    except ImportError as error:
        requirements = Path(__file__).with_name("requirements.txt")
        raise ValueError(
            f'VLE calculation needs thermo and scipy: python -m pip install -r "{requirements}"'
        ) from error
    if verbose:
        print(f"Calculating {points} VLE points at {pressure:g} Pa ...")
    equilibrium_points = []
    for i in range(points):
        # A koszinuszos rács mindkét tiszta végpont közelében sűrűbb.
        x = 0.0 if i == 0 else 1.0 if i == points - 1 else (
            math.sin(math.pi * i / (2 * (points - 1))) ** 2
        )
        try:
            temperature_k, y = model.solve_bubble(x, pressure)
            equilibrium_points.append((x, y, temperature_k - 273.15))
        except (ValueError, ArithmeticError) as error:
            raise ValueError(f"VLE calculation failed at x1 = {x:.8g}: {error}") from error
    return Equilibrium.from_points(equilibrium_points)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="For fixed-R simulation, use Kolonna_Modell.py --programmaticargs.",
    )
    parser.parse_args()
    try:
        # Csak közvetlen futtatáskor olvasunk tervezési konfigurációt.
        # Így a szimuláció mellékhatások nélkül használhatja a közös VLE-modellt.
        config = Path(__file__).resolve().with_name("Kolonna_conf.json")
        with config.open("r", encoding="utf-8") as stream:
            parameters = json.load(stream)
        fractions = {}
        for name in ("zF", "xD", "xW"):
            value = parameters.get(f"{name} [móltört]")
            fractions[name] = (mass_to_mole_fraction(parameters.get(f"{name}tomegtort [tömegtört]"))
                               if value is None else value)
        F = parameters.get("F [kmol/h]")
        if F is None:
            zF = fractions["zF"]
            F = parameters["F [kg/h]"] / mixture_molar_mass(zF)
        case = Case(**fractions, q=parameters["q"], R=parameters["R"], F=F)
        column_pressure = parameters["p [Pa]"]
        max_stages = parameters["N_max"]
        output_file = config.parent / parameters["eredmeny_fajl"]
        plot_file = config.parent / parameters["abra_fajl"] if parameters["abra_fajl"] else None
        show_plot = parameters["abra_megjelenitese"]
        if show_plot and plot_file is None:
            plot_file = output_file.with_name(output_file.stem + "_plot.png")
        equilibrium = calculate_equilibrium(column_pressure, VLE_POINTS)
        result = calculate(case, equilibrium, max_stages)
        paths = export_result(output_file, result, equilibrium, column_pressure)
        print(f"Theoretical stages: {result.theoretical_stages} (fractional estimate {result.fractional_theoretical_stages:.4f})")
        print(f"Theoretical trays: {result.theoretical_trays}; partial reboiler counted separately")
        print(f"Real stages: {result.real_stages} ({STAGE_EFFICIENCY:.0%} efficiency; excludes reboiler)")
        print(f"Feed stage: {result.feed_stage} (theoretical, from the top)")
        print(f"Minimum reflux: {result.R_min:.6g}; R = {result.R:.6g} (from {config.name})")
        print(f"D = {result.lines.flows['D']:.6g}; W = {result.lines.flows['W']:.6g} kmol/h")
        print(f"Real xW (graphical endpoint): {result.real_xW:.8g}; target xW = {result.case.xW:.8g} (VCM mole fractions)")
        print(f"Condenser duty: {result.duties['condenser_duty_kW']:.6g} kW (cooling)")
        print(f"Reboiler duty: {result.duties['reboiler_duty_kW']:.6g} kW (heating)")
        for path in paths:
            print(f"Saved {path.resolve()}")
        if plot_file is not None:
            plot_result(plot_file, show_plot, result, equilibrium)
            print(f"Saved {plot_file.resolve()}")
    except (ValueError, OSError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
