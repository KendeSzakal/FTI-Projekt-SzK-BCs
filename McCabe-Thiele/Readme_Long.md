# McCabe-Thiele calculator

Binary VCM/EDC distillation with an internally calculated UNIFAC equilibrium
curve. Python 3.10 or newer is recommended.

## Run

Install dependencies, edit `Kolonna_conf.json`, and run from this directory:

```powershell
python -m pip install -r requirements.txt
python Kolonna_Design.py
```

The design JSON is read when the script is run directly. Importing the module
does not read configuration or start a calculation. The JSON is located beside the script.
There are no prompts. To use an example, copy it over
`Kolonna_conf.json` before running:

```powershell
Copy-Item examples/Input_mass_fraction.json Kolonna_conf.json
python Kolonna_Design.py
```

VLE points pass directly to the stage calculation and plot in memory. CSV is
used only for final exports.

## Fixed-R column simulation

Set `Qreb [kW]` in `Flowsheet/Flowsheet_conf.json` to the desired positive
reboiler heating duty and run `python Flowsheet/Flowsheet.py` from the repository
root. The detailed column calculates the distillate and bottoms flows and
compositions at the configured duty, reflux ratio, and stage settings.
The flowsheet reports the calculated product rate and checks it against the
project's nominal capacity of 6237.5 kg/h. Required purity is also a check on the
calculated product. The optimizer's simplified splitter (`kolonna pontos: false`)
uses `DReq [kg/h]` because its mass balance specifies the product draw directly.

The flowsheet calls `Reaktor/Modell.py` first, then sends a named JSON object
to `Kolonna_Modell.py` with `--programmaticargs`. Both models return numeric
values, one per stdout line, formatted with `.8g`.

The reactor returns seven numeric lines: five concentrations in A, B, C, D, E
order (EDC, VCM, HCl, ethylene, Cl2), followed by EDC conversion and VCM
selectivity as fractions, not percentages. The flowsheet supplies reactor
volumetric flow in m3/s and uses its hourly equivalent to convert the returned
concentrations to component flows in kmol/h. HCl, ethylene and Cl2 are reported
as separate byproduct streams. Only EDC and VCM enter the binary column:
`zF = B / (A + B)`, and its feed mass flow is calculated from those two reactor
outlet component flows.

The following fields can also be passed directly to `Kolonna_Modell.py`.

| Input | Meaning |
| --- | --- |
| `zF [móltört]` or `zFtomegtort [tömegtört]` | Feed VCM mole fraction or mass fraction; molar value takes precedence |
| `F [kmol/h]` or `F [kg/h]` | Feed flow; molar value takes precedence |
| `p [Pa]`, `q` | Absolute pressure and specified feed thermal condition |
| `Elmfokozat` | Fixed number of theoretical stages, **including one partial reboiler**, excluding the total condenser |
| `Betap` | Fixed feed-stage number from the top, from 1 through `Elmfokozat` |
| `Qreb [kW]` | Fixed positive reboiler heating duty, used to calculate the distillate flow |
| `DReq [kg/h]` | Fixed distillate mass flow for standalone rating, used to calculate the reboiler duty |
| `xDReq [tömegtört]` | Required VCM **mass fraction**, 0 to 1; `0.9998` means 99.98 mass% |
| `R` | Required fixed external reflux ratio L/D; finite and nonnegative |

Supply exactly one of `Qreb [kW]` and `DReq [kg/h]` in the JSON object.
The legacy 11-value array is accepted for standalone fixed-draw rating in this order.

```text
[zF_mol, zF_mass_fraction, pressure_Pa, q, theoretical_stages,
 feed_stage, R, D_required_kg_h, wD_required, F_kmol_h, F_kg_h]
```

The former 10-value simulation and 12-value design arrays are rejected.
Missing or null R is also rejected.

For example, from Python with the working directory at the repository root:

```python
import json
import subprocess
import sys

inputs = {
    "F [kmol/h]": 200, "zF [móltört]": 0.75, "p [Pa]": 574471, "q": 1,
    "Elmfokozat": 6, "Betap": 3, "R": 1.2,
    "Qreb [kW]": 1319.7295, "xDReq [tömegtört]": 0.9998,
}
completed = subprocess.run(
    [sys.executable, "McCabe-Thiele/Kolonna_Modell.py", "--programmaticargs", json.dumps(inputs)],
    capture_output=True, text=True, check=True,
)
D, W, xD, xW, cooling, heating, purity_met = map(float, completed.stdout.splitlines())
meets_purity = bool(purity_met)
```

Stdout contains exactly seven numeric lines, with no JSON wrapper or labels:

| Position | Quantity | Unit |
| --- | --- | --- |
| 1 | D, distillate flow | kmol/h |
| 2 | W, bottoms flow | kmol/h |
| 3 | xD, distillate VCM composition | mass fraction, kg/kg |
| 4 | xW, bottoms VCM composition | mass fraction, kg/kg |
| 5 | Condenser cooling duty | kW, positive |
| 6 | Reboiler heating duty | kW, positive |
| 7 | Required mass purity met | 1 = yes, 0 = no |

The returned compositions are mass fractions from 0 to 1, not percentages:
`0.9998` means 99.98 mass% VCM. D and W remain molar flows in kmol/h.
The purity flag uses the unrounded solution and a mass-fraction tolerance of
1e-10. Converged results, including off-spec results, return exit code 0.
Invalid input, impossible total capacity, nonpositive internal flows, unsupported
VLE conditions, and numerical failure return a nonzero exit code with an error
on stderr and no numeric output. The flowsheet checks process success before
parsing results. Running the simulator without `--programmaticargs` prints a
usage error; use the flowsheet to load settings and obtain the reactor outlet.

For Python callers, `simulate_column` still returns detailed stream flows,
mass/mole fractions, internal flows, duties, balance residuals, stage profiles,
and an `ok` or `off_spec` status. The subprocess interface transfers only the
seven values listed above.

The design and simulation share `mixture_molar_mass`, `mass_to_mole_fraction`,
`mole_to_mass_fraction`, and `mixture_latent_heat` from `Kolonna_Design.py`.
These helpers use the same VCM/EDC constants by default; the simulation's
`ComponentProperties` passes its values explicitly, so custom property values
remain supported. Latent heat is weighted by mole fraction and returned in kJ/mol.

The solver matches rectifying stages stepped down from the total condenser
with stripping stages stepped up from the balanced equilibrium reboiler at
the fixed feed stage. Both overall component balances and stage balances
are checked. It uses the shared UNIFAC VLE, constant molar overflow, constant
pressure, and existing constant latent-heat duty estimates. It does not use
the design mode's final-step overshoot as an outlet composition.

Run the independent simulation tests without running the design suite:

```powershell
python -B -m unittest discover -s McCabe-Thiele -p test_Kolonna_Modell.py -v
```

For fixed duty, the solver finds the molar distillate draw that matches the
specified heat input. It calculates the reboiler boilup from the stripping
vapor flow and the mixture latent heat at the equilibrium vapor composition.
The feasible duty depends on feed flow, feed condition, and column settings.

## JSON configuration

Physical inputs use their symbols with units, following `F [kmol/h]`. Fraction
labels specify the basis: `[móltört]` for mole fractions and `[tömegtört]` for
mass fractions. The JSON keeps its Hungarian field names. Internal variable
names and output text use English; code comments use Hungarian.

```json
{
    "zF [móltört]": 0.5,
    "zFtomegtort [tömegtört]": null,
    "xD [móltört]": 0.95,
    "xDtomegtort [tömegtört]": null,
    "xW [móltört]": 0.05,
    "xWtomegtort [tömegtört]": null,
    "p [Pa]": 101325.0,
    "q": 1.0,
    "R": 2.5,
    "F [kmol/h]": 100.0,
    "F [kg/h]": null,
    "N_max": 500,
    "eredmeny_fajl": "results/run.csv",
    "abra_fajl": "results/run_plot.png",
    "abra_megjelenitese": false
}
```

| JSON field | Meaning |
| --- | --- |
| `zF [móltört]`, `zFtomegtort [tömegtört]` | VCM feed composition: mole fraction or mass fraction |
| `xD [móltört]`, `xDtomegtort [tömegtört]` | VCM distillate composition: mole fraction or mass fraction |
| `xW [móltört]`, `xWtomegtort [tömegtört]` | VCM bottoms composition: mole fraction or mass fraction |
| `p [Pa]` | Column pressure, absolute Pa; determines the calculated VLE curve |
| `q` | Feed thermal condition: 1 = saturated liquid, 0 = saturated vapor |
| `R` | External reflux ratio L/D used by the calculation |
| `F [kmol/h]`, `F [kg/h]` | Feed flow: kmol/h or kg/h |
| `N_max` | Maximum number of theoretical stages for stage stepping |
| `eredmeny_fajl` | Stage CSV path; also determines summary and diagram filenames |
| `abra_fajl` | Plot path, or `null` to disable saving a plot |
| `abra_megjelenitese` | `true` to display the plot; otherwise `false` |

The external reflux ratio is read directly from `R` in `Kolonna_conf.json`.
It must be finite and nonnegative, and exceed the calculated minimum reflux
unless zero reflux is feasible. There is no fixed reflux multiplier.
The original JSON field names map to English variables such as
`zF_mass_fraction`, `output_file`, `plot_file`, and `show_plot` inside the code.

For each pair, fill in at least one input. Set the unused alternative to `null`
or omit its key. A non-null molar value always takes precedence when both are
provided. This selection is independent for zF, xD, xW, and F, so different
compositions can use different units. Zero is treated as a supplied value.
Both mole fractions and mass fractions range from 0 to 1.
There are no separate composition-basis fields.

Unit selection is written explicitly in the JSON-reading block for each input:

```python
xD_mol = parameters.get("xD [móltört]")
xD_mass_fraction = parameters.get("xDtomegtort [tömegtört]")
if xD_mol is None:
    xD = mass_to_mole_fraction(xD_mass_fraction)
else:
    xD = xD_mol
```

Mass fractions are converted before assigning zF, xD, and xW; mass flow is
converted before assigning F. These variables therefore always contain mole
fractions and kmol/h, with no basis variables or later conversion step.
`is None` tests for a missing value without treating zero as absent.

Missing required settings raise normal Python errors. The script uses direct
JSON values without schema validation or overwrite guards. Relative file paths
are resolved beside the script. Use forward slashes or escaped backslashes in
Windows JSON paths.

When `abra_megjelenitese` is true and `abra_fajl` is null, the plot is saved beside
the stage CSV as `<output_stem>_plot.png`. The calculation requires `thermo` and
`scipy`; plotting also requires `matplotlib`.

## Unit conversion

All calculations use mole fractions and kmol/h internally. Component 1 is VCM;
the other component is EDC. Mass-fraction conversion uses the existing constants
`M_VCM = 62.498 g/mol` and `M_EDC = 98.959 g/mol`:

```text
w = mass_fraction
x = (w / M_VCM) / (w / M_VCM + (1 - w) / M_EDC)
M_F = zF * M_VCM + (1 - zF) * M_EDC              # kg/kmol
F_kmol_h = F_kg_h / M_F                          # Ha a moláris F nincs megadva.
```

`M_F` uses the converted feed mole fraction, regardless of the input basis.
The numerical values of molar masses in g/mol and kg/kmol are equal.

`examples/Input.json` contains molar inputs.
`examples/Input_mass_fraction.json` specifies VCM mass fractions of 0.95 in
the distillate and 0.05 in the bottoms. For 95 mass percent EDC bottoms purity,
use `"xWtomegtort [tömegtört]": 0.05` with `"xW [móltört]": null`.

After conversion, require `0 < xW < zF < xD < 1`. Partly vaporized, subcooled
and superheated feeds are supported through q. Duty estimates are in kW;
flow rates and duties scale linearly with the converted molar F.

The summary records converted molar values once, as `zF`, `xD`, `xW`, and `F`.
Raw alternatives, duplicate `Input_*` rows, and unused composition-basis settings
are omitted.

## Internal VLE calculation

`Kolonna_Design.py` uses the same original UNIFAC model as
`VLE/UNIFAC/VLECalc.py`. It obtains activity-coefficient parameters and
pure-component vapor-pressure correlations from the installed `thermo` package.
For every selected liquid composition, it solves modified Raoult's law for the
bubble temperature at the requested pressure, then calculates the vapor
composition and validates the curve directly in memory:

```text
P = x1 * gamma1(T, x) * Psat1(T) + (1 - x1) * gamma2(T, x) * Psat2(T)
y1 = x1 * gamma1(T, x) * Psat1(T) / P
```

The model assumes an ideal vapor phase and omits the Poynting correction.
It retains the existing low-pressure approximation and uses Brent root solving
in temperature. The temperature bracket is the common validity range of the
selected vapor-pressure correlations, restricted below both critical temperatures.
Vapor-pressure extrapolation remains disabled. Missing UNIFAC parameters,
unavailable vapor pressures, or a pressure/composition without a bubble root in
that range cause an explicit error before result files are written.

The obsolete `VLE Points.csv` and `VLE Points.json` cache files have been removed
from this calculator directory. The script never reads or writes these files
or invokes a separate generator. Any legacy caches supplied later are ignored.
No intermediate CSV serialization or parsing occurs.

The VLE curve uses the column pressure `p [Pa]` from JSON on every run.
The composition grid is configured by an internal constant in `Kolonna_Design.py`:

| Constant | Value |
| --- | --- |
| `VLE_POINTS` | 1000 liquid compositions, including 0 and 1 |

Change `p [Pa]` in JSON for a different column pressure. No manual temperature
limits are needed. Every run recalculates the curve and its pure-component
saturation temperatures at the configured column pressure.

## VLE data and interpolation

Calculated points contain liquid mole fraction `x1`, vapor mole fraction `y1`,
and `temperature_C`. Points are sorted by `x1`, so temperature order does not matter.
The equilibrium curve and its inverse use **piecewise linear interpolation**.
Equal temperature spacing is not treated as equal composition spacing.
Calculated data are checked automatically for a single monotone equilibrium
branch at the requested pressure.

The grid spans the complete liquid and vapor composition ranges, including the
**full final stage that can overshoot xW**. It clusters points near both pure
endpoints using `x = sin(pi*i/(2*(VLE_POINTS-1)))**2`. The endpoints are calculated
from the saturation equation rather than extrapolated. More points improve
interpolation accuracy, particularly near a pinch or at high purity.

The former fixed temperature grid (-13.3 to 83.4 degrees Celsius at 101325 Pa)
covered only approximately `0.00019196 <= x1 <= 0.98337458` with thermo 0.6.1.
It therefore rejected `xD = 0.9998` during the liquid-composition coverage check.
Raising the upper temperature cannot repair the VCM-rich endpoint and eventually
passes the pure EDC boiling temperature (83.49956 degrees Celsius in that model),
above which this mixture has no boiling composition at that pressure. The pure
VCM endpoint is -13.70666 degrees Celsius. These are correlation-derived values,
not independent measurements. Composition-based bubble solving removes the
manual-range problem at both ends without changing the thermodynamic model.

`xD = 0.9998` specifies 99.98 mole percent VCM. For 99.98 mass percent, set
`"xD [móltört]": null` and `"xDtomegtort [tömegtört]": 0.9998` instead.

## Output

With `"eredmeny_fajl": "results/run.csv"`, the calculator writes:

| File | Contents |
| --- | --- |
| `run.csv` | One row per theoretical stage, with step coordinates and temperature |
| `run_summary.csv` | Converted inputs, column pressure, Rmin, R, stage counts, feed stage, `real_xW`, flows, and duties |
| `run_diagram.csv` | Ordered x-y points for every plotted curve and the staircase |
| `run_plot.png` | Diagram, when `abra_fajl` is a path or `abra_megjelenitese` is true |

Output directories are created as needed. Existing result files at these paths
are overwritten. Output paths are used as specified, without overwrite guards.

The summary excludes the VLE grid settings, molar-mass and component latent-heat
constants, feed-intersection coordinates, operating-line coefficients, pinch
coordinates, reboiler vapor composition, and mixture latent-heat diagnostics.
These quantities remain internal to the calculation or available in the diagram
data where needed. Stage, diagram, and plot exports are retained.

The stage CSV columns are:

- `theoretical_stage`: count from the top, starting at 1.
- `section`: the operating line used for the vertical step after this stage.
- `is_feed_stage`: 1 for the first stage that switches to the stripping line.
- `x_start`: the start of this horizontal step.
- `y_equilibrium`, `x_equilibrium`: the end of this step on the VLE curve.
- `temperature_C`: interpolated equilibrium temperature at `x_equilibrium`.
- `y_next`: the end of the following vertical step; empty on the final stage.
- `stage_fraction`: 1, except for the last step's fractional estimate.

The final horizontal step is kept in full in the CSV and diagram. The integer
stage count includes that entire step. The fractional estimate uses the fraction
`(x_start - xW) / (x_start - x_equilibrium)` on the last step. It is a graphical
estimate, not a fractional physical tray. The last row's composition and
temperature correspond to the full-step endpoint; they are not exactly the
specified bottoms composition or its temperature when the step overshoots.

`Result.real_xW` returns the last row's `x_equilibrium`, the liquid VCM mole
fraction at the final full graphical step. It is reported in the standalone
console and summary CSV as `real_xW`. Called simulation instead reports the
balanced outlet compositions under `streams`. The design endpoint is a
graphical estimate; the 75% tray-efficiency correction only changes
the reported tray count and does not simulate a new composition profile.

The input `xW` remains the design target used for product flows, operating lines,
and duty estimates. Substituting `real_xW` only in the bottoms stream introduces
a component-balance residual. With residual defined as **inlet minus outlets**:

```text
VCM residual = F*zF - D*xD - W*real_xW = W*(xW - real_xW)   # kmol/h
EDC residual = -VCM residual                               # kmol/h
component mass residual = component molar residual * molar mass  # kg/h
component relative residual [%] = 100 * residual / component inlet
```

The component molar residuals cancel, so total molar flow still balances.
Their mass residuals generally do not cancel because the molar masses differ.
The endpoint is not a new solution of the column balances.

Run the standalone endpoint and output checks, including the VCM/EDC balance report
for the example molar case (`F=100`, `zF=0.5`, `xD=0.95`, `xW=0.05`, `R=2.5`,
`q=1`, `p=101325 Pa`), from the repository root:

```powershell
python -m unittest discover -s McCabe-Thiele -p test_Kolonna_Design.py -v
```

With `thermo 0.6.1` and the 201-point VLE grid, this case gives
`real_xW = 0.02970952919888207` and `D = W = 50 kmol/h`. The original target-based
component balances close to numerical precision. Replacing the bottoms
composition with the graphical endpoint gives these inlet-minus-outlet residuals:

| Component | Residual, kmol/h | Residual, kg/h | Residual / component inlet |
| --- | --- | --- | --- |
| VCM | +1.01452354 | +63.40569221 | +2.02904708% |
| EDC | -1.01452354 | -100.39623500 | -2.02904708% |

Total molar flow still closes, while outlet mass exceeds feed mass by
36.99054279 kg/h (0.45820922% of feed mass).

Theoretical stages include a **partial reboiler** and exclude the **total condenser**.
The real-stage estimate uses a fixed overall tray efficiency of 75%:

```text
theoretical_trays = theoretical_stages - 1
real_stages = ceil(theoretical_trays / 0.75)
```

This uses the full integer theoretical-stage count, rather than the fractional
last-step estimate. Real stages exclude the reboiler, which remains a separate
unit. For example, 10 theoretical stages give `ceil(9 / 0.75) = 12` real stages.
The staircase and feed-stage number still refer to theoretical stages.
The feed stage is the first step using
the stripping operating line. For an unusually short separation it can be the
last theoretical stage (the reboiler) under this graphical convention.

The plot contains the equilibrium curve, diagonal, both operating lines, q-line,
minimum-reflux operating lines and pinch (when present), composition markers,
feed intersection, and numbered staircase.

Set `abra_fajl` to a PNG, PDF, SVG, or other Matplotlib-supported output path.
Set `abra_megjelenitese` to true to display the diagram as well.

## Reboiler and condenser duty estimates

The provisional constant vaporization enthalpies are **21 kJ/mol for VCM** and
**35 kJ/mol for EDC**, as specified. The mixture latent heat is weighted by the
mole composition of the vapor being condensed or generated:

```text
yW = equilibrium_y(xW)
lambda_condenser = xD * 21 + (1 - xD) * 35           # kJ/mol
lambda_reboiler  = yW * 21 + (1 - yW) * 35           # kJ/mol
Q_condenser = V       * (1000 / 3600) * lambda_condenser  # kW
Q_reboiler  = V_strip * (1000 / 3600) * lambda_reboiler   # kW
```

The factor `1000 / 3600` converts kmol/h to mol/s. Both duties are positive
load magnitudes: condenser cooling and reboiler heating. The reboiler uses the
vapor composition at the **requested xW**, not the last full step's overshoot.
The summary exports `condenser_duty_kW` and `reboiler_duty_kW`; both loads also
appear in the console and plot. Mixture latent heats and `reboiler_y1` remain
internal calculation diagnostics.

These are latent-heat estimates that omit sensible heating/cooling, subcooling,
superheat, heats of mixing, heat losses, and temperature-dependent latent heats.
With different component latent heats and constant molar overflow, they do not
provide a complete column energy balance. The vapor-flow-times-latent-heat
method follows [Iowa State's distillation energy-demand equations](https://iastate.pressbooks.pub/chemicalengineeringseparations/chapter/distillation/#:~:text=Condenser%20and%20Reboiler%20Energy%20Demand).

## Calculation

The readable calculation functions are all in `Kolonna_Design.py`:

```text
D = F * (zF - xW) / (xD - xW)       W = F - D
L = R * D                           V = L + D
L_strip = L + q * F                 V_strip = V - (1 - q) * F

Rectifying: y = R/(R+1) * x + xD/(R+1)
Stripping:  y = L_strip/V_strip * x - W*xW/V_strip
q-line:     q*x - (q-1)*y = zF
```

The implicit q-line equation handles vertical (`q = 1`) and horizontal (`q = 0`)
lines. Stepping starts at `(xD,xD)`, moves horizontally to equilibrium, and then
vertically to the applicable operating line. It stops once a step reaches xW.

Minimum reflux is found by bisecting R until the operating lines just touch
the interpolated equilibrium curve. Checking all VLE vertices and the operating
intersection also catches a pinch away from the feed. R at or below this limit
is rejected unless zero reflux is feasible with a strictly positive gap.
The operating ratio is the configured `R`; `R_min` is calculated for validation
and reporting. If `R_min = 0` and zero reflux is feasible, `R = 0` is allowed.
The supplied stage limit is 500; change `N_max` in the configuration if needed.

The model assumes a binary mixture, constant molar overflow, a single feed,
constant pressure, a total condenser, and a partial equilibrium reboiler.
It estimates latent duties and does not size the column. It requires component 1
to be more volatile throughout the requested range and cannot cross an azeotrope.

The material-balance equations and graphical conventions follow the university
teaching references [Iowa State's distillation chapter](https://eng.libretexts.org/Bookshelves/Chemical_Engineering/Chemical_Engineering_Separations%3A_A_Handbook_for_Students_%28Lamm_and_Jarboe%29/01%3A_Chapters/1.05%3A_Distillation)
and [LearnChemE's McCabe-Thiele summary](https://learncheme.com/quiz-yourself/interactive-self-study-modules/mccabe-thiele-diagrams/mccabe-thiele-diagrams-summary/).

## Tests

The suites are independent. From the repository root, run only the suite relevant
to the changed calculation:

```powershell
python -B -m unittest discover -s McCabe-Thiele -p test_Kolonna_Modell.py -v
python -B -m unittest discover -s McCabe-Thiele -p test_Kolonna_Design.py -v
```

Simulation checks cover fixed capacity and reflux, purity reporting, off-spec and
infeasible requests, feed-stage and q changes, component/stage balances, flow
scaling, unit conversions, efficiency independence, numeric-line subprocess calls
without configuration or exports, reactor-to-column composition transfer, and the
full flowsheet using its existing JSON. The separate design/VLE suite covers saturation
endpoints, modified Raoult's law, high-purity/grid convergence, pressure changes,
graphical endpoints, and standalone exports.
