# VCM / EDC T-x-y CSV

A small Python command-line utility using **original UNIFAC** and pure-component
vapor pressures from [`thermo`](https://thermo.readthedocs.io/thermo.unifac.html).
Python 3.10 or newer is recommended.

Component order is fixed:

1. Vinyl chloride (VCM), CAS 75-01-4.
2. Ethylene dichloride (EDC), **1,2-dichloroethane**, CAS 107-06-2.

`x1` is the liquid mole fraction of VCM; `y1` is the vapor mole fraction of VCM.
The other mole fractions are `1 - x1` and `1 - y1`.

## Install and run

Run from the parent workspace directory:

```powershell
python -m pip install -r UNIFAC/requirements.txt
python UNIFAC/VLECalc.py --pressure 101325 --t-min 0 --t-max 80 --points 41 --temperatures -5 25 70 --output vle.csv
```

`--points` is the total number of selected temperatures, including both range
endpoints and every distinct value supplied through `--temperatures`.
The endpoints are retained exactly as entered. Without specified temperatures,
the points are evenly spaced across the inclusive range.

Specified temperatures replace the nearest unreserved grid points rather than
increasing the count. Values outside the range are allowed and also count
toward the total. Results are sorted by temperature; duplicate specified values
count once. If the count is too small to contain both endpoints and all distinct
specified temperatures, the program reports the minimum required count.
For example, `--t-min 0 --t-max 80 --points 5 --temperatures 20` selects exactly
`0, 20, 40, 60, 80`, producing five data rows plus the CSV header.
Temperatures default to **degrees Celsius**; pressure is always **absolute Pa**.

Use only explicit temperatures:

```powershell
python UNIFAC/VLECalc.py --pressure 101325 --temperatures 0 20 40 60 80 --output selected.csv
```

For Kelvin input and output, add `--unit K`:

```powershell
python UNIFAC/VLECalc.py --pressure 101325 --unit K --t-min 273.15 --t-max 353.15 --points 41 --output kelvin.csv
```

The CSV has exactly three columns: `temperature_C,x1,y1` (or `temperature_K`).
Use `--output -` to write CSV to stdout; diagnostics go to stderr.

## Calculation and limits

For each requested temperature and pressure, the utility solves

```text
P = x1 * gamma1(T, x) * Psat1(T) + (1 - x1) * gamma2(T, x) * Psat2(T)
y1 = x1 * gamma1(T, x) * Psat1(T) / P
```

This is modified Raoult's law, using an ideal vapor phase and no Poynting
correction. It is a low-pressure VLE approximation. Overall composition and
vapor fraction are unnecessary for these equilibrium compositions.
Higher-pressure calculations require additional vapor/liquid fugacity modeling.
The utility does not check for solid phases or liquid-liquid instability.

UNIFAC assignments and every required directed group interaction must be
available in the installed `thermo` database. Missing parameters cause an error;
they are never replaced with zero interactions. Vapor-pressure extrapolation
is disabled, and temperatures at or above either component's critical
temperature are rejected.

The published `thermo` [group-assignment data](https://github.com/CalebBell/thermo/blob/master/thermo/Phase%20Change/DDBST%20UNIFAC%20assignments.tsv)
contains `{44: 2}` for EDC and `{5: 1, 69: 1}` for VCM. The required directed
interactions between main groups 2, 21, and 37 are present in its
[original UNIFAC parameter table](https://github.com/CalebBell/thermo/blob/master/thermo/Phase%20Change/UNIFAC%20original%20interaction%20parameters.tsv).
The program obtains these data from the installed package at runtime.

A 1000-interval liquid-composition scan brackets roots, followed by Brent's
method. The Python `solve` method returns all detected roots; the CSV utility
requires exactly one solution per selected temperature to preserve the row count.
Temperatures with multiple solutions are reported as ambiguous.
An exactly tangent root between scan nodes can be missed; the utility is not
a general phase-envelope continuation solver.

Some temperatures at a given pressure have no VLE composition. By default,
any failed or ambiguous temperature prevents CSV writing, and each failure is
reported. A successful default run writes exactly `--points` data rows when a
range is supplied; without a range, it writes one row per distinct specified
temperature. The header is not included in this count.
Add `--skip-invalid` to explicitly allow fewer rows by omitting failed or
ambiguous temperatures and exporting only the valid points.
If all temperatures fail, no CSV is written. An existing output file is
overwritten only after calculation succeeds under the selected policy.



