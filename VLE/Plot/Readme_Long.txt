VCM x1-y1 CSV viewer
==========================

Requires Python 3.9+ and Matplotlib.
From the VLE workspace directory:

    python -m pip install -r VLEPlot/requirements.txt

If using the local virtual environment, replace python in the commands
below with Plot\.venv\Scripts\python.exe on Windows.

Choose one or two CSV files using a file picker:

    python Plot/VLEPlot.py

Plot a file, or compare two sources:

    python Plot/VLEPlot.py data.csv
    python Plot/VLEPlot.py data.csv reference.csv

The graph displays y1 = f(x1). The horizontal axis is x1 (VCM liquid mole
fraction); the vertical axis is y1 (VCM vapor mole fraction). Both axes
span mole fractions from 0 to 1. Each CSV supplies one series, with its own
color and marker: circles for the first source, triangles for the second.
The default view shows data points without connecting lines.
The Matplotlib window provides zoom, pan, and save controls.

Optional settings:

    --lines                 Connect each source's points in increasing x1 order
    --label "Source A"      First source's legend name (default: filename stem)
    --compare-label "B"     Second source's legend name
    --output comparison.png Save PNG, PDF, SVG, etc. without opening a window
    --title "My data"       Set the plot title

Input format
------------

    temperature,x1,y1
    30.0,0.10,0.40
    40.0,0.30,0.72

Temperature is read but not plotted; Celsius and Kelvin temperature headers
are accepted, and no temperature unit conversion is needed for this graph.
Headers such as temperature_C, temperature_K, T, x1_VCM, x_VCM, y1_VCM, and
y_VCM are recognized automatically, including in files with extra columns. Header
matching ignores case, spaces, and punctuation. Unknown three-column
headers are interpreted in temperature, x, y order only when none of the
headers is recognized. Headerless three-column files use that same order.

Generic x1/y1 (or x/y) columns are interpreted as VCM fractions. Explicit
EDC headers (x1_EDC, x_EDC, y1_EDC, y_EDC) are also recognized; both fractions
are converted to VCM using x1_VCM = 1 - x_EDC and y1_VCM = 1 - y_EDC.
Conflicting explicit component names between the two columns are rejected.
Use the same component basis for all generic/headerless input files.

For other header names, select the columns explicitly (names are exact):

    python Plot/VLEPlot.py data.csv --columns "Temp C" liquid vapor

The second CSV is detected independently. For custom comparison headers:

    python Plot/VLEPlot.py data.csv reference.csv --compare-columns Tref Xref Yref

Comma, semicolon, and tab delimiters are detected. Semicolon/tab-delimited
files may use decimal commas. UTF-8 files, including those with a BOM, are
supported. Blank rows are ignored. Missing, nonnumeric, nonfinite, or
out-of-range composition values produce an error identifying the input line.

The file picker requires Tkinter (normally included with Python on Windows).
Passing file paths directly avoids needing Tkinter for the picker; the plot
window needs a working Matplotlib GUI backend. --output works headlessly.
