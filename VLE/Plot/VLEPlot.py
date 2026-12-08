"""Minimal VCM x1-y1 CSV viewer. Run without arguments to choose up to two files."""

import argparse
import csv
import math
import re
from pathlib import Path


def number(value):
    """Accept decimal points, or decimal commas in semicolon/tab CSV files."""
    result = float(value.strip().replace(",", "."))
    if not math.isfinite(result):
        raise ValueError("expected a finite number")
    return result


def load_csv(filename, columns=None):
    """Return (temperature, x_VCM, y_VCM) rows, converting explicit EDC headers."""
    aliases = (
        {"temperature", "temperaturec", "temperaturecelsius", "tempc", "tc", "t",
         "temperaturek", "tempk", "tk"},
        {"x", "x1", "xvcm", "x1vcm", "xedc", "x1edc"},
        {"y", "y1", "yvcm", "y1vcm", "yedc", "y1edc"},
    )
    with Path(filename).open(encoding="utf-8-sig", newline="") as stream:
        sample = stream.read(4096)
        stream.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.reader(stream, dialect)
        first = next((row for row in reader if any(cell.strip() for cell in row)), None)
        if first is None:
            raise ValueError(f"{filename}: CSV is empty")
        first_line = reader.line_num
        header = [cell.strip() for cell in first]
        headerless = False
        if columns is None and len(first) == 3:
            try:
                tuple(number(cell) for cell in first)
                headerless = True
            except ValueError:
                pass

        if headerless:
            indices = [0, 1, 2]
        elif columns:
            try:
                indices = [header.index(name) for name in columns]
            except ValueError as exc:
                raise ValueError(
                    f"{filename}: requested column missing; found {', '.join(header)}"
                ) from exc
        else:
            normalized = [re.sub(r"[^a-z0-9]", "", name.lower()) for name in header]
            matches = [[i for i, name in enumerate(normalized) if name in group]
                       for group in aliases]
            if all(len(match) == 1 for match in matches):
                indices = [match[0] for match in matches]
            elif len(header) == 3 and not any(matches):
                indices = [0, 1, 2]
            else:
                raise ValueError(
                    f"{filename}: cannot identify temperature, x1, y1 columns. "
                    "Use --columns (or --compare-columns) with their exact header names."
                )

        composition_headers = [re.sub(r"[^a-z0-9]", "", header[i].lower())
                               for i in indices[1:]] if not headerless else []
        edc_basis = any(name in {"xedc", "x1edc", "yedc", "y1edc"}
                        for name in composition_headers)
        if edc_basis and any(name in {"xvcm", "x1vcm", "yvcm", "y1vcm"}
                             for name in composition_headers):
            raise ValueError(f"{filename}: liquid and vapor columns must use the same component")
        points = []

        def add_row(row, line):
            if not any(cell.strip() for cell in row):
                return
            try:
                temperature, x, y = (number(row[i]) for i in indices)
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{filename}: invalid temperature/x/y on line {line}") from exc
            if not (0 <= x <= 1 and 0 <= y <= 1):
                raise ValueError(f"{filename}: x and y must be mole fractions in [0, 1] (line {line})")
            if edc_basis:
                x, y = 1.0 - x, 1.0 - y
            points.append((temperature, x, y))

        if headerless:
            add_row(first, first_line)
        for row in reader:
            add_row(row, reader.line_num)
        if not points:
            raise ValueError(f"{filename}: CSV has no data rows")
        return points


def choose_files():
    import tkinter as tk
    from tkinter import filedialog

    try:
        root = tk.Tk()
    except tk.TclError as exc:
        raise RuntimeError(str(exc)) from exc
    root.withdraw()
    try:
        return filedialog.askopenfilenames(
            title="Choose one or two x1-y1 CSV files (Ctrl-click to compare)",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
        )
    finally:
        root.destroy()


def plot(datasets, labels, lines=False, output=None, title="VCM: y1 = f(x1)"):
    import matplotlib

    if output:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(figsize=(8, 5), layout="constrained")
    for points, label, color, marker, style in zip(
            datasets, labels, ("#1f77b4", "#d95f02"), ("o", "^"), ("-", "--")):
        ordered = sorted(points, key=lambda point: point[1])
        axes.plot(
            [point[1] for point in ordered],
            [point[2] for point in ordered],
            color=color,
            marker=marker,
            markersize=5,
            linestyle=style if lines else "None",
            linewidth=1,
            label=label,
        )
    axes.set(xlabel=r"$x_1$ (VCM folyékony mólarány)",
             ylabel=r"$y_1$ (VCM gőzfázis mólarány)",
             title=title, xlim=(-0.02, 1.02), ylim=(-0.02, 1.02))
    axes.set_aspect("equal", adjustable="box")
    axes.grid(alpha=0.2)
    axes.legend(fontsize="small")
    if output:
        figure.savefig(output, dpi=180)
        plt.close(figure)
    else:
        plt.show()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", help="primary CSV file")
    parser.add_argument("compare_csv", nargs="?", help="optional second CSV file")
    parser.add_argument("--columns", nargs=3, metavar=("T", "X", "Y"),
                        help="exact temperature, x, y header names in the first CSV")
    parser.add_argument("--compare-columns", nargs=3, metavar=("T", "X", "Y"),
                        help="exact header names in the second CSV")
    parser.add_argument("--label", help="legend name for the first source")
    parser.add_argument("--compare-label", help="legend name for the second source")
    parser.add_argument("--lines", action="store_true", help="connect points in increasing x1 order")
    parser.add_argument("--output", type=Path, help="save an image/PDF instead of opening a window")
    parser.add_argument("--title", default="", help="plot title")
    args = parser.parse_args()
    files = [filename for filename in (args.csv, args.compare_csv) if filename]
    if not files:
        try:
            files = list(choose_files())
        except (ImportError, RuntimeError) as exc:
            parser.error(f"file picker unavailable; pass CSV paths on the command line ({exc})")
    if not files:
        return
    if len(files) > 2:
        parser.error("choose at most two CSV files")
    if len(files) < 2 and (args.compare_columns or args.compare_label):
        parser.error("comparison options require a second CSV file")
    try:
        datasets = [load_csv(filename, columns) for filename, columns in
                    zip(files, (args.columns, args.compare_columns))]
        labels = [label or Path(filename).stem for filename, label in
                  zip(files, (args.label, args.compare_label))]
        plot(datasets, labels, args.lines, args.output, args.title)
    except ImportError:
        parser.error("Matplotlib is required. Install it with: python -m pip install matplotlib")
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
