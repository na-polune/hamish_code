#!/usr/bin/env python3
"""Extracts HAMISH results from a run directory.

Reads the results files (reso*.res) written by every process, joins them, and
prints a summary, writes a CSV file or draws a plot. It handles 1D, 2D and 3D
runs, adaptive meshes, and formatted or unformatted files.

    extract_results.py run
    extract_results.py run --csv flame.csv
    extract_results.py run --fields temperature,OH --plot flame.png
    extract_results.py run --slice z=0.005 --plot slice.png

Only plotting needs a package outside the Python standard library: Matplotlib.
"""

import argparse
import array
import collections
import csv
import glob
import math
import os
import re
import sys

# Columns that follow the cell level and position in a results file.
CONSERVED = ["level_set", "density", "energy", "temperature", "pressure",
             "momentum_x", "momentum_y", "momentum_z"]

UNITS = {"x": "m", "y": "m", "z": "m", "cell_size": "m", "density": "kg/m3",
         "temperature": "K", "pressure": "Pa", "velocity_x": "m/s",
         "velocity_y": "m/s", "velocity_z": "m/s", "energy": "J/kg"}

# time:    elapsed time in seconds
# ndims:   number of dimensions with a non-zero length
# columns: ordered mapping from name to a list with one value for each cell
Results = collections.namedtuple("Results", "time ndims columns")


class ResultsError(Exception):
    """The results cannot be read or do not contain what was requested."""


def results_files(directory):
    """Returns {index: [file for each process]}.

    A name holds six digits for the process and four for the index.
    """
    files = {}
    for path in sorted(glob.glob(os.path.join(directory, "reso*.res"))):
        match = re.match(r"reso(\d{6})(\d{4})\.res$", os.path.basename(path))
        if match:
            files.setdefault(int(match.group(2)), []).append(path)
    if not files:
        raise ResultsError("no results files (reso*.res) in %s" % directory)
    return files


def read_records(path):
    """Yields the contents of each record in an unformatted Fortran file."""
    with open(path, "rb") as results:
        while True:
            marker = results.read(4)
            if not marker:
                return
            length = int.from_bytes(marker, sys.byteorder)
            record = results.read(length)
            if len(record) != length or results.read(4) != marker:
                raise ResultsError("incomplete file: %s" % path)
            yield record


def read_file(path):
    """Returns (header, columns) for the cells of one process."""
    with open(path, "rb") as results:
        formatted = b"\0" not in results.read(64)
    if formatted:
        with open(path) as results:
            values = results.read().split()
        if len(values) < 14:
            raise ResultsError("incomplete file: %s" % path)
        header = [float(value) for value in values[:14]]
        ncell = int(header[8])
        data = array.array("d", (float(value) for value in values[14:]))
        columns = [data[i:i + ncell] for i in range(0, len(data), ncell)]
    else:
        records = list(read_records(path))
        if len(records) < 5:
            raise ResultsError("incomplete file: %s" % path)
        header = list(array.array("i", records[0]))
        header += array.array("d", records[1])
        header += array.array("d", records[2][:8])
        header += array.array("i", records[2][8:])
        header += array.array("d", records[3])
        ncell = int(header[8])
        columns = [array.array("d", array.array("i", records[4]))]
        columns += [array.array("d", record) for record in records[5:]]
    expected = 4 + len(CONSERVED) + int(header[9])
    if len(columns) != expected or any(len(c) != ncell for c in columns):
        raise ResultsError("incomplete file: %s" % path)
    return header, columns


def read_conserved(directory, index=None):
    """Joins all processes and returns the variables as HAMISH stores them.

    Cells are sorted by position, so the order does not depend on the number
    of processes. The default index is the last one.
    """
    files = results_files(directory)
    if index is None:
        index = max(files)
    if index not in files:
        raise ResultsError("no results with index %d; available: %s" % (
            index, ", ".join(str(i) for i in sorted(files))))
    parts = [read_file(path) for path in files[index]]
    header = parts[0][0]
    if len(parts) != int(header[1]):
        raise ResultsError("found files from %d of %d processes for index %d"
                           % (len(parts), int(header[1]), index))
    joined = [array.array("d") for _ in parts[0][1]]
    for _, columns in parts:
        for whole, part in zip(joined, columns):
            whole.extend(part)
    x, y, z = joined[1:4]
    order = sorted(range(len(x)), key=lambda i: (x[i], y[i], z[i]))
    names = ["level", "x", "y", "z"] + CONSERVED
    names += ["species_%02d" % (i + 1) for i in range(int(header[9]))]
    columns = collections.OrderedDict(
        (name, [column[i] for i in order])
        for name, column in zip(names, joined))
    columns["cell_size"] = [header[5] / 2.0 ** level
                            for level in columns["level"]]
    ndims = sum(1 for length in header[2:5] if length > 0.0)
    return Results(header[10], ndims, columns)


def species_names(directory, nspec):
    """Reads the species names from chem.dat, if it matches the results."""
    try:
        with open(os.path.join(directory, "chem.dat")) as chemistry:
            lines = chemistry.read().splitlines()
        start = next(i for i, line in enumerate(lines)
                     if line.strip().lower().startswith("species list"))
        if int(lines[start + 1]) != nspec:
            return None
        return [line.split()[1] for line in lines[start + 2:start + 2 + nspec]]
    except (OSError, StopIteration, ValueError, IndexError):
        return None


def read_results(directory, index=None):
    """Returns the results with velocities, specific energy and mass fractions.

    Pressure is relative to the initial pressure in cont.dat. Mass fractions
    are as stored, so they can be slightly negative.
    """
    stored = read_conserved(directory, index)
    source = stored.columns
    density = source["density"]

    def per_mass(name):
        return [value / rho for value, rho in zip(source[name], density)]

    columns = collections.OrderedDict(
        (name, source[name]) for name in ("x", "y", "z", "cell_size",
                                          "density", "temperature",
                                          "pressure"))
    for axis in "xyz":
        columns["velocity_" + axis] = per_mass("momentum_" + axis)
    columns["energy"] = per_mass("energy")
    species = [name for name in source if name.startswith("species_")]
    names = species_names(directory, len(species)) or species
    for name, stored_name in zip(names, species):
        columns[name] = per_mass(stored_name)
    return Results(stored.time, stored.ndims, columns)


def label(name):
    if name == "pressure":
        return "Relative pressure (Pa)"
    text = name.replace("_", " ")
    if name in UNITS:
        return "%s (%s)" % (text[0].upper() + text[1:], UNITS[name])
    return "%s mass fraction" % text


def choose_fields(results, requested):
    available = list(results.columns)[3:]
    if not requested:
        return available[1:]
    fields = [name.strip() for name in requested.split(",")]
    for name in fields:
        if name not in available:
            raise ResultsError("no field called %s; available: %s"
                               % (name, ", ".join(available)))
    return fields


def print_summary(results, fields):
    size = results.columns["cell_size"]
    volume = [length ** results.ndims for length in size]
    total = math.fsum(volume)
    print("Time: %.6e s   Dimensions: %d   Cells: %d   Cell size: %.3e to "
          "%.3e m" % (results.time, results.ndims, len(size), min(size),
                      max(size)))
    print("%-26s %14s %14s %14s" % ("Field", "Minimum", "Maximum", "Mean"))
    for name in fields:
        values = results.columns[name]
        mean = math.fsum(v * w for v, w in zip(values, volume)) / total
        unit = " (%s)" % UNITS[name] if name in UNITS else ""
        print("%-26s %14.6e %14.6e %14.6e"
              % (name + unit, min(values), max(values), mean))


def take_slice(results, request):
    """Keeps the cells that a plane such as z=0.005 passes through."""
    match = re.match(r"([xyz])=(.+)$", request)
    try:
        axis, position = match.group(1), float(match.group(2))
    except (AttributeError, ValueError):
        raise ResultsError("write a slice as, for example, z=0.005")
    centres = results.columns[axis]
    sizes = results.columns["cell_size"]
    keep = [i for i, (centre, size) in enumerate(zip(centres, sizes))
            if centre - 0.5 * size <= position < centre + 0.5 * size]
    if not keep:
        raise ResultsError("the plane %s is outside the domain" % request)
    columns = collections.OrderedDict(
        (name, [values[i] for i in keep])
        for name, values in results.columns.items())
    return axis, results._replace(columns=columns)


def write_csv(results, fields, path):
    names = ["x", "y", "z", "cell_size"] + fields
    with open(path, "w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(names)
        writer.writerows(zip(*(results.columns[name] for name in names)))


def draw_plot(results, fields, normal, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib import pyplot
        from matplotlib.collections import PolyCollection
        from matplotlib.colors import LinearSegmentedColormap
    except ImportError:
        raise ResultsError("plotting needs Matplotlib: "
                           "sudo apt install python3-matplotlib")
    pyplot.rcParams.update({
        "font.family": "serif", "font.size": 12, "axes.edgecolor": "#c2c2c2",
        "font.serif": ["Times New Roman", "Liberation Serif", "STIXGeneral",
                       "DejaVu Serif"]})
    ncolumn = min(len(fields), 3)
    nrow = -(-len(fields) // ncolumn)
    figure, grid = pyplot.subplots(nrow, ncolumn, squeeze=False,
                                   figsize=(5.0 * ncolumn, 4.2 * nrow))
    axes = list(grid.flat)
    for unused in axes[len(fields):]:
        unused.set_visible(False)
    columns = results.columns
    if results.ndims == 1:
        x = [1.0e3 * value for value in columns["x"]]
        for plot, name in zip(axes, fields):
            plot.plot(x, columns[name], color="#257de0", linewidth=2)
            plot.set(xlabel="x (mm)", ylabel=label(name))
            plot.grid(color="#e7e7e7", linewidth=0.8)
            plot.spines[["top", "right"]].set_visible(False)
    else:
        across, up = [axis for axis in "xyz" if axis != normal]
        squares = []
        for a, b, size in zip(columns[across], columns[up],
                              columns["cell_size"]):
            a, b, half = 1.0e3 * a, 1.0e3 * b, 0.5e3 * size
            squares.append([(a - half, b - half), (a + half, b - half),
                            (a + half, b + half), (a - half, b + half)])
        one_sign = LinearSegmentedColormap.from_list(
            "one_sign", ["#cce3fd", "#338ced", "#0e3d7e"])
        two_signs = LinearSegmentedColormap.from_list(
            "two_signs", ["#1b64be", "#84b9f3", "#efefef", "#f6ab85",
                          "#c04a10"])
        for plot, name in zip(axes, fields):
            values = columns[name]
            cells = PolyCollection(squares, array=values, edgecolors="face",
                                   linewidths=0.2)
            if min(values) < 0.0 < max(values):
                limit = max(abs(value) for value in values)
                cells.set(cmap=two_signs, clim=(-limit, limit))
            else:
                cells.set_cmap(one_sign)
            plot.add_collection(cells)
            plot.autoscale_view()
            plot.margins(0)
            plot.set(xlabel=across + " (mm)", ylabel=up + " (mm)",
                     aspect="equal")
            figure.colorbar(cells, ax=plot, label=label(name))
    figure.tight_layout()
    figure.savefig(path, dpi=150, facecolor="white")
    pyplot.close(figure)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("directory", help="run directory")
    parser.add_argument("--index", type=int,
                        help="which set of results to read (default: last)")
    parser.add_argument("--fields",
                        help="names separated by commas (default: all, or\n"
                             "temperature and velocity_x for a plot)")
    parser.add_argument("--slice", metavar="AXIS=POSITION",
                        help="plane in metres, such as z=0.005 (a 3D plot\n"
                             "uses the middle in z by default)")
    parser.add_argument("--csv", metavar="FILE", help="write the cells here")
    parser.add_argument("--plot", metavar="FILE",
                        help="draw a plot here (.png, .pdf or .svg)")
    options = parser.parse_args()
    try:
        results = read_results(options.directory, options.index)
        fields = choose_fields(results, options.fields)
        normal = "z"
        if options.slice:
            if results.ndims != 3:
                raise ResultsError("a slice needs 3D results")
            normal, results = take_slice(results, options.slice)
        print_summary(results, fields)
        if options.csv:
            write_csv(results, fields, options.csv)
            print("Wrote " + options.csv)
        if options.plot:
            if results.ndims == 3 and not options.slice:
                z, size = results.columns["z"], results.columns["cell_size"]
                top = max(a + 0.5 * b for a, b in zip(z, size))
                normal, results = take_slice(results, "z=%.17g" % (0.5 * top))
            if not options.fields:
                fields = ["temperature", "velocity_x"]
            draw_plot(results, fields, normal, options.plot)
            print("Wrote " + options.plot)
    except (ResultsError, OSError) as error:
        sys.exit("extract_results.py: %s" % error)


if __name__ == "__main__":
    main()
