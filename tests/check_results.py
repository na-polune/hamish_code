#!/usr/bin/env python3
"""Checks HAMISH results files. Called by run_tests.sh.

    check_results.py reference DIRECTORY CASE [--update]
    check_results.py conserved DIRECTORY
    check_results.py same DIRECTORY DIRECTORY

Every number is compared relative to the largest value of its field.
"""

import glob
import json
import math
import os
import sys

# Changing the compiler optimisation moves the results by less than 1e-7.
REFERENCE_TOLERANCE = 1.0e-6
# Conservation and process count should only show round-off.
ROUND_OFF_TOLERANCE = 1.0e-10

FIELDS = ["level_set", "density", "energy", "temperature", "pressure",
          "momentum_x", "momentum_y", "momentum_z"]


def read_results(directory, index):
    """Returns the elapsed time and a list of cells sorted by position.

    Each cell is (position, volume, field values). Results files hold the
    processor rank followed by a one-digit index, so files from all ranks are
    joined here.
    """
    names = sorted(glob.glob(os.path.join(directory, "reso*%d.res" % index)))
    if not names:
        raise SystemExit("      no results file %d in %s" % (index, directory))
    cells = []
    for name in names:
        with open(name) as results:
            values = results.read().split()
        lengths = [float(value) for value in values[2:5]]
        base_size = float(values[5])
        ncell, nspec = int(values[8]), int(values[9])
        time = float(values[10])
        ncolumn = 4 + len(FIELDS) + nspec
        data = values[14:]
        if len(data) != ncolumn * ncell:
            raise SystemExit("      unexpected length: %s" % name)
        columns = [[float(value) for value in data[i * ncell:(i + 1) * ncell]]
                   for i in range(ncolumn)]
        ndims = sum(1 for length in lengths if length > 0.0)
        for cell in zip(*columns):
            volume = (base_size / 2.0 ** cell[0]) ** ndims
            cells.append((cell[1:4], volume, cell[4:]))
    cells.sort(key=lambda cell: cell[0])
    return time, cells


def field_names(cells):
    nspec = len(cells[0][2]) - len(FIELDS)
    return FIELDS + ["species_%02d" % (i + 1) for i in range(nspec)]


def summarise(time, cells):
    """Reduces the solution to a few numbers for each field.

    The first moment in x detects a change in position that leaves the mean,
    root mean square and extremes unchanged.
    """
    total = math.fsum(volume for _, volume, _ in cells)
    length = max(position[0] for position, _, _ in cells)
    summary = {"time": time, "cells": len(cells), "fields": {}}
    for i, name in enumerate(field_names(cells)):
        values = [fields[i] for _, _, fields in cells]
        summary["fields"][name] = {
            "min": min(values),
            "max": max(values),
            "mean": math.fsum(
                c[1] * c[2][i] for c in cells) / total,
            "rms": math.sqrt(math.fsum(
                c[1] * c[2][i] ** 2 for c in cells) / total),
            "x_moment": math.fsum(
                c[1] * c[2][i] * c[0][0] for c in cells) / (total * length),
        }
    return summary


def report(problems):
    for problem in problems[:8]:
        print("      " + problem)
    if len(problems) > 8:
        print("      and %d more" % (len(problems) - 8))
    return 1 if problems else 0


def differs(value, expected, scale, tolerance):
    # Written so that NaN counts as a difference.
    return not abs(value - expected) <= tolerance * scale + 1.0e-12


def check_reference(directory, case, update):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "references", case + ".json")
    result = summarise(*read_results(directory, 1))
    if update:
        with open(path, "w") as reference:
            json.dump(result, reference, indent=1)
            reference.write("\n")
        return 0
    with open(path) as reference:
        expected = json.load(reference)
    problems = []
    if result["cells"] != expected["cells"]:
        problems.append("cells: %d, expected %d"
                        % (result["cells"], expected["cells"]))
    if differs(result["time"] / expected["time"], 1.0, 1.0,
               REFERENCE_TOLERANCE):
        problems.append("time: %.9e, expected %.9e"
                        % (result["time"], expected["time"]))
    if result["fields"].keys() != expected["fields"].keys():
        problems.append("the number of species has changed")
        return report(problems)
    for name, numbers in expected["fields"].items():
        scale = max(abs(numbers["min"]), abs(numbers["max"]))
        for key, number in numbers.items():
            value = result["fields"][name][key]
            if differs(value, number, scale, REFERENCE_TOLERANCE):
                problems.append("%s %s: %.9e, expected %.9e"
                                % (name, key, value, number))
    return report(problems)


def check_conserved(directory):
    problems = []
    _, before = read_results(directory, 0)
    _, after = read_results(directory, 1)
    for name in ("density", "energy"):
        i = FIELDS.index(name)
        start = math.fsum(c[1] * c[2][i] for c in before)
        end = math.fsum(c[1] * c[2][i] for c in after)
        if differs(end / start, 1.0, 1.0, ROUND_OFF_TOLERANCE):
            problems.append("total %s changed by a factor of %.12f"
                            % (name, end / start))
    return report(problems)


def check_same(first, second):
    _, one = read_results(first, 1)
    _, two = read_results(second, 1)
    if [c[0] for c in one] != [c[0] for c in two]:
        return report(["the meshes are different"])
    problems = []
    for i, name in enumerate(field_names(one)):
        scale = max(abs(c[2][i]) for c in one)
        gaps = [abs(a[2][i] - b[2][i]) for a, b in zip(one, two)]
        largest = max(gaps, key=lambda gap: (gap != gap, gap))
        if differs(largest, 0.0, scale, ROUND_OFF_TOLERANCE):
            problems.append("%s differs by up to %.3e" % (name, largest))
    return report(problems)


def main(arguments):
    if len(arguments) in (3, 4) and arguments[0] == "reference":
        return check_reference(arguments[1], arguments[2],
                               arguments[3:] == ["--update"])
    if len(arguments) == 2 and arguments[0] == "conserved":
        return check_conserved(arguments[1])
    if len(arguments) == 3 and arguments[0] == "same":
        return check_same(arguments[1], arguments[2])
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
