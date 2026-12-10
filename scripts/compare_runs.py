#!/usr/bin/env python3
"""Compare two recorded runs of the same config, file by file and value by value.

Default mode is BITWISE: every recorded number must be identical. Use it to show that
a refactor did not change the results (e.g. the dimension template with D = 2).
With --rtol/--atol, numbers may differ within |a - b| <= atol + rtol * |b|; use it
only for changes that are expected to alter roundoff (e.g. a new summation order).

Compared (recursively): every .csv, .json and .jsonl file the simulator writes.
Skipped: wall-clock timings and the git commit, which change on every run without
any physics change, and the folders/files added by run_experiment.sh (provenance).
config.json and metadata.json describe the run rather than its results; differences
there are printed as notes and do not fail the comparison.

Exit status: 0 = equal (within tolerance), 1 = results differ, 2 = usage error.
"""
import argparse
import csv
import json
import math
import pathlib
import sys

IGNORED_KEYS = {"wall_seconds", "step_wall_seconds", "source_commit_at_configure"}
IGNORED_PATHS = {"source", "plots", "provenance.json"}
DESCRIPTION_FILES = {"config.json", "metadata.json"}
MAX_REPORTED = 10  # differences printed per file


class Comparison:
    def __init__(self, rtol, atol):
        self.rtol, self.atol = rtol, atol
        self.differences = []  # (location, a, b)
        self.max_relative = 0.0

    def numbers(self, location, a, b):
        """Bitwise unless a tolerance was given. NaN equals NaN (same failure, same output)."""
        if a == b or (math.isnan(a) and math.isnan(b)):
            return
        if math.isfinite(a) and math.isfinite(b):
            # Relative to the larger magnitude, so a value vs 0 reports 1, not ~1e300.
            self.max_relative = max(self.max_relative, abs(a - b) / max(abs(a), abs(b)))
            if abs(a - b) <= self.atol + self.rtol * abs(b):
                return
        self.differences.append((location, a, b))

    def values(self, location, a, b):
        """Compare parsed JSON values recursively, skipping ignored keys."""
        if isinstance(a, bool) or isinstance(b, bool) or not _is_number(a) or not _is_number(b):
            if isinstance(a, dict) and isinstance(b, dict):
                for key in sorted(set(a) | set(b)):
                    if key in IGNORED_KEYS:
                        continue
                    if key not in a or key not in b:
                        self.differences.append((f"{location}.{key}", a.get(key, "<missing>"),
                                                 b.get(key, "<missing>")))
                    else:
                        self.values(f"{location}.{key}", a[key], b[key])
            elif isinstance(a, list) and isinstance(b, list):
                if len(a) != len(b):
                    self.differences.append((f"{location} length", len(a), len(b)))
                for index, (x, y) in enumerate(zip(a, b)):
                    self.values(f"{location}[{index}]", x, y)
            elif a != b:
                self.differences.append((location, a, b))
        else:
            self.numbers(location, float(a), float(b))


def _is_number(value):
    return isinstance(value, (int, float))


def _cell_number(text):
    try:
        return float(text)
    except ValueError:
        return None


def read_json_documents(path):
    """A .json file holds one document; a .jsonl file holds one per line or pretty block."""
    text, decoder, documents, position = path.read_text(), json.JSONDecoder(), [], 0
    while True:
        while position < len(text) and text[position].isspace():
            position += 1
        if position == len(text):
            return documents
        document, position = decoder.raw_decode(text, position)
        documents.append(document)


def compare_csv(path_a, path_b, comparison):
    with open(path_a, newline="") as fa, open(path_b, newline="") as fb:
        rows_a, rows_b = list(csv.reader(fa)), list(csv.reader(fb))
    if not rows_a or not rows_b:
        if rows_a != rows_b:
            comparison.differences.append(("file", len(rows_a), len(rows_b)))
        return
    header_a, header_b = rows_a[0], rows_b[0]
    if header_a != header_b:
        comparison.differences.append(("header", ",".join(header_a), ",".join(header_b)))
        return
    if len(rows_a) != len(rows_b):
        comparison.differences.append(("row count", len(rows_a) - 1, len(rows_b) - 1))
    for row, (cells_a, cells_b) in enumerate(zip(rows_a[1:], rows_b[1:]), start=1):
        for column, x, y in zip(header_a, cells_a, cells_b):
            if column in IGNORED_KEYS or x == y:
                continue
            number_x, number_y = _cell_number(x), _cell_number(y)
            location = f"row {row}, {column}"
            if number_x is None or number_y is None:
                comparison.differences.append((location, x, y))
            else:
                comparison.numbers(location, number_x, number_y)


def compare_file(path_a, path_b, rtol, atol):
    comparison = Comparison(rtol, atol)
    if path_a.suffix == ".csv":
        compare_csv(path_a, path_b, comparison)
    elif path_a.suffix in (".json", ".jsonl"):
        comparison.values("", read_json_documents(path_a), read_json_documents(path_b))
    elif path_a.read_bytes() != path_b.read_bytes():
        comparison.differences.append(("bytes", "differ", ""))
    return comparison


def result_files(run):
    files = set()
    for path in run.rglob("*"):
        relative = path.relative_to(run)
        if path.is_file() and not (set(relative.parts) & IGNORED_PATHS):
            files.add(relative)
    return files


def compare_runs(run_a, run_b, rtol=0.0, atol=0.0, quiet=False):
    """Return True if all result files agree. Prints a report unless quiet."""
    files_a, files_b = result_files(run_a), result_files(run_b)
    ok = True
    for missing in sorted(files_a ^ files_b):
        ok = False
        owner = run_a if missing in files_a else run_b
        print(f"  ONLY IN {owner}: {missing}")
    differing_files, compared, max_relative = 0, 0, 0.0
    for relative in sorted(files_a & files_b):
        comparison = compare_file(run_a / relative, run_b / relative, rtol, atol)
        compared += 1
        description = relative.name in DESCRIPTION_FILES and relative.parent == pathlib.Path(".")
        # Only result files count towards the reported maximum; description files are notes.
        if not description:
            max_relative = max(max_relative, comparison.max_relative)
        if not comparison.differences:
            continue
        if not description:
            ok = False
            differing_files += 1
        if quiet and not description:
            continue
        label = "NOTE (description file, not a failure)" if description else "DIFFERS"
        print(f"  {label}: {relative} ({len(comparison.differences)} values)")
        for location, a, b in comparison.differences[:MAX_REPORTED]:
            print(f"      {location}: {a!r} vs {b!r}")
        if len(comparison.differences) > MAX_REPORTED:
            print(f"      ... {len(comparison.differences) - MAX_REPORTED} more")
    mode = "bitwise" if rtol == 0.0 and atol == 0.0 else f"rtol={rtol:g}, atol={atol:g}"
    verdict = "EQUAL" if ok else f"DIFFERENT ({differing_files} result files)"
    print(f"  {verdict}: {compared} files compared ({mode}); max relative difference {max_relative:.3g}")
    return ok


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_a", type=pathlib.Path, help="reference output folder")
    parser.add_argument("run_b", type=pathlib.Path, help="output folder to check")
    parser.add_argument("--rtol", type=float, default=0.0, help="relative tolerance (default 0: bitwise)")
    parser.add_argument("--atol", type=float, default=0.0, help="absolute tolerance (default 0)")
    parser.add_argument("--quiet", action="store_true", help="print only failures and the verdict")
    args = parser.parse_args()
    for run in (args.run_a, args.run_b):
        if not (run / "summary.json").is_file():
            print(f"Not a recorded run (no summary.json): {run}", file=sys.stderr)
            return 2
    return 0 if compare_runs(args.run_a, args.run_b, args.rtol, args.atol, args.quiet) else 1


if __name__ == "__main__":
    sys.exit(main())
