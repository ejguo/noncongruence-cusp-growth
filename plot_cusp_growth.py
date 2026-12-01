#!/usr/bin/env python3
"""Plot coefficient growth for cusp forms in the noncongruence database.

The database stores each basis element as a Sage-style symbolic q-series.  This
script evaluates the coefficients under the complex embedding recorded in the
same JSON file, plots their absolute values, and overlays the comparison curve

    d(n) n^((k - 1) / 2),

where d(n) is the divisor-counting function and k is the weight.
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import random
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Mapping, Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np


mp.mp.dps = 80


class ParseError(ValueError):
    """Raised when a database expression is outside the supported grammar."""


@dataclass(frozen=True)
class ParsedForm:
    source_file: Path
    passport: str
    subgroup_index: Optional[int]
    genus: Optional[int]
    weight: int
    form_index: int
    q_width: int
    coefficients: Mapping[int, complex]


def _safe_number(expression: str, names: Mapping[str, mp.mpc]) -> mp.mpc:
    """Evaluate the small arithmetic grammar used by the database.

    Supported operations are +, -, *, /, integer powers, parentheses, and the
    names ``u``, ``v``, and ``I``.  No Python builtins or function calls are
    available.
    """

    normalized = expression.replace("?", "").replace("^", "**").strip()
    if not normalized:
        raise ParseError("empty numeric expression")

    try:
        tree = ast.parse(normalized, mode="eval")
    except SyntaxError as exc:
        raise ParseError(f"invalid expression: {expression!r}") from exc

    def evaluate(node: ast.AST) -> mp.mpc:
        if isinstance(node, ast.Expression):
            return evaluate(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return mp.mpc(mp.mpf(str(node.value)))
        if isinstance(node, ast.Name) and node.id in names:
            return mp.mpc(names[node.id])
        if isinstance(node, ast.UnaryOp):
            value = evaluate(node.operand)
            if isinstance(node.op, ast.UAdd):
                return value
            if isinstance(node.op, ast.USub):
                return -value
        if isinstance(node, ast.BinOp):
            left = evaluate(node.left)
            right = evaluate(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            if isinstance(node.op, ast.Pow):
                if abs(mp.im(right)) > mp.mpf("1e-60"):
                    raise ParseError("complex exponents are not supported")
                exponent = mp.re(right)
                if exponent == int(exponent):
                    return left ** int(exponent)
                return left ** exponent
        raise ParseError(f"unsupported syntax in expression: {expression!r}")

    return evaluate(tree)


def parse_complex_approximation(value: str) -> mp.mpc:
    """Parse a Sage numeric approximation such as ``1.2? - 0.3?*I``."""

    return _safe_number(value, {"I": mp.mpc(0, 1)})


def parse_embeddings(record: Mapping[str, object]) -> Tuple[mp.mpc, mp.mpc, mp.mpc]:
    """Return the database's selected numerical values of v, u, and w."""

    kv = str(record.get("Kv", ""))
    match = re.search(r"\bwith v\s*=\s*(.+)$", kv)
    if match:
        v = parse_complex_approximation(match.group(1))
    elif re.search(r"defining polynomial\s+x\s*-\s*1\b", kv):
        v = mp.mpc(1)
    else:
        raise ParseError(f"could not find the chosen embedding of v in {kv!r}")

    u_text = record.get("u")
    if not isinstance(u_text, str):
        raise ParseError("database entry has no numerical embedding for u")
    u = parse_complex_approximation(u_text)

    extension_field = str(record.get("L", ""))
    w_match = re.search(r"\bwith w\s*=\s*(.+)$", extension_field)
    if w_match:
        w = parse_complex_approximation(w_match.group(1))
    elif re.search(r"defining polynomial\s+x\s*-\s*1\b", extension_field):
        w = mp.mpc(1)
    else:
        # In many entries the displayed generator u is also the generator of L.
        w = u
    return v, u, w


def split_top_level_list(value: str) -> List[str]:
    """Split a Sage list without splitting inside parentheses."""

    text = value.strip()
    if not (text.startswith("[") and text.endswith("]")):
        raise ParseError("cuspforms_pretty is not a Sage list")
    body = text[1:-1].strip()
    if not body:
        return []

    pieces: List[str] = []
    depth = 0
    start = 0
    for position, character in enumerate(body):
        if character in "([{":
            depth += 1
        elif character in ")]}":
            depth -= 1
            if depth < 0:
                raise ParseError("unbalanced delimiters in cusp-form list")
        elif character == "," and depth == 0:
            pieces.append(body[start:position].strip())
            start = position + 1
    if depth != 0:
        raise ParseError("unbalanced delimiters in cusp-form list")
    pieces.append(body[start:].strip())
    return pieces


def _split_series_terms(series: str) -> List[str]:
    pieces: List[str] = []
    depth = 0
    start = 0
    for position, character in enumerate(series):
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
        elif character in "+-" and depth == 0 and position > start:
            previous = series[position - 1]
            if previous not in "eE^":
                pieces.append(series[start:position].strip())
                start = position
    pieces.append(series[start:].strip())
    return [piece for piece in pieces if piece]


def parse_q_series(
    series: str, v: mp.mpc, u: mp.mpc, w: Optional[mp.mpc] = None
) -> Tuple[int, Dict[int, complex]]:
    """Parse one Sage q-series and return its cusp width and coefficients."""

    q_match = re.search(r"q_(\d+)", series)
    if not q_match:
        raise ParseError("q-series does not contain a q_N variable")
    q_width = int(q_match.group(1))
    q_pattern = re.compile(rf"q_{q_width}(?:\^(\d+))?")
    coefficients: Dict[int, complex] = {}
    names = {"I": mp.mpc(0, 1), "u": u, "v": v, "w": w if w is not None else u}

    for term in _split_series_terms(series):
        if term.lstrip("+- ").startswith("O("):
            continue
        match = q_pattern.search(term)
        if not match:
            if term.strip("+ -"):
                raise ParseError(f"term has no q variable: {term!r}")
            continue

        exponent = int(match.group(1) or 1)
        coefficient_text = term[: match.start()].strip()
        if coefficient_text.endswith("*"):
            coefficient_text = coefficient_text[:-1].rstrip()
        if coefficient_text in ("", "+"):
            coefficient = mp.mpc(1)
        elif coefficient_text == "-":
            coefficient = mp.mpc(-1)
        else:
            coefficient = _safe_number(coefficient_text, names)
        coefficients[exponent] = complex(coefficient)

    return q_width, coefficients


def _database_location(path: Path, database_root: Path) -> Tuple[Optional[int], Optional[int]]:
    try:
        relative = path.relative_to(database_root)
    except ValueError:
        return None, None
    if len(relative.parts) < 3:
        return None, None
    try:
        return int(relative.parts[0]), int(relative.parts[1])
    except ValueError:
        return None, None


def forms_in_file(path: Path, database_root: Path) -> Iterator[ParsedForm]:
    with path.open("r", encoding="utf-8") as source:
        record = json.load(source)
    if not isinstance(record, dict):
        raise ParseError("database JSON root is not an object")

    v, u, w = parse_embeddings(record)
    q_expansions = record.get("q_expansions", {})
    if not isinstance(q_expansions, dict):
        return

    subgroup_index, genus = _database_location(path, database_root)
    for weight_text, weight_record in sorted(q_expansions.items(), key=lambda item: int(item[0])):
        weight = int(weight_text)
        if weight <= 0 or not isinstance(weight_record, dict):
            continue
        cuspforms = weight_record.get("cuspforms_pretty")
        if not isinstance(cuspforms, str):
            continue
        for form_index, series in enumerate(split_top_level_list(cuspforms), start=1):
            q_width, coefficients = parse_q_series(series, v=v, u=u, w=w)
            yield ParsedForm(
                source_file=path,
                passport=path.stem,
                subgroup_index=subgroup_index,
                genus=genus,
                weight=weight,
                form_index=form_index,
                q_width=q_width,
                coefficients=coefficients,
            )


def divisor_counts(maximum: int) -> np.ndarray:
    counts = np.zeros(maximum + 1, dtype=float)
    for divisor in range(1, maximum + 1):
        counts[divisor::divisor] += 1.0
    return counts


def ramanujan_comparison(weight: int, maximum: int) -> np.ndarray:
    n = np.arange(maximum + 1, dtype=float)
    comparison = np.zeros(maximum + 1, dtype=float)
    comparison[1:] = divisor_counts(maximum)[1:] * n[1:] ** ((weight - 1) / 2)
    return comparison


def _slug(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "-", value).strip("-")


def plot_form(form: ParsedForm, output_directory: Path, max_n: int, dpi: int) -> Dict[str, object]:
    available_n = max(form.coefficients, default=0)
    plotted_n = min(max_n, available_n)
    if plotted_n < 1:
        raise ParseError("cusp form has no positive-index coefficients")

    n = np.arange(1, plotted_n + 1)
    magnitudes = np.array([abs(form.coefficients.get(int(index), 0j)) for index in n])
    bound = ramanujan_comparison(form.weight, plotted_n)[1:]
    visible_magnitudes = magnitudes.astype(float)
    visible_magnitudes[visible_magnitudes == 0] = np.nan

    figure, axis = plt.subplots(figsize=(9.0, 5.2), constrained_layout=True)
    axis.plot(n, visible_magnitudes, color="#1f5aa6", linewidth=1.0, alpha=0.9, label=r"$|a_n|$")
    axis.scatter(n, visible_magnitudes, color="#1f5aa6", s=8, alpha=0.65)
    axis.plot(
        n,
        bound,
        color="#b24a2f",
        linewidth=1.7,
        linestyle="--",
        label=r"$d(n)n^{(k-1)/2}$",
    )
    axis.set_yscale("log")
    axis.set_xlabel(r"coefficient index $n$")
    axis.set_ylabel("magnitude (log scale)")
    axis.set_title(
        f"{form.passport}\nweight {form.weight}, cusp form {form.form_index}, "
        rf"$q_{{{form.q_width}}}$-expansion"
    )
    axis.grid(True, which="both", color="#d9d9d9", linewidth=0.55, alpha=0.8)
    axis.legend(loc="best", frameon=False)

    location = "unknown"
    if form.subgroup_index is not None and form.genus is not None:
        location = f"index-{form.subgroup_index}_genus-{form.genus}"
    filename = (
        f"{location}_{_slug(form.passport)}_weight-{form.weight}_"
        f"form-{form.form_index:02d}.png"
    )
    output_directory.mkdir(parents=True, exist_ok=True)
    output_path = output_directory / filename
    figure.savefig(output_path, dpi=dpi, facecolor="white")
    plt.close(figure)

    nonzero = magnitudes[magnitudes > 0]
    ratios = np.divide(magnitudes, bound, out=np.zeros_like(magnitudes), where=bound > 0)
    first_nonzero = next((int(index) for index in n if magnitudes[index - 1] > 0), None)
    return {
        "source_file": str(form.source_file.relative_to(form.source_file.parents[2]))
        if len(form.source_file.parents) >= 3
        else str(form.source_file),
        "passport": form.passport,
        "subgroup_index": form.subgroup_index,
        "genus": form.genus,
        "weight": form.weight,
        "form_index": form.form_index,
        "q_width": form.q_width,
        "available_n": available_n,
        "plotted_n": plotted_n,
        "nonzero_coefficients": int(nonzero.size),
        "first_nonzero_n": first_nonzero,
        "max_abs_coefficient": float(np.max(nonzero)) if nonzero.size else 0.0,
        "max_bound_ratio": float(np.max(ratios)),
        "output_file": output_path.name,
    }


def database_files(database_root: Path) -> Iterable[Path]:
    if database_root.is_file():
        if database_root.suffix.lower() != ".json":
            raise ValueError("the input file must have a .json suffix")
        return [database_root]
    return sorted(database_root.rglob("*.json"))


def write_manifest(rows: Sequence[Mapping[str, object]], path: Path) -> None:
    fieldnames = [
        "source_file",
        "passport",
        "subgroup_index",
        "genus",
        "weight",
        "form_index",
        "q_width",
        "available_n",
        "plotted_n",
        "nonzero_coefficients",
        "first_nonzero_n",
        "max_abs_coefficient",
        "max_bound_ratio",
        "output_file",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path, help="database root or one database JSON file")
    parser.add_argument("--output", type=Path, default=Path("plots"), help="plot output directory")
    parser.add_argument("--max-n", type=int, default=250, help="largest coefficient index to plot")
    parser.add_argument("--dpi", type=int, default=130, help="PNG resolution")
    parser.add_argument("--limit", type=int, default=None, help="stop after this many plots")
    parser.add_argument(
        "--shuffle-seed",
        type=int,
        default=None,
        help="deterministically shuffle database files before plotting (useful for galleries)",
    )
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="report malformed files/forms and continue instead of stopping",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    database_root = args.database.resolve()
    output_directory = args.output.resolve()
    if args.max_n < 1:
        raise SystemExit("--max-n must be positive")
    if args.limit is not None and args.limit < 1:
        raise SystemExit("--limit must be positive")

    rows: List[Mapping[str, object]] = []
    failures = 0
    paths = list(database_files(database_root))
    if args.shuffle_seed is not None:
        random.Random(args.shuffle_seed).shuffle(paths)

    for path in paths:
        try:
            for form in forms_in_file(path, database_root):
                row = plot_form(form, output_directory, max_n=args.max_n, dpi=args.dpi)
                rows.append(row)
                print(f"[{len(rows):04d}] {row['output_file']}")
                if args.limit is not None and len(rows) >= args.limit:
                    break
            if args.limit is not None and len(rows) >= args.limit:
                break
        except Exception as exc:
            failures += 1
            print(f"error: {path}: {exc}", file=sys.stderr)
            if not args.keep_going:
                raise

    manifest_path = output_directory.parent / "manifest.csv"
    write_manifest(rows, manifest_path)
    print(f"wrote {len(rows)} plots and {manifest_path}")
    if failures:
        print(f"completed with {failures} skipped database files", file=sys.stderr)
    return 0 if rows else 1


if __name__ == "__main__":
    raise SystemExit(main())
