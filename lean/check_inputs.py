"""Check agreement between Lean constants and the Python certificates.

This script checks the grid and numerical inputs. Use run_lean.py to verify
the Lean theorems and bounds/converse/verify.py for all three scalar tests.
"""
import ast
from fractions import Fraction
from pathlib import Path
import re
from runpy import run_path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def source(name):
    return (HERE / (name + ".lean")).read_text(encoding="utf-8")


def table(name, label):
    block = source(name).split("def " + label + " : List ", 1)[1].split(":= [", 1)[1].split("]", 1)[0]
    return [tuple(map(int, s.split(","))) for s in re.findall("⟨([^⟩]+)⟩", block)]


def check_rectangles(cert):
    unscaled = source("A1")
    parts = re.findall(r"def band(\d+) .*?cover 850 0 \[(.*?)\]", unscaled, re.S)
    assert len(parts) == len(cert["MOMENT_L"]) - 1 == 7
    grid = unscaled.split("def grid : Bool := cover 2500 0 [", 1)[1].split("]", 1)[0]
    endpoints = re.findall(r"\((\d+), band(\d+)\)", grid)
    assert len(endpoints) == len(parts)
    assert cert["MOMENT_X"][0] == cert["MOMENT_L"][0] == 0
    for i, ((band, body), (end, index)) in enumerate(zip(parts, endpoints, strict=True)):
        assert i == int(band) == int(index)
        assert Fraction(int(end), 10000) == cert["MOMENT_L"][i + 1]
        stops = re.findall(r"\((\d+), fun xl xh => cell lo hi xl xh ", body)
        assert len(stops) == 20
        assert [Fraction(int(x), 10000) for x in stops] == cert["MOMENT_X"][1:]
    print("PASS. Endpoints for all 140 unscaled rectangles match.")


def check_rows(cert):
    rows = table("Rows", "rows")
    assert len(rows) == 129
    assert table("Repeat", "prices") == [(i, p, t) for i, _, p, t in rows]
    bands = table("Repeat", "bands")
    assert [j for j, _ in bands] == list(range(212, 250, 2))
    for j, root in bands:
        assert cert["sqrt"](1 - 4 * Fraction(j, 1000)) == Fraction(root, 10**12)
    for i, (w, f, p, t) in enumerate(rows):
        assert i == w
        assert cert["fdown"](Fraction(i, 128)) == Fraction(f, 10**12)
        assert cert["tensor_price"](i) == Fraction(p, 10**16)
        assert cert["row"](i) == Fraction(t, 10**16)
    print("PASS. All 19 bands and 129 rows of roots and tensor bounds match.")


def check_span():
    code = ast.parse((ROOT / "bounds" / "span.py").read_bytes())
    tests = next(ast.literal_eval(n.value) for n in code.body if isinstance(n, ast.Assign)
                 and getattr(n.targets[0], "id", None) == "TESTS")
    count = 0
    for idx in (0, 11):
        for label, expected in zip(("z", "b"), tests[idx], strict=True):
            marker = f"def {label}{idx} : List Int := ["
            block = source("Span").split(marker, 1)[1].split("]", 1)[0]
            assert tuple(map(int, block.strip().split(","))) == expected
            count += len(expected)
    assert count == 185
    print("PASS. All 185 integers from the two weight-span tests match.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    verifier = run_path(str(ROOT / "bounds" / "converse" / "verify.py"))
    check_rectangles(verifier)
    check_rows(verifier)
    check_span()
