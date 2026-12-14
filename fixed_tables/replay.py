"""Regenerate the fixed tables of Section V-A and verify the selection in Part M.1.

Run python -IB fixed_tables/replay.py from the artifact root. Use --trace
to show the stopping condition and sweep count for every search stage.
"""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EXPECTED = HERE / "expected"
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT))
from quick_tables import fixed, v

if not __debug__:
    raise RuntimeError("Enable assertions (omit -O).")

# Each run uses the newly generated input. The final field hashes the
# checkpoint lines joined with LF, without the final line terminator.
COMPANION_SHA256 = "d5d828078f090096b6042a2c3b8f35141a01be0b80419e183fb9e90ad689650d"
CASES = (
    ("masks_1024.bin", (), "optimized.bin", DATA / "mean.bin",
     "31519108a517253322c75d3ed3d5082c0d6e26b1a63cd63dd6ee686b122f17ab"),
    ("masks_1024.bin", ("--keep-worst",), "companion.bin",
     None,
     "5a490838e5066cb5a0f0cb265d35e2d03b3a180c9dfa1f81e9f80634fd94544e"),
    ("companion.bin", ("--cap-nanobits", "20000", "bank20000.bin"),
     "bank20000.bin", DATA / "ineligible.bin",
     "be5e0fd5cf2097d944d7cbe7bc97f2ea4fdf7012ffb59760f3374a8959ec216f"),
    ("companion.bin", ("--cap-nanobits", "24000", "bank24000.bin"),
     "bank24000.bin", DATA / "capped.bin",
     "1a6efbc2b7e6fa3cf1cdcb7eb6dc4727697bc135e8ab29c734d6106ac281a4f6"),
    ("companion.bin", ("--cap-nanobits", "30000", "bank30000.bin"),
     "bank30000.bin", EXPECTED / "bank30000.bin",
     "fe6865d1b368799c049509d0e59de8a85c89db6af00178fd04dfe3fce3d85371"),
)


def load(path):
    return json.loads(path.read_bytes())


def command(wd, argv):
    result = subprocess.run(argv, cwd=wd, capture_output=True)
    if result.returncode:
        sys.stderr.write(result.stderr.decode(errors="replace"))
        result.check_returncode()
    return result


def same_bytes(actual, expected):
    content = actual.read_bytes()
    if content != expected.read_bytes():
        raise ValueError(f"{actual.name} differs from {expected.name}. Check compiler, "
                         "standard library, architecture and floating-point settings.")
    return sha256(content).hexdigest()


def reference(wd):
    for file in ("check.py", "check_replay.py"):
        shutil.copyfile(HERE / file, wd / file)
    result = command(wd, [sys.executable, "-IB", "check.py"])
    (wd / "results.rerun.json").write_bytes(result.stdout)
    digest = same_bytes(wd / "masks_1024.bin", EXPECTED / "masks_1024.bin")
    stats = json.loads(command(wd, [sys.executable, "-IB", "check_replay.py", EXPECTED]).stdout)
    assert stats["evidence"]["construction_attempts"] == 1033
    assert stats["evidence"]["pair_shift_checks"] == 16760832
    assert len(stats["rejections"]) == 9
    prefix = (wd / "masks_1024.bin").read_bytes()[:512]
    assert prefix == (DATA / "baseline.bin").read_bytes()
    print("PASS masks_1024.bin", digest, flush=True)
    print("PASS 1,033 proposals, 9 rejected, 16,760,832 pair-shifts and baseline.bin", flush=True)


def search(wd, compiler, flags, trace):
    exe = wd / "search.exe"
    command(wd, [compiler, *flags, HERE / "search.cc", "-o", exe])
    matched = 0
    for initial, options, name, target, checkpoints in CASES:
        result = command(wd, [exe, initial, *options])
        if target is None:
            digest = sha256((wd / name).read_bytes()).hexdigest()
            assert name == "companion.bin" and digest == COMPANION_SHA256
        else:
            digest = same_bytes(wd / name, target)
        lines = result.stderr.splitlines()
        assert sha256(b"\n".join(lines)).hexdigest() == checkpoints, name
        matched += len(lines)
        rows = result.stdout.decode("ascii").splitlines()
        assert len(rows) == 8
        if trace:
            print("TRACE", name, ", ".join(rows), flush=True)
        print("PASS", name, digest, len(lines), "checkpoints", flush=True)
    assert matched == 120
    print("PASS all 120 checkpoint lines", flush=True)


def check_bounds(data, tag, record):
    """Independently enclose the uniform and worst-prior excesses in bits."""
    if tag == "30000":
        uniform = load(EXPECTED / "uniform30000.json")
        worst = load(EXPECTED / "worst30000.json")
    else:
        stem = {"reference": "baseline", "24000": "capped"}[tag]
        uniform = load(ROOT / "expected" / (stem + "_uniform.json"))
        worst = load(ROOT / "expected" / (stem + "_worst.json"))
    assert sha256(data).hexdigest() == uniform["bank_sha256"] == worst["bank_sha256"]
    stats = v.compute(data)
    lo, hi, _, var = fixed(stats, dict.fromkeys(v.pairs, 1), 8256)
    saved = uniform["uniform_over_singles_and_pairs"]
    assert var == Fraction(saved["marginal_variance"])
    assert record["uniform_actual_bits_1e16"] == saved["extra_information"]
    lower, upper = saved["extra_information"]
    assert Fraction(lower, 10**16) <= lo <= hi <= Fraction(upper, 10**16)
    lows, highs = [], []
    for witness in worst["witnesses"].values():
        tickets = {(i, j): weight for i, j, weight in witness["rational_edge_tickets"]}
        low, _, high, var = fixed(stats, tickets, sum(tickets.values()))
        assert var == Fraction(witness["marginal_variance"])
        lows.append(low)
        highs.append(high)
    assert record["worst_prior_actual_bits_1e16"] == worst["worst_prior"]
    lower, upper = worst["worst_prior"]
    assert Fraction(lower, 10**16) <= max(lows) <= min(highs) <= Fraction(upper, 10**16)
    print("PASS", tag, "uniform and worst-prior bounds. Upper endpoint in 1e-16 bits:", upper)


def select(wd):
    summary = load(EXPECTED / "frontier.json")
    base = summary["baseline"]
    check_bounds((wd / "masks_1024.bin").read_bytes()[:512], "reference", base)
    eligible = []
    assert set(summary["candidates"]) == {"20000", "24000", "30000"}
    for tag, record in summary["candidates"].items():
        name = "bank" + tag + ".bin"
        data = (wd / name).read_bytes()
        assert sha256(data).hexdigest() == record["bank_sha256"]
        words = struct.unpack("<128I", data)
        assert all(x.bit_count() == 19 for x in words)
        counts = Counter()
        for i, x in enumerate(words):
            for j in range(32):
                rotated = ((x << j) | (x >> (32-j))) & 0xffffffff
                counts.update((rotated & other).bit_count() for other in words[:i])
        bad = sum(c for k, c in counts.items() if k < 6 or k > 17)
        rec = record["eligibility"]
        assert counts == {int(k): c for k, c in rec["overlap_hist"].items()}
        assert sum(counts.values()) == rec["checked"] == 260096
        assert bad == rec["invalid_count"] == (51 if tag == "20000" else 0)
        print("PASS", name, "pair-shifts", sum(counts.values()), "violations", bad)
        if bad:
            continue
        check_bounds(data, tag, record)
        if record["uniform_actual_bits_1e16"][1] < base["uniform_actual_bits_1e16"][0]:
            eligible.append((record["worst_prior_actual_bits_1e16"][1], name))
    assert len(eligible) == 2 and min(eligible)[1] == summary["selected"] == "bank24000.bin"
    print("PASS selected", min(eligible)[1], "as data/capped.bin", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default="g++", help="GNU C++ compiler")
    parser.add_argument("--trace", action="store_true", help="print pass counts and stopping conditions")
    args = parser.parse_args()
    path = shutil.which(args.cxx)
    if not path:
        raise RuntimeError("Supply the path to GNU g++ with --cxx.")
    cc = str(Path(path).resolve())
    flags = ["-std=c++20", "-O3", "-march=native"]
    if os.name == "nt":
        flags.append("-static")
    with TemporaryDirectory(prefix="ppr_tables_") as tmp:
        wd = Path(tmp).resolve()
        version = command(wd, [cc, "--version"]).stdout.decode(errors="replace").splitlines()[0]
        print("Python", sys.version.split()[0], version, *flags, flush=True)
        reference(wd)
        search(wd, cc, flags, args.trace)
        select(wd)
    print("PASS all fixed-table checks")


if __name__ == "__main__":
    main()
