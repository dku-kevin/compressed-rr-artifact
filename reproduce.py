"""Run the offline checks from any working directory."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
EXPECTED = ROOT / "expected"


def load(path):
    return json.loads(path.read_bytes())


def worker(name, **kw):
    return subprocess.run([sys.executable, "-B", ROOT / name], check=True, **kw)


def run_json(name):
    return json.loads(worker(name, stdout=subprocess.PIPE).stdout)


def compatible(actual, expected):
    if isinstance(expected, dict):
        return actual.keys() == expected.keys() and all(compatible(actual[k], v) for k,v in expected.items())
    if isinstance(expected, list):
        return len(actual) == len(expected) and all(compatible(x,y) for x,y in zip(actual,expected))
    if isinstance(expected, float):
        return math.isclose(actual, expected, abs_tol=1e-11, rel_tol=1e-12)
    return actual == expected


def check_manifest():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, path = line.split("  ", 1)
        assert sha256((ROOT/path).read_bytes()).hexdigest() == digest, path


def check_inputs(temp):
    raw = load(DATA/"traffic.json")
    assert raw["taken_at"] == "2026-11-29T02:08:50.106Z"
    assert raw["query"]["metrics"] == [{"name":"sessions"}]
    assert len(raw["data"]) == 20
    assert sum(int(r["visits"]) for r in raw["data"]) == 1811092538
    mapping = load(DATA/"literal_sources.json")
    totals = Counter()
    for row in raw["data"]:
        key = row["session_source_medium"].split(" / ")[0]
        if key in mapping:
            totals[mapping[key]] += int(row["visits"])
    expected = {r["domain"]:r["count"] for r in load(DATA/"hosts.json")["strict"]["domains"]}
    assert totals == expected and len(totals) == 10 and sum(totals.values()) == 74850441
    exe = Path(temp)/"cityhash"
    subprocess.run(["g++","-O2","-std=c++17",ROOT/"cityhash/City.cpp",ROOT/"cityhash/vector.cc","-o",exe],check=True)
    assert len(mapping) == 10 and set(mapping.values()) == set(totals)
    names = sorted(set(totals) | set(mapping))
    lines = subprocess.check_output([exe,"Test","Bar",*names],text=True).splitlines()
    hashes = {}
    for line in lines:
        key,*values = line.split()
        bins = [int(v) for v in values]
        assert len(bins) == 64
        if key in ("Test","Bar"):
            assert sum(1 << i for i in {x % 8 for x in bins[:4]}) == {"Test":42,"Bar":168}[key]
        else:
            hashes[key] = [sorted(set(bins[2*c:2*c+2])) for c in range(32)]
    assert {d: hashes[d] for d in totals} == load(DATA/"domain_masks.json")
    # Preserve domain identifiers and counts when changing the string hashed.
    path = Path(temp)/"published_masks.json"
    path.write_text(json.dumps({short: hashes[full] for full, short in mapping.items()}))
    return path


def common_prior(bank, *options):
    return json.loads(subprocess.check_output([sys.executable, "-IB",
        ROOT/"relabel/common_prior.py", "--bank", bank, *options]))


def check_names(shortened, masks):
    """Compare XOR 32 minus cyclic 32 on the reference table (Part M.1)."""
    published = common_prior("baseline", "--published-masks", masks, "--degree", "16")

    def gap(x, y):
        lo = x["excess"][0] - y["excess"][1]
        hi = x["excess"][1] - y["excess"][0]
        gain = Fraction(x["gain_per_million"]) - Fraction(y["gain_per_million"])
        assert (lo > 0 or hi < 0) and gain
        return lo, hi, gain

    for label, data, bounds, gain6, count in (
        ("Shortened", shortened, (-43270, -42784), 26665, 16),
        ("Published", published, (4867, 4899), 30926, 14),
    ):
        x, y = (data["results"][rule] for rule in ("xor32", "cycle32"))
        lo, hi, gain = gap(x, y)
        assert (lo, hi) == bounds and round(gain * 10**6) == gain6
        reversals = 0
        for i, (u, v) in enumerate(zip(x["by_cohort"], y["by_cohort"], strict=True)):
            assert u["cohort"] == v["cohort"] == i
            lower, _, delta = gap(u, v)
            reversals += (lower > 0) != (delta > 0)
        assert len(x["by_cohort"]) == 32 and reversals == count
        announce(f"{label} names, XOR minus cyclic: excess [{lo/1e6:.6f}, {hi/1e6:.6f}] "
                 f"microbits, gain {float(gain):.9f} per million, {reversals}/32 reversals.")


def check_three():
    assert compatible(run_json("three_bit/direct.py"),load(EXPECTED/"three_direct.json"))
    out = run_json("three_bit/independent.py")
    assert compatible(out,load(EXPECTED/"three_independent.json"))
    assert (out["records"],out["state_and_inputs_normalized"],out["exact_native_pattern_weight_masses"]) == (511,4218816,645)


def check_five():
    sys.path.insert(0,str(ROOT/"five_bit"))
    import evaluate
    import independent
    import minimax
    import witness_direct
    independent.small_case()
    _,invalid_orbits = witness_direct.mask_set(DATA/"ineligible.bin")
    eligibility = json.loads(json.dumps(witness_direct.valid(invalid_orbits)))
    assert eligibility == load(EXPECTED/"ineligible.json")
    assert eligibility["invalid_count"] == 51 and eligibility["checked"] == 260096
    intervals = {}
    for name in ("baseline","mean","capped"):
        path = DATA/(name+".bin")
        uniform = json.loads(json.dumps(evaluate.evaluate(path,128)))
        assert uniform == load(EXPECTED/(name+"_uniform.json"))
        assert max(map(int,uniform['intersection_hist'])) <= 17
        other = independent.finite_case(path,128)
        bound = uniform["uniform_over_singles_and_pairs"]["extra_information"]
        assert bound[0]*10**5 <= other["actual_gap"][0] <= other["actual_gap"][1] <= bound[1]*10**5
        assert other["variance_fraction"] == uniform["uniform_over_singles_and_pairs"]["marginal_variance"]
        assert other["sha256_first_words"] == uniform["bank_sha256"]
        frozen = load(EXPECTED/(name+"_worst.json"))
        assert frozen["bank_sha256"] == uniform["bank_sha256"]
        raw = path.read_bytes()
        words = [int.from_bytes(raw[i:i+4],"little") for i in range(0,len(raw),4)]
        edges, records = minimax.prepare(words)
        positions = {edge:i for i,edge in enumerate(edges)}
        brackets = []
        for witness in frozen["witnesses"].values():
            tickets = {positions[(i,j)]:w for i,j,w in witness["rational_edge_tickets"]}
            assert all(w>0 for w in tickets.values())
            verified = minimax.certificate(128,edges,records,tickets)
            assert verified == witness
            brackets.append(verified["bracket"])
        extremal = [max(x[0] for x in brackets), min(x[1] for x in brackets)]
        assert extremal == frozen["worst_prior"]
        if name == "capped":
            digest,orbit = witness_direct.mask_set(path)
            assert digest == frozen["bank_sha256"]
            checked = witness_direct.witness(orbit,frozen)
            assert extremal[0] <= checked[0] <= checked[1] <= extremal[1]
        intervals[name] = bound,extremal
    assert intervals["mean"][0][1] < intervals["capped"][0][0] < intervals["baseline"][0][0]
    assert intervals["capped"][1][1] < intervals["baseline"][1][0] < intervals["mean"][1][0]


def announce(msg):
    print(msg,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick",action="store_true",help="check the inputs, three-bit construction, fixed tables, one-report decisions and frames")
    parser.add_argument("--regenerate-tables", action="store_true",
                        help="regenerate the fixed tables and verify selection in Supplement M.1")
    parser.add_argument("--host-check", action="store_true",
                        help="only compare the published and shortened host strings in Part M.1")
    args=parser.parse_args()
    if args.host_check and (args.quick or args.regenerate_tables):
        parser.error("--host-check runs separately from the other modes")
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled (omit -O)")
    sys.dont_write_bytecode=True
    os.environ["PYTHONDONTWRITEBYTECODE"]="1"
    with TemporaryDirectory() as temp:
        if args.host_check:
            masks = check_inputs(temp)
            short = common_prior("baseline")
            expected = load(EXPECTED/"common_baseline.json")["results"]
            assert all(row == expected[name] for name, row in short["results"].items())
            check_names(short, masks)
            announce("PASS (host names)")
            return
        check_manifest()
        masks = check_inputs(temp)
        announce("Verified manifest, public frequency snapshot and all 320 cohort masks.")
        if args.regenerate_tables:
            worker("fixed_tables/replay.py")
        worker("finite_identities.py")
        run_json("finite_lower.py")
        check_three()
        worker("one_bit.py")
        worker("three_bit/excess.py")
        announce("Verified 511-state exact certificate twice, 4,218,816 normalizations and 645 output identities.")
        check_five()
        announce("Verified all three 512-byte tables, uniform enclosures, and rational worst-prior witnesses.")
        assert compatible(run_json("utility/top_two.py"),load(EXPECTED/"single.json"))
        assert compatible(run_json("utility/reuse.py"),load(EXPECTED/"reuse.json"))
        announce("Verified exact one-report top-two probabilities, repeated collisions and fixed-table decoder.")
        frames=json.loads(worker("utility/frames.py",env={**os.environ,"ARTIFACT_RESULTS":temp},stdout=subprocess.PIPE).stdout)
        assert frames == load(EXPECTED/"frames.json")
        announce("Verified decoded checksums for 8,256 packed frames, 660,480 setup bytes and 5,160 address bytes.")
        if not args.quick:
            worker("sharp/run.py")
            subprocess.run([sys.executable,"-IB","-u",ROOT/"bounds/converse/verify.py"],check=True)
            worker("bounds/upper/verify.py")
            worker("bounds/span.py")
            announce("Verified the 136-table certificate and the full-domain restrictions on row weights.")
            worker("bounds/run.py")
            announce("Verified the adjusted 128-table protocol, transfer parameters and packed frames.")
            sequence = worker("utility/sequence.py", stdout=subprocess.PIPE, text=True).stdout
            assert sequence.splitlines() == (EXPECTED/"sequence.txt").read_text().splitlines()
            announce("Verified sequence privacy and conditional communication bounds.")
            worker("figure.py")
            worker("utility/tree.py")
            worker("relabel/run.py")
            for bank in ("baseline","mean","capped"):
                fixed=common_prior(bank, "--all-layouts")
                assert fixed==load(EXPECTED/f"common_{bank}.json")
                if bank == "baseline":
                    check_names(fixed, masks)
                announce(f"Verified four ten-domain excess intervals and all cohorts for {bank}.")
            assert fixed["degree"]==14
            for label in ("xor32","cycle32"):
                stat=fixed["results"][label]
                assert len(stat["by_cohort"])==32
                announce(f"Ten-domain prior, {label}, excess in 10^-12 bits: {stat['excess']}")
            announce("Verified selector bounds, algebra checks, packing and exact list decisions.")
            worker("utility/repeat.py", env={**os.environ,"ARTIFACT_RESULTS":temp})
            assert compatible(load(Path(temp)/"weights.json"),load(EXPECTED/"weights.json"))
            assert compatible(load(Path(temp)/"rank.json"),load(EXPECTED/"repeated.json"))
            def replicates(path):
                return [list(map(float,line.split())) for line in path.read_text().splitlines()]
            assert compatible(replicates(Path(temp)/"replicates.txt"),replicates(EXPECTED/"replicates.txt"))
            announce("Recomputed paired estimates for six reporting horizons.")
            eight=run_json("utility/independent_eight.py")
            assert compatible(eight,load(EXPECTED/"eight.json"))
            announce("Verified exact native and early permanent top-two success at eight reports and a second implementation for independent reports.")
            assert compatible(run_json("utility/permanent.py"),load(EXPECTED/"permanent.json"))
            announce("Verified permanent-vector information enclosures for nine horizons.")
    announce("PASS (quick subset)" if args.quick else "PASS (all checks)")


if __name__ == "__main__":
    main()
