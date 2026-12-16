# What the Collector Learns from Compressed Randomized Response

This repository accompanies *What the Collector Learns from Compressed Randomized Response*. It contains the public aggregate counts, synthetic report model, experimental code and finite certificates. Run the commands from the repository root with Python assertions enabled. All checks run offline after installation.

[Supplementary material (PDF)](supplement/TIT_Supplement.pdf) · [Reproduction guide](REPRODUCTION.md)

The supplement gives the proofs, numerical bounds and experimental methods in Parts A–M. The repository includes the [finite checks](REPRODUCTION.md#proof-checks) for the arguments in the paper and the [Lean 4 checks](REPRODUCTION.md#lean-checks) described in Part L.6.

## Getting started

For a first check with Python 3.11 or later, run

```sh
python -IB quick_tables.py
```

To reproduce the experiments, install GNU g++ with C++20, libstdc++ and OpenMP, then run

```sh
python -m pip install -r requirements.txt
python -B reproduce.py --regenerate-tables
```

A successful run ends with `PASS (all checks)`. The driver uses a temporary directory for compiled programs, regenerated tables and simulation output. Omit `--regenerate-tables` to verify the supplied tables without repeating the search. The [reproduction guide](REPRODUCTION.md) describes platform dependencies, seeds and the optional search for cyclic orderings.

## Independent checks

The following commands require only Python 3.11 or later. Each command can run independently.

| Question | Command | What to look for |
|---|---|---|
| Do the fixed and relabeled tables match the reported results? | `python -IB quick_tables.py` | Verifies file hashes, the prior, table bounds and one-report decisions using the supplied ten-domain excess intervals. |
| Does the three-bit protocol reproduce the prescribed law? | `python -IB three_bit/excess.py` | 511 mixture components, 4,218,816 normalizations and 645 class identities. |
| What establishes the five-bit lower bound? | `python -IB bounds/converse/verify.py` | 1,482 rectangles and 129 report weights give a lower bound above 7.99388 μbit. |
| Which protocol gives the five-bit upper bound? | `python -IB bounds/upper/verify.py` | One mixture of 136 tables gives an upper bound below 9.43075 μbit for both input sizes. |
| What does this imply about report weights? | `python -IB bounds/span.py` | Checks Part J using the stated lower bound. |
| How does privacy change with repeated reports? | `python -IB utility/sequence.py` | Compare the two sequences with `expected/sequence.txt` for Table IV and Part M.4. |

The five-bit minimax excess lies in **[7.99388, 9.43075] μbit per report**. Its exact value remains open. See the [lower-bound argument](bounds/converse/Proof.md) and [upper-bound certificate](bounds/upper/README.md).

### Proof checks

Run the following from the repository root. The first four commands require only Python 3.11 or later. The last command also requires Lean 4.19.0 with the standard library.

~~~sh
python -IB checks/run_checks.py
python -IB checks/examples.py
python -IB checks/inmodel.py
python -IB lean/check_inputs.py
python -IB lean/run_lean.py
~~~

These checks are separate from `reproduce.py`. Lean verifies selected finite comparisons in Parts B and J. See [scope and notation](REPRODUCTION.md#lean-checks) for the hypotheses of each check.

## Locate a result

| Paper label | File key | Fixed table | Design |
|---|---|---|---|
| Reference | `baseline` | [baseline.bin](data/baseline.bin) | First 128 of the 1,024 accepted columns |
| Mean only | `mean` | [mean.bin](data/mean.bin) | Targets the mean simulation divergence over pairs |
| Penalized | `capped` | [capped.bin](data/capped.bin) | Also penalizes large pair costs. The search threshold is 24 μbit per pair. |

Replace `<key>` below with the corresponding file key. The three designs above each use one fixed table with fresh column shifts. The 136-table protocol in Table II has a separate certificate.

| Location | Code and results |
|---|---|
| Section III-B and Appendix A-B | `finite_lower.py`, `three_bit/joint_certificate.json`, `three_bit/frozen_masks.json` and `three_bit/independent.py` |
| Proposition 3 and Parts A–D | `bounds/converse/`, `bounds/upper/` and `sharp/run.py`. Part D gives the common test for four address counts. |
| Table II and Part M.1 | `expected/<key>_uniform.json`, `expected/<key>_worst.json` and `expected/single.json`. For selection see [the fixed-table procedure](REPRODUCTION.md#fixed-tables). |
| Table III and Supplementary Table 1 | `relabel/tight.json`, `relabel/top2.json` and `expected/common_<key>.json`. The full run recomputes the ten-domain intervals. |
| Part M.1, host names | `python -IB reproduce.py --host-check` compares the published and shortened names on the reference table. This [sensitivity check](REPRODUCTION.md#host-names) requires g++ and also runs in the full suite. |
| Table IV and Part M.3 | `expected/single.json`, `expected/repeated.json`, `expected/panel-b.csv` and `expected/sequence.txt` |
| Supplementary Table 2 | `utility/repeat.py` and `expected/weights.json` |
| Supplementary Figure 1 | `figure.py` and `expected/finite.tex` compare the five-bit optimum with two other protocols. The setup costs exclude the reply. |
| Supplementary Figure 2 | `figure.py`, `expected/replicates.txt` and `expected/panel-b.csv`. Panel (a) uses simulation even for one report. Table IV uses the exact one-report result. Panel (b) uses exact values throughout. |
| Part M.5 | `relabel/wire.py` and `relabel/wire.json`. The 12 reported designs and three additional orderings account for 123,840 decoding checks. |

In the uniform and worst-prior results for Table II, multiply integer excess endpoints by `10^-10` to obtain μbit. For `relabel/tight.json` and the excess endpoints in `expected/common_<key>.json`, multiply by `10^-6`. Gains in Tables II and III count additional top-two successes per million reports. Table IV reports gains in percentage points.

## Additional commands

- `python -B reproduce.py --quick` runs the shorter suite with NumPy and g++.
- `python -IB fixed_tables/replay.py --trace` regenerates the 1,024 columns and verifies the choice of fixed table in Part M.1. It requires g++.
- `python -B bounds/run.py` verifies the adjusted 128-table comparison in Part M.5, including the interval [9.969721774, 9.969721778] μbit and the packed payload. The 136-table upper bound has its own certificate.

[Detailed reproduction guide](REPRODUCTION.md) · [Data sources and implementation provenance](REPRODUCTION.md#provenance) · [File hashes](SHA256SUMS)
