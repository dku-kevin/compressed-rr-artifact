# Reproduction details

[Return to the result index](README.md)

This repository reproduces the finite certificates, packed frames and model-based receiver comparisons. The reference report has 128 binary coordinates. One or two coordinates are marked. The report bits are independent given the input, with probability 19/32 of a one at an unmarked coordinate and 21/32 at a marked coordinate. The collector sees both the address and the public setup from which it decodes the report.

## Quick checks with the Python standard library

From the repository root, run the following with Python 3.11 or later and assertions enabled.

~~~sh
python -IB quick_tables.py
python -IB one_bit.py
python -IB three_bit/excess.py
python -IB utility/sequence.py
~~~

The first command verifies the file digests, prior, fixed-table bounds for two uniform priors and the worst prior, all twelve relabeling bounds and exact one-report list gains. It checks the reported reversal counts against the saved ten-domain intervals. The full run below regenerates those intervals and the hash masks. To verify the 136-table upper bound in Table II, run `python -IB bounds/upper/verify.py`.

The second command checks the one-bit marked block law, all 81 states and ten inputs at four coordinates, and the rejection likelihood ratio with reference law Q. The third recomputes the three-bit excess at pair masses zero and one and the right derivative at zero. The endpoint and derivative assertions use rational enclosures of the logarithms. The maximum excess of this particular three-bit construction lies in [0.02756013704340, 0.02756013704341] bits. Displayed entropy and small probabilities are diagnostics. Both commands check the numerical claims directly and print their results.

The last command compares the sequence privacy parameters to the archived memoized likelihood bounds and evaluates the conditional communication test for five choices of the allowed permanent weights. It uses exact fractions for the likelihood sums and integer bit thresholds. See `expected/sequence.txt`.

## Full run

Use Python 3.11 or later, NumPy 2.x and GNU g++ supporting C++20 and OpenMP on PATH. Run the following command from the repository root.

~~~sh
python -B reproduce.py
~~~

The program checks every bundled input digest and exits with `PASS (all checks)` on success. It uses a temporary directory for compilers, reconstructed frames and simulation output. It works offline. The paired simulation used GNU libstdc++. Replaying its seeds on a different standard library may require the GNU toolchain. The suite also runs on Windows with MinGW-w64. Keep Python assertions enabled.

The default run verifies all 1,482 fixed rectangles in the five-bit lower bound and sums over the 129 possible report weights. It uses rational bounds throughout this step. By default the driver verifies the supplied tables. Add `--regenerate-tables` to include the fixed-table search or run `python -IB fixed_tables/replay.py` separately. See “Regenerating the fixed tables” below.

The following commands run specific checks separately.

~~~sh
python -B reproduce.py --quick
python -B reproduce.py --quick --regenerate-tables
python -B bounds/run.py
python -B utility/exact.py
python -B utility/tree.py
python -B figure.py
python -B three_bit/independent.py
python -B five_bit/evaluate.py data/capped.bin
python -B utility/top_two.py
python -IB relabel/common_prior.py
python -B utility/independent_eight.py
~~~

The quick subset verifies the manifest, finite identities, three-bit witness, fixed tables, one-report decisions, collision tests and packed frames for the fixed tables. Use the full run to check the five-bit minimax interval, the two figures, relabelings, repeated-report experiments and the permanent-response information table. The [finite checks](#proof-checks) for the asymptotic arguments and the [Lean checks](#lean-checks) run separately. Each tracked file except the manifest itself has a SHA-256 entry in `SHA256SUMS`. Preserve line endings when copying the repository.

## Finite bounds in Proposition 3

For 8, 16, 32 and 64 addresses, the lower bounds are 37.199380, 17.619854, 7.99388 and 1.424857 microbits per report. The uniform prior on unordered pairs supplies these bounds on both input domains. With 32 addresses and free shared randomness, the optimum lies in **[7.99388, 9.43075]**. Its exact value remains open. The worst-prior value of one feasible 128-table protocol lies in **[9.969721774, 9.969721778]**. The lower endpoint of this shorter interval applies only to that protocol.

### Five bits and 32 addresses

The main 136-table construction uses 725 setup bits if sent explicitly. Its certificate establishes an upper bound valid for every prior. It does not identify a worst prior. Part J concerns singletons and pairs together. The following three commands require only the Python standard library.

~~~sh
python -IB bounds/converse/verify.py
python -IB bounds/upper/verify.py
python -IB bounds/span.py
~~~

The [uniform-pair proof](bounds/converse/Proof.md) gives the complete argument in one document. The checker evaluates the estimates on each rectangle, the separate weight bounds and the final sum. No saved interval counts are used. [The upper proof data](bounds/upper/README.md) specify the 136 tables, the row laws and numerical precision. The span test assumes the verified uniform-pair lower of 7.99388. It proves the implications of the cost threshold for arbitrary public laws.

### Separate comparison using 128 tables

The full suite runs `python -B bounds/run.py` to verify the adjusted 128-table protocol in Part M.5. Its files are in `bounds/`.

| File | What is computed |
|---|---|
| `cut.json` | Each record stores a positive rational table probability followed by 128 column masks. Row 0 corresponds to the least significant bit in each mask. |
| `scale-potentials.json` | Divide the entries in x and a by scale to recover the two sets of rational parameters. The verifier centers the second set by row weight. |
| `verify_scales.py` | Checks the row histogram and address densities for 1,040,384 table/pair combinations, including 15,882,300 mixed cells. It derives the centering constants and transfers, checks them against `scale-transfers.json` and bounds the information and derivative by rational arithmetic. |
| `direct_scales.py` | Independently constructs 32 by 8,128 density arrays in NumPy. The excess is about 9.9697217762 microbits. This numerical comparison is separate from the rigorous enclosure. |
| `codec.py` | Implements the scaled mixture. The regression uses integer probability weights and compares 1,152 address laws against an independent fractional calculation. |

The stricter arithmetic enclosure is [9.9697217749343247, 9.9697217775401566] microbits. The verifier bounds the absolute derivative of the marginal term at pair mass one by 7.8802095636429652 microbits. Concavity therefore places the maximum at the uniform pair prior. See `expected/scaled.json` for the comparison values. The direct certificate commands below require only the Python standard library and do not modify the archive.

~~~sh
python -IB bounds/verify_scales.py
python -IB bounds/codec.py
~~~

A public word has a 7-bit table label and a 717-bit permutation rank. The client returns a five-bit address. The masks occupy 64 KiB before the probability and correction data. In `expected/scaled-codec.json` the fresh-setup run uses all 8,256 inputs, 747,168 downlink bytes and 5,160 uplink bytes. A separate fixed-setup run tests the implementation. The protocol draws a fresh setup for every report.

A constrained quadratic approximation supplied the row parameters. The verifier checks the supplied masks and rational parameters directly.

### Common test for four address counts

Run `python -B sharp/run.py` for the common projection test in Part D. For 8, 16, 32 and 64 addresses its lower bounds are 37.199380, 17.619854, 6.704349 and 1.424857 μbit. At 32 addresses Proposition 3 uses the stronger 7.99388 μbit bound from `bounds/converse/verify.py`.

* sharp/finite.py reconstructs the four rational tables and writes `weights<M>.csv` into its working directory. The driver uses a temporary directory. Each row gives the report weight, its binomial probability, the admissible interval, the minimizing witness and the minimum of the quadratic. The script uses an upper bound on ln 2 from the atanh series.
* sharp/crosscheck.py recomputes the mean from the three pair classes, bounds ln 2 using a different series, and checks nonnegativity on either side of every witness via quadratic Bernstein coefficients. It reads the upper endpoint directly from relabel/tight.json. The full run separately verifies the selector certificate.
* sharp/verify.py checks conservation and exact conditional output for a nonuniform table selection event with 25 histograms on four coordinates and ten inputs. It also enumerates the unconditioned two-column second moment over 198 parameter choices with 10302 overlap cases. This fixture tests the identities, not the size of the asymptotic concentration constant.
* sharp/test_geometry.py uses seed 20261212 for 516 orthogonal projectors and 360 weighted Gram matrices. The tolerance is 1e-8. These numerical checks do not prove a limiting constant. The proof is in Appendix C.

## Why 645 checks cover a 128-bit output

Let H=21/19, L=11/13, u=H² and l=L². Each of the 511 records identifies a table of g rows, a rational reference mass λ, and rules tagging exactly j rows for every marked set. Several records can refer to the same table. Choose a record with public probability λc, where c=l+(u−l)j/g. Independently permute the 128 column names uniformly. Given the marked set, transmit each tagged row with probability u/(gc) and each other row with probability l/(gc). Summing over the g addresses gives one for every set. The likelihood ratio for a publicly observed row is at most u/l=74529/43681. There are 35 records with seven rows and 476 with eight.

For r marked positions, group each emitted vector by its total weight w and its number h of marked ones. The native mass in the class is the binomial mass for h ones among r Bernoulli(21/32) trials times the binomial mass for w−h ones among 128−r Bernoulli(19/32) trials. The verifiers compare all 129 × (2+3) such identities exactly. Uniform public relabeling makes each individual vector in a fixed class equiprobable for a fixed marked set. This proves equality of the entire conditional output law. One verifier uses frozen mask rows. The other rebuilds the column masks from the table descriptions and enumerates signature classes with their exact multiplicities. The source certificate SHA-256 is `2a4b4948cd7fe2b027d973efca309ef145a3e5fe5938597743d082fd8b51108b`. Its input domain comprises the 128 singletons and 8,128 unordered pairs.

<a id="fixed-tables"></a>

## Regenerating the fixed tables (Section V-A and Supplement M.1)

Run the following command from the repository root. It uses the Python standard library and GNU g++ with C++20. The script generates the tables in a temporary directory and compares the outputs byte for byte with the experimental inputs in `data/`.

~~~sh
python -IB fixed_tables/replay.py
~~~

Add `--trace` to print the number of column replacements, local passes and stopping conditions at each stage. The driver checks all five search outputs and verifies SHA-256 digests of the 120 checkpoint lines, joined with LF within each run. It generates the intermediate table in a temporary directory and verifies its digest before using it.

The replay was verified with Python 3.12.14, GNU g++ 16.2.0 and libstdc++ on Windows x86-64. Compiler flags are `-std=c++20 -O3 -march=native` plus `-static` on Windows. Use `--cxx PATH` to choose a compiler. The order of a shuffle and floating-point rounding can depend on the platform and library. The numerical checks can also run on the supplied tables independently of the search.

### Construction and search

The generators are `fixed_tables/check.py` and `fixed_tables/search.cc`. Each search reads the newly generated input named below. Files in `fixed_tables/expected/` serve as references for comparison.

| Output | Generated input | Option or operation | Comparison file |
|---|---|---|---|
| 1,024 columns | Python seed 751041 | Run `check.py` | `fixed_tables/expected/masks_1024.bin` |
| Reference | `masks_1024.bin` | Take the first 512 bytes | `data/baseline.bin` |
| Mean only | Reference | Default, producing `optimized.bin` | `data/mean.bin` |
| Starting table for the three thresholds | Reference | `--keep-worst`, producing `companion.bin` | SHA-256 in `replay.py` |
| 20 microbits | `companion.bin` | `--cap-nanobits 20000 bank20000.bin` | `data/ineligible.bin` |
| 24 microbits | `companion.bin` | `--cap-nanobits 24000 bank24000.bin` | `data/capped.bin` |
| 30 microbits | `companion.bin` | `--cap-nanobits 30000 bank30000.bin` | `fixed_tables/expected/bank30000.bin` |

Each column is a 32-bit little-endian word with row zero in the least significant bit. Python draws 19 positions uniformly without replacement. It accepts a column if its intersection with every cyclic shift of every earlier accepted column has size at most 17. It took 1,033 proposals to accept 1,024 columns. The independent checker `fixed_tables/check_replay.py` reverses the shift direction, checks 16,760,832 combinations of pairs and shifts and verifies the mixed-row weights with rational arithmetic.

Each C++ run starts a fresh `std::mt19937_64` generator with seed 119371. Four successive pools contain 8,192, 12,288, 16,384 and 16,384 columns, counting cyclic shifts as one column. Candidates include random fixed-weight words and modified periodic words. The last two pools also use words formed by setting the 19 positions with the lowest noisy Fourier scores. Each stage makes up to 400 best improving column replacements, stopping when none improves the objective. Each subsequent local pass visits columns in random order. For each column it tests all exchanges of one set and one unset bit, keeping the best strict improvement. The stage ends after a pass without changes or after 6, 6, 16 or 16 passes, respectively.

### Pair costs and selection

For a feasible overlap at relative shift d, the search centers the summand of the simulation divergence in Part F. The contribution in bits is

~~~text
2 (p - u_d) [c_d ln(c_d / (H L)) - (c_d - H L)] / ln 2
~~~

The subtracted linear terms sum to zero over shifts. Each summand is multiplied by 10^12 and rounded to the nearest integer. An overlap outside 6 through 17 contributes 10^13 integer units for that shift. With `--keep-worst` the threshold is the largest reference pair sum. With `--cap-nanobits N` it is 32,000 times N. For N = 24,000 the threshold is 768,000,000, equivalent to 24 microbits averaged over 32 shifts. A pair sum above the threshold is replaced by 10^13. The checkpoint calculation divides the total by 32 times 8,256 times 10^12, including the zero singleton costs. These thresholds govern the search. The following tests establish feasibility and bound the actual excess separately.

For each candidate the replay checks all 260,096 combinations of a pair and a relative shift. At 20 microbits there are 51 cases of identical columns. Both other candidates pass and improve the uniform-prior excess over the reference. Using `quick_tables.py` and `relabel/verify.py`, the script checks the uniform bounds and worst-prior witnesses for the reference and both eligible candidates. The certificates for the reference and selected tables are in `expected/`. The 30-microbit certificates and selection record `frontier.json` are in `fixed_tables/expected/`.

The certified upper bounds on worst-prior excess for the 24- and 30-microbit candidates were 23.3836158782 and 28.8915724757 microbits, respectively. The first of these determined the choice of `capped.bin`. This comparison does not establish global optimality. The 136-table protocol has a separate certificate in `bounds/upper/`.

To regenerate a worst-prior witness with NumPy, run `python -B five_bit/minimax.py data/capped.bin`. Replace the input with `data/baseline.bin`, `data/mean.bin` or `fixed_tables/expected/bank30000.bin` to check the other tables. The search proposes integer weights. The main driver verifies the stored weights with rational arithmetic and does not require a repeat of this search.

### Optional search for cyclic orderings

The following search holds the fixed table constant and varies its ordering only. To repeat the search, compile relabel/search.cpp with GNU g++ -std=c++20 -O3 -static on a little-endian host with 32-bit unsigned int. Run the resulting program with four arguments, the table file, group size (16, 32 or 64), restart count (42 for capped and 7 for mean or baseline), and a new output path. For example, use `./search data/capped.bin 32 42 ordering.bin`. Each restart proposes 300000 swaps. The random engine is mt19937 seeded with 17351. Floating-point variation may change the candidate. The archived layouts determine all reported results.

## Twelve comparisons under the same prior

Section V-C and Parts F and M compare excess and top-two accuracy under the same ten-domain prior. The default `python -IB relabel/common_prior.py` evaluates XOR 32 and cyclic 32 on the penalized table. For the complete comparison run the following commands.

~~~sh
python -IB relabel/common_prior.py --bank baseline --all-layouts
python -IB relabel/common_prior.py --bank mean --all-layouts
python -IB relabel/common_prior.py --bank capped --all-layouts
~~~

Compare each result to `expected/common_<bank>.json`. Each record gives excess in trillionths of a bit, the exact increase in top-two successes per million reports and all 32 cohort results. Divide the interval endpoints by one million to obtain microbits. The degree-14 expansion bounds the remainder by a geometric series. The second moments also agree with the variance formula in all 13,824 table, cohort and permutation combinations.

For the equal-cost comparison between XOR 32 and cyclic 32, count a reversal when the excess intervals are disjoint and the corresponding exact gains have the opposite ordering. Counts are 16, 12 and 13 cohorts for the reference, mean-only and penalized tables, respectively. Only the reference table has a reversal after averaging over cohorts. The XOR rule uses the same ordering for all tables. The cyclic orderings were optimized separately, so these comparisons apply to the supplied orderings.

### Host names

Run `python -IB reproduce.py --host-check` with Python 3.11 or later and GNU g++ to reproduce the host-name comparison in Part M.1. The full run includes this check. It hashes both columns of `data/literal_sources.json` with the same CityHash seeds. The session counts, 32 cohorts, reference table and two 32-choice orderings stay fixed. Only the six shortened strings change. Each row compares XOR minus cyclic under the same mapping.

| Host names | Excess difference (μbit per report) | Gain difference (successes per million) | Cohorts with opposite rankings |
|---|---:|---:|---:|
| Shortened, as in Table III | [−0.043270, −0.042784] | +0.026665 | 16/32 |
| As published | [+0.004867, +0.004899] | +0.030926 | 14/32 |

The aggregate rankings differ only for the shortened names. A positive excess difference favors XOR for reducing logarithmic loss. A positive gain difference favors XOR for top-two accuracy.

The check uses the degree-14 intervals for Table III and degree 16 for the smaller difference with the published names. It subtracts interval endpoints outwards and compares the gains as exact fractions. For the mixture moments, `relabel/common_prior.py` combines masses of identical marked sets and sums over the shared coordinates of each tree, conditioning on the parent phase. The code checks that the graph is a forest and compares its second moment with the independent variance calculation. For guessing, domains remain distinct even when their marked sets coincide.

## Selector results and other verification

Run `python -B relabel/run.py` from the repository root with NumPy 2.x to check the relabelings and the following finite algebra examples.

| Manuscript location | Inputs and procedure | Check |
| --- | --- | --- |
| Section V, Table III and supplement Parts F and M | relabel/tighten.py, relabel/tight.json | Outward-rounded upper endpoints from the nonnegative scalar dual and lower endpoints from explicit invariant orbit priors |
| Electronic supplement Part F | relabel/verify.py and relabel/crosscheck.py | A second exact verifier with a different logarithm series and full group multiplication checks, plus a separate floating-point calculation for 36 configurations |
| Section V, decision comparison | relabel/top2.py and relabel/top2.json | One report, all 32 cohorts and all selector values. Three fixed-label controls and twelve relabeled cases. relabel/check_lists.py reindexes the original scoring routine to verify the two central results independently. |
| Part M.5, payload | `relabel/wire.py` and `relabel/wire.json` | One realization per input for each of 15 designs. The 12 reported designs and three additional orderings use 639, 640 or 641 setup bits and five reply bits. |
| Conditional output identities in small examples | algebra/check_kernel.py | Exact enumeration for a four-coordinate example and a separate asymmetric conditioning fixture |
| Auxiliary moment identities | algebra/algebra.py | Finite identities for the moment matrices, signed products, mixed sums of squares and rank residuals |

The two checks that use 15 designs have different controls.

* **List decisions.** `relabel/top2.json` includes the 12 relabelings in Supplementary Table 1 and three fixed assignments (`xor1`, one per table). The 32-choice rows give the six entries in Table III.
* **Packing.** `relabel/wire.json` includes the same 12 relabelings (99,072 checks) and three more cyclic orderings of the mean-only table (24,768 checks). The files `relabel/data/alternate_mean_16.bin`, `alternate_mean_32.bin` and `alternate_mean_64.bin` are used only for packing and bound checks. Each represents one alternative ordering with the indicated number of choices. A single fixed permutation preserves the maximum over priors. Drawing a public permutation after the prior has been fixed can lower this maximum, as in Table III.

The three base tables and the XOR ordering are in `data/`. Cyclic orderings are in `relabel/data/`. The 36 information calculations cover eight XOR group sizes (powers of two from 1 to 128) and three cyclic group sizes for each of the three tables, plus the three additional orderings of the mean-only table. The prior can depend on the installed table and ordering. It is fixed before drawing the public permutation.

In relabel/tight.json, lower, upper and threshold are integer multiples of 1e-12 bits per report. Divide by 1e6 to obtain microbits. Each witness triple names a pair and a positive integer weight per edge of its orbit. Normalize over edges after expansion. All omitted edges and singletons have zero weight in that witness. Thresholds and proposed witness weights may be selected numerically since only their rational evaluations are used. For each of the 36 configurations, `relabel/audit.py` independently checks bounds based on a single orbit or the uniform prior against the tighter certificate. The exact list probabilities in relabel/top2.json are fractions. Subtract native_top2 from top2 and multiply by one million for the list gains in Table III and Part M. The gain_pp fields use percentage points.

The algebra directory retains small conditioning examples. The nonuniform example is checked in `sharp/verify.py`. The algebra tests check finite identities. They do not establish universal inequalities or asymptotic constants. The first kernel example uses n=4, k=2, p=1/2, q=11/20, M=8, delta=0.051. This deliberately tests a rare conditioning event outside the asymptotic sufficient conditions. The second uses a separate exchangeable event with M=64 and a nonuniform starting row law. The small anchor tests use blocks of size 2. The signed functionals in the Rao test are algebraic probes only.

## From each result to its evidence

| Result | Bundled inputs and computation | Units and interpretation |
| --- | --- | --- |
| Three upstream bits suffice for the exact output law and native pure privacy at the historical parameters | `three_bit/joint_certificate.json`, two verifiers in `three_bit/`, and `finite_lower.py` | Exact fractions, 511 mixture components, 4,218,816 record/input normalizations, 645 output-class identities. The lower-bound script checks the finite antichain threshold used in the analytical proof. |
| Table II, uniform and worst-prior excess information | Three 512-byte tables in `data/`, `five_bit/evaluate.py`, `five_bit/minimax.py` | Endpoints in `expected/*_uniform.json` and `expected/*_worst.json` use 10⁻¹⁶ bits/report. Each fixed table uses fresh independent public cyclic shifts each report. Uniform gives equal mass to the 8,256 allowed inputs. Worst takes a supremum over priors on those inputs. |
| Independent numerical certificate checks | `five_bit/independent.py`, `five_bit/witness_direct.py` | The former reconstructs the uniform calculation by a different fixed-address method at two addresses. The latter checks the penalized table's two extremal witnesses using separately computed pair residuals. The main driver verifies witnesses on all three tables without floating-point optimization. |
| Public frequency model and exact one-report top-two success | `data/traffic.json`, `data/literal_sources.json`, `cityhash/`, `utility/top_two.py` | The native success probability is 58.9049078%. The penalized transcript improves it by 0.0000656721 percentage points. The script also evaluates the other two tables. |
| Supplementary Figure 2(a) and the paired comparison for 2(b) | `utility/rank.cc`, `utility/repeat.py`, `expected/repeated.json` | 16 independent replicates × 2,048 panels × 32 cohorts per model. Pointwise t intervals describe Monte Carlo error conditional on the model, with the same panels observed at the six horizons. |
| Supplementary Figure 2(b), exact gains at six horizons | `utility/exact.py` and `utility/tree.py`, `expected/panel-b.csv` | Independent computations give the same reduced fractions for all six gains in percentage points. |
| Independent eight-report check | `utility/independent_eight.py`, `expected/eight.json` | A separate simulation of fresh direct and five-bit reports estimates +0.002438 percentage points. Rational enumeration gives 60.8260907% with eight native memoized reports and 64.1313314% when the collector sees the permanent response at the start, a difference of 3.3052407 points. |
| Packed bytes and decoded checksum | `utility/frames.py`, `data/coordinate_permutation.bin`, `expected/frames.json` | All 8,256 sparse inputs. Selecting one of 32 installed layouts adds 5 setup bits to 635 relative-shift bits. Packed totals are 660,480 setup bytes and 5,160 address bytes versus 132,096 direct report bytes. Common installation, transport headers and timing fall outside the payload counts. |
| Setup reuse and permanent state | `utility/reuse.py`, `utility/permanent.py` | Reusing 32 fixed rows with conditionally iid addresses gives two-report collision probability at least 1/32. For two marks, the native memoized probability is approximately 3.15 × 10⁻³⁴. The permanent table reports information enclosures under a uniform sparse-input prior, distinct from the ten-domain frequency model. |

**Reading the five-bit comparison.** The reference, mean-only and penalized tables have respective SHA-256 prefixes `e5e02f44`, `2a82aa62` and `21497234`. Full digests appear in the manifest and in the expected results. Under the uniform prior the penalized table's certified interval lies about 2.49% below the reference. Under their respective worst priors the reduction is 37.17–39.98%. These are comparisons among the supplied fixed tables. Frozen priors witness lower bounds, and certified tangent upper bounds hold throughout the prior simplex. As a negative control, the verifier enumerates all 260,096 pair/relative shifts of the more aggressively capped candidate in `data/ineligible.bin`, including all 51 identical-column cases. A search over all possible tables is outside the certificate.

**Reading the repeated experiments.** One model refreshes both report randomness and setup, conditional on the same domain and public cohort. The other samples one permanent response and draws fresh instantaneous responses conditional on it. Early release in the second model makes the permanent response directly available to the collector. Its privacy parameter is 4 ln(5/3), approximately 2.0433, whereas the native one-report parameter is about 0.5343. Predictable pseudorandom seeds enable reproducible numerical experiments. A deployed encoder needs actual sampling with the independence assumed by the model.

## Figures and cross-checks

The two `mt19937_64` streams for replicate r (0 through 15) use seeds 245671093 + 41719r and 937490202 + 51217r for the independent and memoized experiments. At each horizon, `expected/weights.json` reports the mean and maximum of the prior-weighted likelihood ratio W, its largest normalized share and (sum W)^2 / sum(W^2). The 1,048,576 paths per model are pooled for these diagnostics. In `expected/repeated.json`, `native_known_one_report` is a probability. The estimates under `reports` use percent for native accuracy and percentage points for gains. The simulator accumulates them on the same draws as the paired estimates. Effective sample sizes describe the concentration of the weights. Uncertainty in the gain uses the 16 replicate means, with Student t intervals at 15 degrees of freedom. For the repeated-report simulator, the Windows MinGW build reserves 64 MiB of stack for the main thread.

For Supplementary Figure 2(a), `figure.py` reconstructs the six paired estimates and pointwise 95% intervals from the 96 rows in `expected/replicates.txt`. Its six columns are replicate ID, horizon, native fresh success probability, fresh five-bit gain, native memoized success probability and early permanent-response gain. These four outcomes use probability units.

For Supplementary Figure 2(b), `utility/exact.py` conditions on the coordinates shared among domains and integrates the expected number of top-two scores above successive thresholds. An independent implementation in `utility/tree.py` convolves the conditional binomial laws and passes zero- and one-exceedance masses through the tree of coordinates. Both use integer masses and fractions.

The file `expected/panel-b.csv` records exact gains as numerator and denominator in percentage points, rounded probabilities in percent, paired simulation estimates, pointwise limits and a coverage indicator. At 32 reports the exact gain is 1.052637 points. The outward-rounded paired pointwise interval [1.053966, 1.063470] misses this value. Such a miss can occur with a pointwise interval. The plotted values for panel (b) use exact probabilities throughout.

Run `python -B figure.py` to verify both figures. It compares all coordinates for Supplementary Figure 2 against `expected/rank.tex` and checks the segment endpoints for Supplementary Figure 1 in `expected/finite.tex` against the five-bit bounds, the 128-table comparison and the cyclic-64 certificate. To write a fresh copy of Supplementary Figure 2 use `python -B figure.py plot.tex`. The two TikZ files in `expected/` supply the corresponding plots in the supplement. Only the fixed tables and their named relabelings enter the list experiment. Repeated fresh reports use the fixed penalized table.

<a id="proof-checks"></a>

## Finite checks for the proofs

Run `python -IB checks/run_checks.py` to test finite cases of the moment identities, projections, privacy bounds and transfer constructions, including the coefficients in Part I. The driver runs eight scripts in a temporary directory, checks three regenerated CSV files and compares its output with `checks/verification.txt`. Finite examples alone do not prove the asymptotic statements.

Run `python -IB checks/examples.py` for the numerical comparisons in Parts K and L, including the one-bit rule, the antichain threshold and the risk bound. Run `python -IB checks/inmodel.py` for the four-coordinate example with a tie for second place in Part L.1.

<a id="lean-checks"></a>

## Selected finite checks in Lean 4

Use Lean 4.19.0 with its standard library. From the repository root, run

~~~sh
python -IB lean/check_inputs.py
python -IB lean/run_lean.py
~~~

The first command requires only Python. It compares the grid endpoints of the 140 unscaled rectangles, roots for 19 bands, all 129 weight rows and 185 entries in the two tests of Part J against `bounds/converse/verify.py` and `bounds/span.py`. The second command invokes Lean on each source and checks the reported axioms. If `lean` is outside the search path, pass `--lean` followed by the absolute path to the executable. Use `--jobs 1` to process one file at a time.

| File | Supplement | Scope |
|---|---|---|
| `lean/A1.lean` | B.6 | The unscaled test on the 7 × 20 grid in $(\ell,x)$, with endpoints in units of $10^{-4}$. The label A1 comes from the [expanded proof](bounds/converse/Proof.md#a1). |
| `lean/Repeat.lean` | B.5 | Repeated tensor indices and the 19 intervals of width 0.002 used for $T'_i$. This argument is B2 in the expanded proof. |
| `lean/Rows.lean` | B.7 | Binomial masses, rounding and the lower bound of 7.99388 μbit conditional on the supplied row bounds. In `Repeat.lean` and `Rows.lean`, `w` is the weight $i$, and `p16` and `t16` encode $P_i$ and $T'_i$ in units of $10^{-16}$. |
| `lean/Span.lean` | J | The tests at span thresholds 0 and 11, using the pair lower bound of 7.99388 μbit. The probability conclusions require the full input domain and worst excess at most 9.43075 μbit. |

The 29 printed reports cover selected theorems. On Lean 4.19.0, 28 report no axioms and the rounding lemma `Rows.floorSound` uses `propext` and `Quot.sound`. The analytical reduction, the complete Python verifier and the remaining 1,342 scaled and central rectangles are outside the Lean checks. The Python verifier checks all 1,482 rectangles using rational arithmetic.

## Additional finite checks

`python -B finite_identities.py` checks the 124-bit lower bound on total communication under the original privacy constraint and the 119-bit implication when five bits are sent upstream. It enumerates compatible regular-output families on 4 through 8 coordinates and independently sums the signed third moment of the hypergeometric overlap for M=3 through 32. These tests validate specific identities and examples. The general proofs appear in the paper and supplement.

The finite identities script also checks the modular arithmetic in Part E for the historical parameters.

<a id="provenance"></a>

## Public data and implementation provenance

The US General Services Administration's Digital Analytics Program supplies the frozen aggregate `data/traffic.json`, recorded at 2026-11-29T02:08:50.106Z. The query measures sessions across 20 published source rows. Ten rows name literal hosts. Their 74,850,441 sessions define the frequency prior, conditional on inclusion, out of 1,811,092,538 sessions in the table. Before hashing, we shorten six of the ten names, including secure.login.gov to login.gov. The complete mapping from host strings to hash inputs is frozen in `data/literal_sources.json`. Uniform public cohort membership and the repeated fixed-domain panels are modeling choices. This dataset comprises aggregate counts and carries no individual trajectories. [Data download](https://analytics.usa.gov/data/) · [Live table, which changes over time](https://analytics.usa.gov/data/live/top-traffic-sources-30-days.json) · [Definitions](https://analytics.usa.gov/definitions)

For each metric in Chromium 36, the [service](https://github.com/chromium/chromium/blob/36.0.1985.143/components/rappor/rappor_service.cc#L120-L173) accumulates [samples](https://github.com/chromium/chromium/blob/36.0.1985.143/components/rappor/rappor_metric.cc#L21-L23) between exports by [OR in a Bloom filter](https://github.com/chromium/chromium/blob/36.0.1985.143/components/rappor/bloom_filter.cc#L20-L31). Distinct samples can jointly mark more than two positions. The finite experiments model one string per report.

The historical channel and its permanent/instantaneous split follow Úlfar Erlingsson, Vasyl Pihur and Aleksandra Korolova, *RAPPOR: Randomized Aggregatable Privacy-Preserving Ordinal Response* (2014), sections 2 and 5.4. Both hashed coordinates use the historical Chromium seeds 2c and 2c+1 for cohort c. A duplicate index leaves a single marked bit. The driver recompiles the pinned CityHash and verifies the historical Test/Bar vectors and every one of the 320 host/cohort masks. [Original paper](https://research.google/pubs/rappor-randomized-aggregatable-privacy-preserving-ordinal-response/) · [Chromium service parameters](https://chromium.googlesource.com/chromium/src/+/refs/tags/36.0.1985.143/components/rappor/rappor_service.cc) · [Bloom filter](https://chromium.googlesource.com/chromium/src/+/refs/tags/36.0.1985.143/components/rappor/bloom_filter.cc) · [Unit tests](https://chromium.googlesource.com/chromium/src/+/refs/tags/36.0.1985.143/components/rappor/bloom_filter_unittest.cc)

`cityhash/City.cpp` and `cityhash/City.h` retain Google's 2011 copyright and permissive license notices. They come from the smhasher commit pinned by Chromium. `vector.cc` is a small driver. All other experimental inputs in the archive are synthetic constructions or derived aggregate summaries. [Pinned dependency](https://chromium.googlesource.com/chromium/src/+/refs/tags/36.0.1985.143/.DEPS.git) · [CityHash source](https://chromium.googlesource.com/external/smhasher.git/+/e87738e57558e0ec472b2fc3a643b838e5b6e88f/City.cpp)
