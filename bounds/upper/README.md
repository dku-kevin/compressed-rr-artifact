# Five-bit upper bound

From this directory run

~~~sh
python -IB verify.py
~~~

The checker uses only the Python standard library.
It reads 136 tables and their positive rational weights from
[tables.json](tables.json) and [law.json](law.json), then checks one protocol
on all singleton and pair inputs. See Part C of the supplement for the proof.

## Quantities represented in the checker

* Each column is a 32-bit unsigned mask with bit 0 for address 0.
  The first coefficient in each table record is multiplied by the
  corresponding integer in `ratio` before normalizing over labels.
* `D` is a common denominator for the normalized label probabilities and
  the binomial targets. The code stores counts and capacities multiplied
  by this denominator. The arrays `a`, `x`, `s` and `bit` have denominator
  \(U=10^{46}\). The likelihood constants \(H,L\) have denominator
  \(R=247\), and their products have denominator \(S=R^2\).
* The pair check computes \(P_e\) in units of \(1/(SU)\), the sum of
  mixed-row parameters in units of \(1/U\), and \(C_e\) rounded down to
  units of \(1/U\). The logarithm of \(C_e/(HL)\) uses the exact ratio.
  Exact matching corrections and signed tree transfers are defined
  by their rational formulas in the supplement. The verifier propagates
  absolute upper bounds on the pair residuals, which suffices to prove
  privacy and bound the cost change without summing fractions of
  unrelated large denominators.
* The singleton check propagates signed integer residuals in units
  \(1/(DRU)\), including the finite-grid rounding of the normalized column.
  A transfer affects at most 31 partners of one entry. Both the singleton
  and the matching multiplier uncertainties enter the privacy test.
* Trees are maximum-weight spanning trees, breaking ties by decreasing
  ordered endpoint pair. Each component is rooted at a vertex of maximum
  weighted degree in the original graph, breaking ties by smallest index.
* All comparisons use integers or rational arithmetic. The reported
  upper limits for both input sizes use the same trial scale on each row.
  Their maximum bounds every prior, including priors assigning mass to
  both sizes. The values are rounded upward to 15 decimal places in
  microbits.

