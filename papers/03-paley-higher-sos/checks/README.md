# Finite checks for Paper 03

Run the following from this directory. The recorded environment uses CPython 3.12 with the versions in [requirements.txt](requirements.txt). Assertions must be enabled. The shell script sets the numerical libraries to a single thread.

```sh
python -m pip install -r requirements.txt
sh verify.sh > local.log
diff -u validation.log local.log
```

Check the exit status as well as the log. Dictionary order and final floating-point digits can vary. All inputs needed after installation are included. The tests check identities and finite examples. They cannot certify the asymptotic arguments or the unspecified constants.

| Script | Check |
| --- | --- |
| matching.py | Actual graphic subalgebras, matched pairs and the enlarged-algebra negative control |
| tutte.py | Recursive cuts, odd components and exposure |
| pin_collisions.py, quotients.py | Exact equality patterns with pins, and partial matching inclusion-exclusion |
| attachments.py | Alternating sums on repeated labels with terminal and internal positions |
| flow.py | Integer coefficients of the triangular matrix equations against direct polynomial division |
| support.py, sectors.py, cyclic.py | Local sign spectra, a full trace reconstruction and cyclic supports |
| condition.py | Rational conditional moments, event order and positive definiteness |
| obstruction.py, density.py, inverse.py | Exact fourth coefficients, sign intervals and the variance obstruction |
| ports.py | Exhaustive repeated-slot types at excess one through three in the four-copy argument, with sample boundary sizes |
| count_path.py | The count generating function, the variance, the differentiated row identity, binomial cancellation and Hermite tests |
| path.py | Exact Bareiss checks for the two matched examples and the floating-point degree-six grid on pp. 37–38 |

The helper `links.py` builds exact bitset neighbourhoods. To run just the grid, use `OPENBLAS_NUM_THREADS=1 python -B path.py --grid`. The frequency calculation uses every translation orbit of clique rows. It tests the zero frequency and one representative of each of the two nonzero square classes. The grid omits points outside the mean interval or with nonpositive clique entries in either table. It reports a separate count for absolute minimum eigenvalue below one hundred-millionth in either table.

## Rebuilding the 509-prime data

Each row of [edge_counts.txt](edge_counts.txt) gives the prime and the orders, edge counts and triangle counts of the common neighbourhood of vertices 0 and 1. To regenerate it with a GNU-compatible C++17 compiler, run

```sh
g++ -O3 -march=native -std=c++17 edge_counts.cpp -o edge_counts
./edge_counts > recount.txt
diff -u edge_counts.txt recount.txt
```

The range is all primes congruent to one modulo four up to 8192. The recompiled output was compared byte for byte with the included data.
