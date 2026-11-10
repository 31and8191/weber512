# The class number of the real cyclotomic field of conductor 512

Computational repository by **Jon Grantham and Michael J. Smith** for the unconditional result
**h(Q(zeta_512)^+) = 1**. The field has degree 128 and discriminant 2^1023.

The repository contains:

- The 4,737 split rational primes used in the analytic calculation, with compact
  principality certificates for them and their dependencies.
- A sparse-element search program and a separate PARI-only certificate checker.
- The interval-arithmetic sources and inputs for the residue and regulator bounds.
- Code to regenerate and independently check the Fukuda–Komatsu witnesses for
  all 29,146,401 relevant primes q below 45 billion.

## Build and check

Requirements: Python 3.10 or later, a C++20 compiler with 128-bit integer support (GCC or Clang), FLINT 3 with Arb, PARI,
GMP, MPFR, and GSL, including development headers. Python uses only its standard
library.

```sh
make -j1 PREFIX=/path/to/library/installation
make verify
make smoke
```

For libraries installed in standard compiler search paths, use `make -j1`.
`FLINT_PREFIX`, `PARI_PREFIX`, `GSL_PREFIX`, `CXX`, `CPPFLAGS`, and `LDFLAGS`
can be supplied separately. See [reproduction instructions](docs/REPRODUCE.md).

`make verify` checks every distributed principality certificate and the exact
arithmetic used to shorten the analytic bounds. It does not run the interval
integration or the full FK computation. `make smoke` regenerates two small FK
batches, replays three recorded examples, exercises the prime search,
and confirms rejection of corrupted evidence.

To recompute the interval bounds:

```sh
python3 -B scripts/run_analytic.py all
```

To reproduce a short FK interval:

```sh
python3 -B scripts/run_fk.py --lo 1000000000 --hi 1000004096
```

The optional full calculation is substantial:

```sh
python3 -B scripts/run_fk.py --full --workers 1
```

Each batch is generated and independently replayed before its witness files are
discarded. Small receipts remain. Use `--keep-witnesses` only if local retention
is wanted.

## Principal-prime discovery

The distributed certificates suffice to check principality without searching.
To run a fresh search from the public Miller seeds:

```sh
python3 -B scripts/recover_primes.py --workers 1 --seconds 35 --waves 50
```

The program searches for elements whose norms establish principality of the
listed primes. It saves checkpoints and checks every accepted norm and
factorization exactly. The search is randomized; the command above can be
repeated to continue from a checkpoint. See the [method](docs/PRINCIPALITY_METHOD.md)
and [search instructions](docs/REPRODUCE.md#principal-prime-search).

## Results and contributions

The adopted bounds are r_K<0.142, h_K R_K<7.92e114,
G_M>4.416e103, R_K>1.76e104, and h_K<4.5e10.
All 64 faithful characters were excluded for each relevant prime q.

AI assistance and published sources are credited in
[CONTRIBUTIONS.md](CONTRIBUTIONS.md).

[MANIFEST.json](MANIFEST.json) identifies the exact distributed files.
[VALIDATION.json](VALIDATION.json) records completed checks.

## Copyright and license

© Institute for Defense Analyses (IDA), 2026. The code was developed by the
IDA Center for Computing Sciences operating as a Federally Funded Research and
Development Center using U.S. Government funds.

The CCS-developed code is provided under the MIT License in [LICENSE](LICENSE).
External software and published inputs are credited in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
