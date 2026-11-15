# The class number of the real cyclotomic field of conductor 512

Computational repository by **Jon Grantham and Michael J. Smith** for the
unconditional result **h(Q(zeta_512)^+) = 1**. The field has degree 128 and
discriminant 2^1023.

The repository contains:

- The 15,900 completely split rational primes used in the regulator calculation.
- 16,525 principality certificates, including 624 supporting split primes and
  the prime above 2, with an explicit deduction order.
- A sparse-element search program and a separate PARI-only certificate checker.
- The interval-arithmetic sources and inputs for the residue and regulator bounds.

The analytic class number formula gives hR<7.92e114. Friedman's identity and the
principal ideals give R>7.92e105, hence h<10^9. Fukuda--Komatsu's published
Corollary 1.2 excludes every prime below 10^9 from dividing h, so h=1.

See [CHANGELOG.md](CHANGELOG.md) for changes between editions.

## Build and check

Requirements: Python 3.10 or later, a C++20 compiler with 128-bit integer support
(GCC or Clang), FLINT 3 with Arb, PARI, GMP, MPFR and GSL, including development
headers. Python uses only its standard library.

```sh
make -j1 PREFIX=/path/to/library/installation
make verify
make smoke
```

For libraries in standard compiler search paths, use `make -j1`.
`FLINT_PREFIX`, `PARI_PREFIX`, `GSL_PREFIX`, `CXX`, `CPPFLAGS` and `LDFLAGS`
can be supplied separately. See the [reproduction instructions](docs/REPRODUCE.md).

`make verify` checks every distributed principality certificate and the exact
arithmetic of the analytic bounds, including exact agreement between the stored
endpoints and the retained calculation logs. `make smoke` checks rejection of corrupted
certificates and runs a short search from the published Miller seeds.

To recompute the rigorous interval bounds:

```sh
python3 -B scripts/run_analytic.py all
```

## Principal-prime discovery

The certificates suffice to check principality without searching. To start a
fresh search from Miller's published witnesses:

```sh
python3 -B scripts/recover_primes.py --workers 1 --seconds 35 --waves 50
```

The search saves checkpoints and checks each accepted norm and factorization
exactly. It is randomized; repeat the command to continue from its checkpoint.
See the [method](docs/PRINCIPALITY_METHOD.md) and
[search instructions](docs/REPRODUCE.md#principal-prime-search).

## Results and contributions

The bounds are r_K<0.142, hR<7.92e114, G_M>1.981e105,
R>7.92e105 and h<10^9. The prime-divisor exclusion is
[Fukuda--Komatsu 2011, Corollary 1.2](https://doi.org/10.1142/S1793042111004782).

AI assistance and published sources are credited in
[CONTRIBUTIONS.md](CONTRIBUTIONS.md). [MANIFEST.json](MANIFEST.json) identifies
the exact distributed files; [VALIDATION.json](VALIDATION.json) records checks.

## Copyright and license

© Institute for Defense Analyses (IDA), 2026. The code was developed by the
IDA Center for Computing Sciences operating as a Federally Funded Research and
Development Center using U.S. Government funds.

The CCS-developed code is provided under the MIT License in [LICENSE](LICENSE).
External software and published inputs are credited in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
