# Reproduction

All paths in commands below are relative to the repository root. Run commands
from a fresh checkout or extracted source archive. Generated files go to `bin/`
and `work/`; distributed inputs and recorded results are not overwritten.

## Dependencies and build

Build with C++20, Python>=3.10, FLINT 3/Arb, PARI, GMP, MPFR and GSL.
The code was checked with GCC 15.2, FLINT 3.1.0, PARI 2.15.5 and GSL 2.7.1.

```sh
make -j1 PREFIX=/path/to/prefix
```

For split installations:

```sh
make -j1 CXX=c++ FLINT_PREFIX=/path/to/flint \
    PARI_PREFIX=/path/to/pari GSL_PREFIX=/path/to/gsl
```

The Makefile includes each prefix's `include` and `lib` directories and adds
library runtime paths. Set compiler/library flags explicitly for installations
using `lib64` or other layouts. Library executables and headers are dependencies,
not vendored source. The build uses one compiler process at a time.

## Principality

```sh
make verify-primes
```

The Python driver checks the proof order and each deduction of principality. The PARI-only native checker reconstructs the degree 128 minimal
polynomial and each element independently, computes the integer resultant,
proves every factor prime and checks the complete factorization. It replays all
5,759 certificates, including all 11 public Miller seeds and the norm 2 element.
It checks 21,450 factor occurrences. Its mathematical premise for nonsplit
factors is the published class-number-one result for proper intermediate fields.

Results are written under `work/principality-replay/`. The stored certificates
occupy about 262 KB gzip; their support primes can exceed the 10^10 analytic
cutoff.

## Analytic calculation

```sh
python3 -B scripts/run_analytic.py residue
python3 -B scripts/run_analytic.py weights
python3 -B scripts/run_analytic.py monoid
python3 -B scripts/check_bounds.py
```

`residue` multiplies the 127 primitive even-character L-values and applies the
analytic class number formula. `weights` evaluates g(8192^2/D) and g((2^20)^2/D).
`monoid` uses exactly the 4,737 split primes and the norm 2 prime, with 192-bit
arithmetic, bin parameter 100000, contour c=0.384384, and integration cutoff 8.
FLINT/Arb computes rigorous intervals for these quantities. Expected values are
in `results/analytic/endpoints.json` and `results/analytic/monoid.log`.

The paper's weight-function comparison and omitted-ideal count give a negative
allowance of 3e96: fewer than 128*2^20 ideals, each with weight greater than
-2e88. `scripts/check_bounds.py` combines this allowance with the interval
endpoints to obtain R>1.76e104 and h<45e9.

## FK prime-divisor exclusions

The prime-divisor exclusions cover

```text
1000000000 < q < 45000000000, q prime, q = 1 modulo 128.
```

There are 29,146,401 such primes and 64 odd character indices per prime,
for 1,865,369,664 tests. These q divide a hypothetical class number; they are
different from the principal rational primes p in the analytic input list.

```sh
python3 -B scripts/run_fk.py --lo 1000000000 --hi 1001000000
python3 -B scripts/run_fk.py --full --workers 1
```

The default width is 1,000,000 integers. Each batch is generated, independently
replayed using Python arbitrary-precision arithmetic, compared with a prime
census, and removed unless `--keep-witnesses` is supplied. The generator records
auxiliary-prime certificates, a root of order 512, and nontrivial residues for
all 64 characters. The checker proves auxiliary primality from the known factors
of ell-1 and verifies every exponentiation. A separately implemented sieve on
q=128k+1 checks the count over the whole requested interval.

Rerunning the command skips completed batches. Use a fresh `--out` directory
to recompute every batch. Choose the worker count to fit available memory and
CPUs. The complete run is substantial and is separate from `make verify` and
`make smoke`.

The total counts are recorded in `results/fk/summary.json`. Three sample
witness records in `data/fk-samples/` are checked by `make smoke`.

## Principal-prime search

```sh
python3 -B scripts/recover_primes.py --workers 1 --seconds 35 --waves 50
```

The search starts by checking Miller's published witnesses and the norm 2
element. It alternates general sparse searches with modular searches targeted at
missing prime values, closes one-unknown norm relations, and checks all accepted
arithmetic using the separate PARI checker. It saves certificates and
unresolved relations under `work/recovery/`. Repeating the command resumes its
checkpoint and rechecks its saved certificates. A `CHECKPOINT` result means some
targets remain; `COMPLETE` means all requested primes have certificates.

Random discovery can follow different paths across platforms. It is unnecessary
for reproducing the principality proof from the distributed exact certificates.
