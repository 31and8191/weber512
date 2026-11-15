# Reproduction

Run commands from the repository root. Generated files go to `bin/` and `work/`;
distributed inputs and recorded results are not overwritten.

## Dependencies and build

Use C++20, Python 3.10 or later, FLINT 3 with Arb, PARI, GMP, MPFR and GSL,
including development headers. The recorded calculations use GCC 15.2,
FLINT 3.1.0, PARI 2.15.5 and GSL 2.7.1.

```sh
make -j1 PREFIX=/path/to/prefix
```

For separate installations:

```sh
make -j1 CXX=c++ FLINT_PREFIX=/path/to/flint \
    PARI_PREFIX=/path/to/pari GSL_PREFIX=/path/to/gsl
```

The Makefile includes each prefix's `include` and `lib` directories and supplies
runtime library paths. Override the flags for installations using `lib64` or
other layouts. Dependencies are separately installed, not vendored here.

## Principality

```sh
make verify-primes
```

The Python driver checks the proof order and deductions of principality. The
PARI-only checker constructs the minimal polynomial and each element, computes
an integer resultant, proves every factor prime and checks the factorization.
There are 16,525 certificates and 67,917 factor occurrences, including all eleven
published Miller seeds and the norm 2 element. Nonsplit factors use the published
class-number-one results for proper intermediate fields; h(K)=1 is not a premise.

Outputs go under `work/principality-replay/`. Certificates for 624 supporting
split primes accompany the 15,900 analytic inputs; some supporting primes exceed
the 1.2e8 analytic cutoff. `proof-order.json` lists the order explicitly.

## Analytic calculation

```sh
python3 -B scripts/run_analytic.py residue
python3 -B scripts/run_analytic.py weights
python3 -B scripts/run_analytic.py monoid
python3 -B scripts/check_bounds.py
```

`residue` multiplies the 127 primitive even-character L-values and applies the
analytic class number formula. `weights` evaluates g(8192^2/D) and g(2^40/D).
`monoid` uses exactly the 15,900 primes in `data/principal-primes.txt`, whose
maximum is 116692991, and the prime above 2. It uses 192-bit arithmetic, bin
parameter 10000, contour c=0.401605 and integration cutoff 8. FLINT/Arb provides
rigorous intervals. Retained reference logs are in `results/analytic/`;
new calculations write logs under `work/analytic/`.

By default, `check_bounds.py` compares all four stored intervals in
`results/analytic/endpoints.json` exactly with the retained logs, checks the
residue upper bound against `residue.log`, and verifies the bound arithmetic.
Use `--analytic-dir /path/to/logs` to compare another set of logs with the same
stored endpoints. This comparison checks equality of the recorded intervals;
`run_analytic.py` separately checks that new calculations prove the paper's
rounded bounds.

The omitted negative contribution exceeds -3e96: fewer than 128*2^20 ideals,
each with weight greater than -2e88. The exact endpoint check gives
G_M>1.981e105, R>7.92e105 and hR<7.92e114, hence h<10^9.
Fukuda--Komatsu 2011, Corollary 1.2, proves that no prime below 10^9 divides the
class number of any field in the Weber tower. This completes the proof of h=1.

## Principal-prime search

```sh
python3 -B scripts/recover_primes.py --workers 1 --seconds 35 --waves 50
```

The search begins by checking Miller's published witnesses and the norm 2 element.
It alternates sparse searches with modular searches targeted at missing primes,
closes one-unknown relations and checks accepted arithmetic with the separate
PARI checker. Certificates and unresolved relations go under `work/recovery/`.
Repeating the command resumes and rechecks the checkpoint. `CHECKPOINT` means
some requested primes remain; `COMPLETE` means all have certificates.

Discovery is randomized and need not follow the same path on every platform.
Checking the distributed certificates does not require repeating the search.
