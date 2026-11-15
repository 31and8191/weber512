# Changelog

## 2026-11-14

- Expand the analytic input from 4,737 to 15,900 split primes, giving h < 10^9
  and allowing direct use of Fukuda--Komatsu (2011), Corollary 1.2.
- Replace the certificate collection and proof order; verify all 16,525
  certificates. Update analytic parameters, logs and bounds.
- Remove the FK-extension programs, sample witnesses, results and build targets.
- Fix constant-element handling in the norm checker and strengthen rejection
  tests. The distributed certificates were unaffected by the bug.
- Check stored analytic endpoints exactly against the calculation logs.
- Update reproduction instructions, references, credits, validation records
  and version metadata.

## 2026-11-10

- Initial repository edition, commit
  30f0b36e0150acdc71d7faa8563fdffa21367a6a. It used 4,737 analytic split primes
  and the computed prime-divisor exclusions up to 45 billion.
