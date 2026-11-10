# Method and mathematical premises

Let alpha=zeta512+zeta512^(-1), and let C0(x)=2, C1(x)=x,
Cj(x)=x*C(j-1)(x)-C(j-2)(x). The minimal polynomial of alpha is C128.
The bases are b0=1, bj=Cj(alpha) for j>0, and ck=b0+...+bk.
Sparse sums in either basis are integral. Their use follows Miller's
Sections 8–9 (arXiv:1405.1094v1; reference M14 in `references.bib`).

To reduce the cost of factoring norms, the search first removes known principal
rational-prime factors using a gcd with their product. It also strips small nonsplit primes, whose ideals are principal
by the proper-subfield argument below. A prime remainder gives a useful
one-unknown relation without general integer factorization. Every retained
certificate nevertheless includes a complete exact prime factorization.

In a targeted search, the target prime is first divided out with exponent 1.
Any remaining product of nonsplit-prime norms is a square, since their residue
degrees are even. When the residual cofactor is a square, its word-size square
root is factored completely. If all those prime factors are nonsplit, the
proper-subfield argument proves them principal and establishes the target.
Squares involving an unknown completely split prime are rejected by this rule.

For a missing target p, directed searches choose a root r of C128 modulo p and
evaluate every basis element at r. Signed triples of these residues are stored
in a fixed-size hash table. A second sparse sum is matched to an opposite triple,
producing an element that vanishes at r and is therefore in the prime ideal
(p,alpha-r). All indices are checked for distinctness. This is a modular search
constraint, not a proof that its output has prime norm.

For p=1 mod512, a primitive 512th root is found in F_p and its trace gives r.
For p=-1 mod512, a primitive 512th root is constructed in F_(p^2); its norm is 1,
so its trace belongs to F_p. The code checks C128(r)=0. Different roots are used
as a shard proceeds, so the search is not confined to one of the 128 primes
above p. Hash collisions can discard search opportunities but cannot create a
false certificate: every retained element has its exact norm recomputed, and
target divisibility is checked again.

Real embedding products cheaply screen for norms below a chosen cutoff. This
floating-point screen is heuristic. It can miss candidates and supports no
exhaustiveness assertion. It is never used to prove the value of a retained norm.

Exact discovery norms use the quadratic tower alpha -> alpha^2-2. If
P(x)=A(x^2)+x*B(x^2) and y=x^2-2, its relative norm is
A(y+2)^2-(y+2)*B(y+2)^2. Reduction modulo the smaller field's C-polynomial and
iteration give the exact integer norm. The separate PARI checker computes
integer polynomial resultants and proves every factor prime. The search uses
FLINT and PARI, and the checker uses PARI; both depend on GMP.

The principality rule is: a principal ideal whose exact norm
contains just one not-yet-proved split rational prime p, with exponent 1, proves
one prime ideal above p principal. Galois conjugation then proves all its
conjugates principal. A relation with two unknown primes is retained for later
propagation; it does not by itself establish either prime. The code does not
infer principality from a repeated unknown factor.

The unique prime above 2 is principal (alpha has norm 2). For an odd nonsplit
rational prime, its decomposition field is a proper intermediate field, with
known class number 1. Its prime extends inertly to the prime in K, so that prime
is principal. Miller's class-number-one result for the real field of conductor
256 and its subfields supplies the required class numbers.

The 11 seed certificates use Miller's Section 8 coefficients and the Section 9
example for 1142783. The numerator in that example has norm 2^2*1142783, so the
principality rule above applies. The seed coefficients and complete
factorizations are included in `data/principality/public-miller-seeds.json`.
The checker verifies them by exact resultants.
