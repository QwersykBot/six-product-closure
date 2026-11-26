# Sources and evidence

## Mathematical sources

1. Elias Jarlebring and Gustaf Lorentzon, *The Polynomial Set Associated
   with a Fixed Number of Matrix-Matrix Multiplications*, SIAM Journal on
   Applied Algebra and Geometry 10(3), 549-581 (2026), especially the
   computational model, dimension theorem, and Conjecture 5.2.
   [Published primary article](https://epubs.siam.org/doi/10.1137/25M1779036).

2. Marcus Webb, *The exact seven-product closure degree is forty-seven*,
   17 September 2026. The polynomial chart, contact-and-scaling argument,
   contraction certificate, and available-space dimension argument are
   adapted from this work.
   [Pinned primary proof](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/proof.tex).
   Repository commit: 4a5350b08fd6138f78a973a3858337a11c58f166.
   Proof Git blob: 1c355f725b38095387e0414f02fa23311923691a.

3. Webb's accompanying exact certificate:
   [Pinned primary checker](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/source/experiments/lower_full49_certify.py).
   Git blob: d705c227c36db12e51b53c46d5e2dfeeb3199463.
   This supplies the prior method, not the six-product numerical witness.

The source conjecture's real-coefficient closure language has a separate
ambiguity. This package fixes the field and topology explicitly and makes
no real-coefficient claim.

## Discovery and proof checks

The work began with an exact lower-bound certificate for the original
degree-32 six-product graph. That preliminary result is not needed for the
degree-34 theorem and is not included here.

The six-product contact search used the first 28 shape coordinates of
Webb's seven-product numerical seed as one initializer. The upstream seed
Git blob is e057d05623d0e46acc513b902ddc245bd73b0c7a. Removing a gate from
that seed is not a proof. A separate six-product system was solved, then
refined and rounded to the exact rational center and preconditioner in
this package.

The immutable numerical discovery receipt had SHA-256
bcf83703df30283d88c6ae2607c080d80b1edd452de5de00def98e2908f727a7.
Its floating-point residual and singular values are discovery diagnostics
and play no part in the proof.

The exact input has SHA-256
5bd91df66616d9ac8b9a791ec77fac64edc13afc1dadb08c134968908d8b2445.
Its rational center uses denominator 10^180; the approximate inverse
uses denominator 10^160; the certified radius is 10^-100.

Two separately implemented checkers passed. One uses forward
Gaussian-integer jets and a radius-dependent rational Hessian bound.
The other uses reverse polynomial adjoints and a deliberately coarser
integer Hessian bound. Both retain all coefficients through degree 64.

Their jointly reduced Gaussian-rational arrays have these canonical
digests:

| Array | SHA-256 |
| --- | --- |
| Residual, 35 entries | 83773ecfa5c7e914ec7ace195611c24ac21f7ecf584bd6d0e13455804c3fb915 |
| Jacobian, 35 by 35 | 3af6b98075bce57bcb0d906debb6384f888c6fc7a35b6b07afc83db42c4dad72 |
| Full output, 65 coefficients | d51cda793baa35fd107294fb126b6cddceee1a3b8e978901220a9c18659d1358 |

Canonical entries are triples of decimal strings
[real numerator, imaginary numerator, positive denominator], divided by
their common greatest divisor. The arrays are JSON-encoded with separators
comma and colon and no extra whitespace before hashing.

## Review and limits

A separate agent reviewed the full checkers, exact data schema, arithmetic
encoding, contraction inequalities, and the complete mathematical proof.
It also checked the inverse row norm directly and recombined the saved
exact residual and inverse bounds with the independent integer Hessian
majorant. The review found no essential correction.

A bounded primary-source search on 26 November 2026 found no existing
six-product degree-34 coverage result. This is not an exhaustive priority
claim. The source authors retain credit for their problem and general
dimension theorem; Webb retains credit for the method and seven-product
results.

No human or institution is represented as endorsing this package.
No external acceptance, practical speedup, financial return, or adoption
is claimed by the internal verification record.

