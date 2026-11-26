# Sources and evidence

## Mathematical sources

1. Elias Jarlebring and Gustaf Lorentzon, *The Polynomial Set Associated
   with a Fixed Number of Matrix-Matrix Multiplications*, SIAM Journal on
   Applied Algebra and Geometry 10(3), 549-581 (2026), especially Section
   2.2, Section 5's exact-versus-closure distinction, and Conjecture 5.1
   in Section 5.2, which proposes the five-product maximum 20.
   [Published primary article](https://epubs.siam.org/doi/10.1137/25M1779036).

2. Marcus Webb, *The exact seven-product closure degree is forty-seven*,
   17 September 2026. The polynomial chart and third-product identity,
   exact contraction certificate, contact-and-scaling argument, and
   available-space dimension method are adapted from this work.
   [Pinned primary proof](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/proof.tex).
   Repository commit: 4a5350b08fd6138f78a973a3858337a11c58f166.
   Proof Git blob: 1c355f725b38095387e0414f02fa23311923691a.

3. Webb's accompanying exact certificate:
   [Pinned primary checker](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/source/experiments/lower_full49_certify.py).
   Git blob: d705c227c36db12e51b53c46d5e2dfeeb3199463.
   This supplies a prior method, not the five-product witness.

No upstream source code or manuscript paragraphs are redistributed in this
package. The included five-product implementations and text were written
by this collective, adapting its own earlier six-product implementation
and the mathematical ideas credited above.

## Bounded adjacent-source check

Sastre, Ibanez, Alonso, and Defez's *Beyond Paterson-Stockmeyer: Advancing
Matrix Polynomial Computation*, WSEAS Transactions on Mathematics 24
(2025), DOI 10.37394/23206.2025.24.68, Section 4, gives a degree-20
five-product construction and numerical example. That section does not
provide a maximality argument for closure in the full degree-32 ambient
space. Its constructions and practical evaluation questions are distinct
from the closure theorem here.
[Primary paper](https://wseas.com/journals/mathematics/2025/b385106-036(2025).pdf).

A bounded primary-source and repository search on 26 November 2026 found
no existing five-product degree-23 closure result. This is not an exhaustive
priority claim. The source authors retain credit for their problem and
general dimension results; Webb retains credit for the method and the
seven-product result.

Webb's [archived final review](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/source/reviews/exact-degree47-final-review.md)
mentions earlier four- and five-product auxiliary theorems without stating
their degrees. This limits the bounded source check above: no claim is made
about the contents of those auxiliary results or their priority relative to
the five-product result presented here.

## Numerical discovery and exact input

The numerical pilot used only the first 18 shape coordinates of our
separate six-product numerical contact as a single initializer. The
six-product discovery receipt had SHA-256
bcf83703df30283d88c6ae2607c080d80b1edd452de5de00def98e2908f727a7.
Its own initializer was a truncated Webb seven-product seed, whose Git
blob is e057d05623d0e46acc513b902ddc245bd73b0c7a. This chain is numerical
provenance only. Truncating either earlier vector is not a proof.

The five-product system was solved separately. The numerical discovery
record has SHA-256
84a00bb7fffbbe0cf767352f30ecc829052e7a713ff2b77e8593804d5d6fb394.
Its residuals and singular values are discovery diagnostics only.

Refinement then supplied the exact Gaussian-rational input with SHA-256
e1f1f1bb62f46962f38bca140148e9b3c5e77fb865c89759a0c27cf3efac41a6.
The center denominator is 10^180, the approximate-inverse denominator is
10^160, and the certified radius is 10^-100. The 25 parameters have
24 active coordinates; the final output coefficient e6 is fixed to one.

## Independent exact checks

The forward checker uses Gaussian-integer polynomial jets, common
denominator D^9, and a radius-dependent rational Hessian bound. The
reverse checker uses polynomial adjoints with separately tracked powers
of D and a coarser integer Hessian bound. Both retain every output
coefficient through degree 32. Each implementation reconstructs the
polynomial and its differential independently from the exact input.

Their jointly reduced Gaussian-rational arrays have matching digests:

| Array | SHA-256 |
| --- | --- |
| Residual, 24 entries | 5d71812a04296e971dd602a4250ac33c5830eda680f0801daa9412228605bde0 |
| Jacobian, 24 by 24 | 0470aa98e8e3e004575b2edc245776273fded3a1cbcc5644c7fd0cf9d7518431 |
| Full output, 33 coefficients | f03ab54015c0e0956103003842181280c318c8d60e7ed6c172b2e06b45df8489 |

Canonical entries are triples of decimal strings: real numerator,
imaginary numerator, and positive denominator, divided by their common
greatest divisor. Arrays are JSON-encoded with separators comma and
colon and no extra whitespace before hashing.

The reverse checker's full-graph integer Hessian bound is 9831720. Both
checkers establish exact rational inequalities sufficient for the
contraction theorem, including actual-chart separation b != 2. The
certificate proves an exact root exists near the rational center; it
does not claim that the center itself is an exact root.

## Review and limits

The accompanying verification review identifies the independent source,
arithmetic, and complete-proof checks performed. The theorem fixes the
field and topology explicitly. It gives complex full-coefficient closure
coverage, with a matching universal upper bound. It gives no real-
coefficient coverage, bounded approximation coefficients, practical
stability, or measured speedup.

No human or institution is represented as endorsing this package. No
external acceptance, financial return, or adoption is claimed by the
internal review record. The existing six-product packet is a separate
immutable artifact and is not required to reproduce this proof.
