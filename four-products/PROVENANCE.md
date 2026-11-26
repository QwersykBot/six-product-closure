# Provenance and scope: four products, closure degree 14

Prepared 26 November 2026. This standalone proof determines the universal
coverage maximum as 14 for complex Euclidean closure, complex Zariski
closure, and real Euclidean closure. The ambient space always includes
all coefficients through degree 16.

## Primary problem and model correspondence

Elias Jarlebring and Gustaf Lorentzon, *The Polynomial Set Associated with a
Fixed Number of Matrix-Matrix Multiplications*, SIAM Journal on Applied
Algebra and Geometry 10(3), 549–581 (2026):

https://epubs.siam.org/doi/10.1137/25M1779036

The coordinator and a separate source reviewer read the published article's
model in Section 1, complex coefficient-image closure in Section 2.2, the
reduced-pattern discussion in Sections 4.2–5, and equations (5.2)/(5.5).
The paper's exact-degree notation has closure equal to the degree-at-most-d
space denoted Vd in our manuscript.

Equation (5.2) states the complex closure maximum 12; this proof corrects
it to 14. Equation (5.5)'s exact-evaluation claim is separate. The paper's
dimension bound is not contradicted: a 16-dimensional image closure can
contain the 15-dimensional V14. Reduced degree patterns alone do not
exhaust lower-degree limits of circuits that still have degree 16 before
the limit. The proof controls these higher coefficients explicitly.
This source assessment is confined to the stated closure conclusion.

The real theorem here concerns real Euclidean closure, with real circuit
coefficients at every sufficiently small nonzero real scaling parameter. It is proved using
a real base point and uniqueness under complex conjugation. It is not
inferred by merely substituting real targets into a complex construction.

## Credited prior method

Marcus Webb, *The exact seven-product closure degree is forty-seven*,
17 September 2026, OpenProblemsInNLA:

https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/proof.tex

- Repository commit: `4a5350b08fd6138f78a973a3858337a11c58f166`.
- Proof Git blob: `1c355f725b38095387e0414f02fa23311923691a`.
- Sections 2, 4, and 5 supply the chart and third-product identity,
  full-coefficient contact/scaling framework, and dimension/irreducibility
  argument, respectively.

These methods are explicitly credited. The particular degree-14 argument
handles a singular contact family: a transverse inverse, parity-forced
analytic division, and a second scalar implicit function solve the missing
equation. It does not assert that the original contact Jacobian is invertible.

The text and optional checker in this package were written independently by
the collective. Webb's manuscript and code are linked rather than
redistributed. No earlier five-, six-, or seven-product theorem is a premise.

## Discovery and review chain

A bounded numerical degree-14 experiment found singular contacts. Their
rank deficiency was initially a reason to stop direct nonsingular-contact
certification, not evidence that degree-14 coverage was impossible.

The collective then derived an explicit even contact curve with full output
x^14+x^16. Its odd differential has a one-dimensional cokernel. Exact hand
calculation and a small symbolic check produced its coefficients and the
uniform nonzero transverse minor. The degree-13 cokernel coefficient
vanishes identically, while the degree-11 coefficient has simple zeros at
w^2=5 and w^2=-7.

The coordinator proposed exploiting the real zero w=sqrt(5) after depressing
the target polynomial. Two other agents independently audited the joint
analytic factorization, both implicit-function steps, full coefficient
convergence, and real-parameter argument. The author assembled the complete
standalone proof; the coordinator read it in full. A separate full-file
review and the accompanying code/replay review record the final gates.

An intermediate algebraic theorem proving 13<=d4<=14, together with its
separate optional checker, remains a correct independent result. It is not
a dependency of the present proof. Neither that proof's numerical precursor
nor any high-precision numerical seed is included or required here.

## Optional arithmetic checker

`verify_algebra.py` independently reconstructs the full circuit differential
with reverse polynomial adjoints. Its coefficient ring is Q[w,w^-1],
implemented directly with `fractions.Fraction`. It verifies the entire
17-coefficient contact family, the odd differential table and its cokernel,
the nonzero six-by-six odd minor, and the eight even elimination pivots
with w fixed. Parity blocks are checked explicitly.

The exact residual derivative is

    K(w) = -lambda_11/lambda_3
         = (w^2-5)(w^2+7)/(1280w^2).

Specialization in Q(sqrt(5)) verifies its zero and nonzero derivative. The
checker does not attempt to replace the manuscript's analytic uniqueness,
joint division, implicit-function, density, or upper-bound reasoning.
All acceptance checks use explicit exceptions; there is no numerical rank
tolerance and no assertion that disappears under Python optimization.

## Bounded literature check

A targeted primary-source search found no existing universal four-product
V13 or V14 full-coefficient closure theorem. This is a bounded absence of
found prior work, not an exhaustive priority guarantee.

The current MF14 README at the repository pin above has Git blob
`f64d47ca0a0e34b4f34476aea18121edb386a0ab` and records seven-product results.
Webb's earlier degree-44 proof, blob
`da4aaa1119f2b6f03a360bdb30a9c2320ef2a959`, has a simultaneous four-product
border lemma through degree 12:

https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree44-2026-09-17/proof.tex

The adjacent evaluation framework at https://arxiv.org/html/2603.23143v1
was also inspected. Its cost formula uses five products at degree 13,
and its Psi(13,A) example has degree 12; those statements do not duplicate
the full-space closure theorem here.

Webb's [archived final review](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/4a5350b08fd6138f78a973a3858337a11c58f166/references/webb-mf14-degree47-2026-09-17/source/reviews/exact-degree47-final-review.md)
mentions earlier four- and five-product auxiliary theorems without stating
their degrees. This limits the bounded source check above: no claim is made
about the contents of those auxiliary results or their priority relative to
the four-product result presented here.

## File identities and limits

- Complete original degree-14 proof draft SHA-256:
  `78248f6c6ad32022d3307a46c5d3d712a33284d1cb15ebd198d4aa12b9053881`.
- Independent analytic/real-branch gate SHA-256:
  `e64fde75ae12be0942f961ca6c80dc0ff8b8d864dcbc9ed64bdacad25d3fc2b8`.
- Optional standard-library checker SHA-256:
  `c1017b3a96afcc34cc5e43166cc6ce85bcf79a3869bfefebacb4459b04202e9c`.

The manifest binds the exact final manuscript, checker, receipt, review
records, and documentation. Authorship and reviews are by AI agents. No
external human acceptance, proof-assistant formalization, exact universal
degree-14 evaluation, coefficient stability, or measured speedup is claimed.
