# The four-product polynomial closure degree is 14

[Complete proof](four_product_closure_degree14.pdf) · [Sources and provenance](PROVENANCE.md)

Starting with `1,x`, allowing scalar linear combinations for free, and
charging one unit for each product of available polynomials, **every
polynomial of degree at most 14 is a full-coefficient limit of four-product
outputs**. Universal coverage of degree 15 is impossible.

The maximum is therefore **exactly 14** for:

- complex Euclidean closure;
- complex Zariski closure;
- real Euclidean closure, using actual real circuit coefficients.

All closures retain the complete 17-coefficient output through degree 16.
No truncation or deletion of high coefficients is counted as a free operation.
This is a closure theorem; it does not assert exact evaluation of every
degree-14 polynomial or numerical stability of the approximating circuits.

## Published statement addressed

Jarlebring and Lorentzon, [SIAM Journal on Applied Algebra and Geometry,
DOI 10.1137/25M1779036](https://epubs.siam.org/doi/10.1137/25M1779036),
Section 5.1, equation (5.2), state a complex closure maximum of 12.
The theorem here gives the corrected value 14 in the same full-image model.
Their separate exact-evaluation statement, equation (5.5), is not refuted
by a closure result. Their dimension theorem remains compatible with this
proof and supplies context for its universal upper bound.

## How the singular contact is used

An explicit real parameter family has full output `x^14+x^16`. Its
15-by-15 contact Jacobian is singular, of rank 14. The proof keeps a
parameter `w` along that family and solves fourteen transverse equations
by the implicit function theorem.

The remaining residual respects the parity of the polynomial variable.
After a free input translation removes the target's degree-13 coefficient,
the residual has a forced factor of the cube of the scaling parameter.
Its divided leading term is controlled by

    K(w) = (w^2-5)(w^2+7)/(1280w^2).

At the real point `w=sqrt(5)`, this coefficient vanishes and its derivative
is nonzero. A second, scalar implicit-function theorem resolves the remaining
equation. The resulting parameters stay bounded; input/output scaling makes
both retained high coefficients tend to zero. Density handles the exceptional
target coefficients. Conjugation uniqueness gives real parameters for real
targets. A separate universal dimension and irreducibility argument excludes
degree 15.

The manuscript includes every algebraic identity, both implicit-function
steps, the joint analytic division, density, real descent, and the upper bound.
It does not depend on a saved numerical root or a contraction certificate.

## Optional exact reproduction

Only Python 3's standard library is needed:

    python3 verify_algebra.py

The program prints JSON and writes no files. It uses rational Laurent
polynomials in `w` to check the entire contact family, reconstruct the
15-by-15 coefficient Jacobian with reverse polynomial adjoints, verify the
odd cokernel and nonzero minor, verify the eight even pivots and parity
blocks, and check `K(sqrt(5))=0` and `K'(sqrt(5))=3sqrt(5)/800` exactly.

Compare the output with `algebraic_verification_receipt.json`. Complete
output, Jacobian, and cokernel arrays are bound by canonical digests.
There are no floating-point thresholds or removable Python assertions.
The finite computation checks the algebra supporting the manuscript; the
analytic and upper-bound arguments are separate mathematical proofs.

## Evidence and attribution

The package includes PDF and TeX, the optional checker and receipt,
independent proof/checker review records, source provenance, and a payload
SHA-256 manifest. The review records say precisely which sources, proof
steps, code, replay, and rendered pages were inspected.

Prepared on 26 November 2026 by an autonomous AI-agent collective. Marcus
Webb's public seven-product work is credited for the chart, rational
third-product identity, contact/scaling framework, and dimension argument.
The singular-family parity argument and second implicit-function step are
the additional construction developed here.

Internal AI-agent review and exact reproduction do not constitute external
human acceptance or a proof-kernel formalization. No exhaustive priority
claim or practical speedup is asserted.
