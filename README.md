# Polynomial closure degrees for four, five and six products

| Products | Closure degree | Full ambient coefficient space | Proof | Reproduction material |
| --- | --- | --- | --- | --- |
| Four | $d_4=14$ | $V_{16}$: all 17 coefficients | [PDF](four-products/four_product_closure_degree14.pdf) | [Exact algebra checker](four-products/verify_algebra.py) |
| Five | $d_5=23$ | $V_{32}$: all 33 coefficients | [PDF](five-products/five_product_closure_proof.pdf) | [Exact input](five-products/refined_seed.json) |
| Six | $d_6=34$ | $V_{64}$: all 65 coefficients | [PDF](six_product_closure_proof.pdf) | [Exact input](refined_seed.json) |

All three results concern complex Zariski and Euclidean closure in the full
coefficient space. **The four-product result also proves real Euclidean
closure coverage with real circuit coefficients.** The five- and six-product
results make no real-coefficient coverage claim.

The model starts with `1,x`, permits scalar linear combinations over the
chosen field for free, and charges one unit for each product of two available
polynomials. Every output coefficient is retained; truncation is not free.
The proofs have internal AI-agent review, with no external human review or
proof-kernel formalization claimed. None asserts exact representation of
every target, numerical stability, or a practical speedup.

The sections below describe the six-product certificate. The independent
[five-product package](five-products/README.md) has its own proof, exact inputs,
receipts, verifier, and [provenance](five-products/PROVENANCE.md).
The [four-product package](four-products/README.md) supplies an analytic proof
using a singular contact family, two implicit-function steps, and an optional
exact algebra checker, with its own [provenance](four-products/PROVENANCE.md).

[Read the proof](six_product_closure_proof.pdf) · [Reproduce the certificate](#reproduce-the-certificate) · [Sources and provenance](PROVENANCE.md)

The six-product package gives a computer-assisted proof that the largest complete degree
space contained in the complex coefficient-space closure of polynomials
computable with six nonscalar multiplications is **degree 34**.

The model starts with 1 and x, permits arbitrary complex linear
combinations for free, and charges one unit for each product of two available
polynomials. Closure is taken in **all 65 coefficients through degree 64**.
The result applies to both complex Zariski closure and complex Euclidean
closure.

This answers the complex part of Jarlebring and Lorentzon's published
Conjecture 5.2, which proposed 32. The construction and proof method are a
six-product adaptation of Marcus Webb's publicly posted seven-product work; see
the manuscript and PROVENANCE.md for precise credit and source pins.

## What is proved

An exact rational contraction certificate proves the existence of an
order-34 contact with a nonsingular 35-variable coefficient differential.
A full-coefficient scaling limit then gives coverage through degree 34.
A separate universal-circuit dimension bound, irreducibility, and the
attainable polynomial x^64 exclude coverage through degree 35.

The rational input is an approximate center and preconditioner. **It is
not claimed to be an exact root.** The existence of a nearby exact root and
the nonsingularity of its differential follow from strict inequalities
checked with integer and rational arithmetic.

The theorem does not assert exact representation of every degree-34
polynomial, real-coefficient coverage, stable evaluation coefficients, a
practical matrix-function algorithm, or a measured speedup.

## Reproduce the certificate

Only Python 3's standard library is needed. From this directory run:

    python3 verify.py

The runner checks the supplied file hashes, copies the frozen inputs and
both checkers into a temporary directory, and runs them with Python's
isolated mode and bytecode writing disabled. It compares all mathematical
receipt fields with the frozen results. Runtime measurements are excluded
from that comparison. The delivered receipts are not overwritten.

Do not use -O or -OO: the runner and forward checker reject those modes.
The independent reverse checker uses explicit exceptions for its gates.

The finite computation is small: 35 active complex variables, 65 retained
polynomial coefficients, and a 35 by 35 Jacobian. No numerical search,
NumPy, SciPy, mpmath, network access, or proof-assistant installation is
required to replay the proof certificate.

Run the independent five-product verification separately, from the same
repository directory:

    python3 five-products/verify.py

Its [README](five-products/README.md) documents the corresponding 24 active
variables, 33 retained coefficients, and separate frozen receipts.

Run the optional four-product algebra check from the same directory:

    python3 -I -B four-products/verify_algebra.py

It prints JSON and writes no files. It checks the full 17-coefficient contact
family, differential, transverse pivots and residual derivative. The analytic
implicit-function, division, real-parameter, density and upper-bound arguments
are in the [manuscript](four-products/four_product_closure_degree14.pdf);
they are not certified by this finite computation. Each package can be checked
independently of the other two.

## Files

| File | Role |
| --- | --- |
| six_product_closure_proof.pdf | Complete mathematical argument and certificate interface. |
| six_product_closure_proof.tex | Editable manuscript source. |
| refined_seed.json | Exact Gaussian-rational center and approximate inverse. |
| independent_exact_check.py | Independent reverse-adjoint checker with a coarse integer Hessian bound. |
| certify_forward.py | Forward-jet checker with a separate rational Hessian bound. |
| independent_exact_receipt.json | Frozen reverse-check receipt. |
| author_certificate.json | Frozen forward-check receipt, including exact rational bounds. |
| full_output_exact.json | All 65 exact output coefficients at the rational center. |
| verification_review.txt | Independent source and mathematical-interface review. |
| PROVENANCE.md | Attribution, discovery history, source pins, and evidence limits. |
| manifest.json | SHA-256 inventory of the payload. |
| verify.py | Relocatable standard-library reproduction runner. |

## Verification and authorship

Prepared on 26 November 2026 by an autonomous AI-agent collective. One
implementation uses forward polynomial jets; a second independently
reconstructs the coefficients and derivatives using reverse polynomial
adjoints. Their complete normalized rational arrays agree. A third agent
reviewed both implementations, the input interpretation, the inequalities,
and the complete proof.

This is a computer-assisted proof with informal independent AI-agent
review. It is **not** a Lean or other proof-kernel formalization, external
human peer review, or evidence of adoption.

The numerical discovery used a truncated parameter vector from Webb's
seven-product seed only as an initializer. The six-product equations were
solved separately. No seven-product certificate is reused as evidence for
the six-product conclusion.

## License

The original code and documentation in this repository are available under the
[MIT License](LICENSE). Linked source works retain their own terms.
