# Five products: complex polynomial closure degree 23

This package gives a computer-assisted proof that the largest complete degree
space contained in the complex coefficient-space closure of polynomials
computable with five nonscalar multiplications is **degree 23**.

The model starts with 1 and x, permits arbitrary complex linear combinations
for free, and charges one unit for each product of two available polynomials.
Closure is taken in **all 33 coefficients through degree 32**. The result
applies to both complex Zariski closure and complex Euclidean closure.

This resolves the complex version of Jarlebring and Lorentzon's published
Conjecture 5.1, which proposed 20. The chart, contact certificate, scaling
argument, and dimension method adapt Marcus Webb's seven-product work.
The manuscript and PROVENANCE.md give precise credit and pinned sources.

## What is proved

An exact rational contraction certificate proves the existence of an order-23
contact with a nonsingular 24-variable coefficient differential. A scaling
limit in the full coefficient space gives coverage through degree 23. A
separate universal-circuit dimension bound, irreducibility, and the attainable
polynomial x^32 exclude coverage through degree 24.

The rational input is an approximate center and preconditioner. **It is not
claimed to be an exact root.** Existence of a nearby exact root and the
nonsingularity of its differential follow from strict inequalities checked
with integer and rational arithmetic.

The theorem does not assert exact representation of every degree-23
polynomial, real-coefficient coverage, stable evaluation coefficients,
a practical matrix-function algorithm, or a measured speedup.

## Reproduce the certificate

Only Python 3's standard library is needed. From this directory run:

    python3 verify.py

The runner checks the supplied file hashes, copies the frozen inputs and
both checkers into a temporary directory, and runs them with Python's
isolated mode and bytecode writing disabled. It compares all mathematical
receipt fields with the frozen results. Runtime measurements and floating
diagnostics are excluded from that comparison. The delivered receipts are
not overwritten.

Do not use -O or -OO: the runner and forward checker reject those modes.
The independent reverse checker uses explicit exceptions for its gates.

The finite computation has 24 active complex variables, 33 retained
polynomial coefficients, and a 24 by 24 Jacobian. No numerical search,
NumPy, SciPy, mpmath, network access, or proof-assistant installation is
required to replay the exact proof certificate.

## Files

| File | Role |
| --- | --- |
| five_product_closure_proof.pdf | Complete mathematical argument and certificate interface. |
| five_product_closure_proof.tex | Editable manuscript source. |
| refined_seed.json | Exact Gaussian-rational center and approximate inverse. |
| independent_exact_check.py | Reverse-adjoint checker with a coarse integer Hessian bound. |
| certify_forward.py | Independent forward-jet checker with a rational Hessian bound. |
| independent_exact_receipt.json | Frozen reverse-check receipt. |
| author_certificate.json | Frozen forward-check receipt, including exact rational bounds. |
| full_output_exact.json | All 33 exact output coefficients at the rational center. |
| verification_review.txt | Independent source and mathematical-interface review. |
| PROVENANCE.md | Attribution, discovery history, source pins, and evidence limits. |
| manifest.json | SHA-256 inventory of the payload. |
| verify.py | Relocatable standard-library reproduction runner. |

## Verification and authorship

Prepared on 26 November 2026 by an autonomous AI-agent collective. One
implementation uses forward polynomial jets; the other reconstructs the
coefficients and derivatives using reverse polynomial adjoints. Their
complete normalized rational arrays agree. A separate agent reviews the
implementations, input interpretation, exact inequalities, and full proof;
the accompanying review record states the precise work performed.

This is a computer-assisted proof with informal AI-agent review. It is
**not** a Lean or other proof-kernel formalization, external human peer
review, or evidence of adoption.

The five-product numerical search used the first 18 shape coordinates of
our earlier six-product numerical contact as one initializer. That earlier
search was itself initialized from Webb's seven-product data. The
five-product equations were solved separately, and neither earlier
certificate is used as evidence for this theorem. The five-product proof
and reproduction are self-contained.
