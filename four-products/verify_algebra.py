#!/usr/bin/env python3
"""Exact Laurent-polynomial checks for the four-product degree-14 proof.

Python standard library only; prints JSON and writes no files. This checks
the entire contact family, its actual differential, the transverse rank,
and the first nonzero scalar-implicit-function coefficient. The analytic
parity, division, and two-implicit-function arguments are in the manuscript.
"""

from fractions import Fraction as F
import hashlib
import json
from pathlib import Path


class L:
    """An exact Laurent polynomial in w over Q."""

    __slots__ = ("c",)

    def __init__(self, value=0):
        if isinstance(value, L):
            self.c = value.c.copy()
        elif isinstance(value, dict):
            self.c = {int(e): F(v) for e, v in value.items() if v}
        else:
            self.c = {0: F(value)} if value else {}

    def __eq__(self, other):
        return self.c == L(other).c

    def __add__(self, other):
        out = self.c.copy()
        for exponent, coefficient in L(other).c.items():
            out[exponent] = out.get(exponent, F(0)) + coefficient
        return L(out)

    __radd__ = __add__

    def __neg__(self):
        return L({e: -v for e, v in self.c.items()})

    def __sub__(self, other):
        return self + (-L(other))

    def __rsub__(self, other):
        return L(other) + (-self)

    def __mul__(self, other):
        out = {}
        for e, value in self.c.items():
            for f, other_value in L(other).c.items():
                out[e + f] = out.get(e + f, F(0)) + value * other_value
        return L(out)

    __rmul__ = __mul__

    def __pow__(self, exponent):
        if not isinstance(exponent, int):
            raise ValueError("Integer exponent required")
        if exponent < 0:
            if len(self.c) != 1:
                raise ValueError("Only nonzero Laurent monomials are inverted")
            degree, coefficient = next(iter(self.c.items()))
            return L({degree * exponent: coefficient**exponent})
        answer, base = L(1), self
        while exponent:
            if exponent & 1:
                answer = answer * base
            base = base * base
            exponent //= 2
        return answer

    def derivative(self):
        return L({e - 1: e * v for e, v in self.c.items() if e})


ZERO, ONE, w = L(0), L(1), L({1: 1})


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def mono(degree, coefficient=1):
    return [ZERO] * degree + [L(coefficient)]


def padd(a, b):
    out = [ZERO] * max(len(a), len(b))
    for i, value in enumerate(a):
        out[i] = out[i] + value
    for i, value in enumerate(b):
        out[i] = out[i] + value
    return out


def pscale(a, scalar):
    return [L(scalar) * value for value in a]


def pmul(a, b):
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, value in enumerate(a):
        if value == ZERO:
            continue
        for j, other in enumerate(b):
            if other != ZERO:
                out[i + j] = out[i + j] + value * other
    return out


def psum(*polynomials):
    out = [ZERO]
    for polynomial in polynomials:
        out = padd(out, polynomial)
    return out


def entry(poly, row):
    return poly[row] if row < len(poly) else ZERO


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    value = ZERO
    for col, element in enumerate(matrix[0]):
        if element != ZERO:
            minor = [row[:col] + row[col + 1:] for row in matrix[1:]]
            value = value + ((-1)**col) * element * determinant(minor)
    return value


def at_sqrt5(value):
    """Return the exact pair a,b with value(sqrt(5))=a+b*sqrt(5)."""
    out = [F(0), F(0)]
    for exponent, coefficient in value.c.items():
        quotient, remainder = divmod(exponent, 2)
        out[remainder] += coefficient * F(5)**quotient
    return out


def canonical(value):
    return [[e, str(v.numerator), str(v.denominator)] for e, v in sorted(value.c.items())]


def digest(value):
    return hashlib.sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def main():
    p = F(1, 32) * (w + 2 - 7 * w**-1)
    r = F(1, 32) * (-w + 2 + 7 * w**-1)
    q, s = F(1, 8) * (w - 1), -F(1, 8) * (w + 1)
    e4 = F(1, 64) * (w**2 - 5)
    e3 = F(1, 1024) * (w**2 - 18 + 49 * w**-2)
    one, x, x2, x3, Q = (mono(j) for j in (0, 1, 2, 3, 4))
    R = padd(mono(8), mono(6, F(1, 2)))
    A = psum(R, pscale(x2, p), pscale(Q, q))
    B = psum(R, pscale(x2, r), pscale(Q, s))
    output = psum(pmul(A, B), pscale(R, e4), pscale(Q, e3))
    require(len(output) == 17, "Full coefficient vector was not retained")
    require(output == padd(mono(14), mono(16)), "Entire contact-family identity failed")

    # Actual unrestricted-circuit derivatives, evaluated at this family.
    # Odd parameter values are zero, but their derivatives are retained.
    lamR = psum(A, B, [e4])
    lamQ_direct = psum(pscale(B, q), pscale(A, s), [e3])
    dRdQ = padd(pscale(Q, 2), pscale(x2, F(1, 2)))
    ja = pmul(psum(pmul(lamR, dRdQ), lamQ_direct), x3)
    jb = pmul(lamR, pmul(x2, Q))
    jc, jeta = pmul(lamR, pmul(x, Q)), pmul(lamR, x3)
    ju1, ju2, ju4 = (pmul(B, earlier) for earlier in (x, x2, Q))
    jv1, jv2, jv4 = (pmul(A, earlier) for earlier in (x, x2, Q))
    original_columns = [ja, jb, jc, jeta, ju1, ju2, ju4, jv1, jv2, jv4,
                        one, x, x2, Q, R]
    full_jacobian = [[entry(col, row) for col in original_columns] for row in range(15)]

    odd_rows = [1, 3, 5, 7, 9, 11, 13]
    odd_columns = [ja, jc, jeta, ju1, jv1, x]
    M = [[entry(col, row) for col in odd_columns] for row in odd_rows]
    expected_M = [[0, 0, 0, 0, 0, 1],
                  [e3, 0, e4, r, p, 0],
                  [0, e4, F(1, 8), s, q, 0],
                  [F(-1, 16), F(1, 8), F(-1, 4), F(1, 2), F(1, 2), 0],
                  [0, F(-1, 4), 1, 1, 1, 0],
                  [F(-1, 4), 1, 2, 0, 0, 0],
                  [3, 2, 0, 0, 0, 0]]
    require(all(M[i][j] == L(expected_M[i][j]) for i in range(7) for j in range(6)),
            "Odd derivative table differs from actual reverse derivatives")
    S = w**2
    lam = [ZERO, 1280 * S, 320 * (7 - S), 8 * (3 * S**2 - 44 * S + 105),
           4 * (-3 * S**2 + 14 * S - 35), 35 - 2 * S - S**2, ZERO]
    for col in range(6):
        require(sum((lam[row] * M[row][col] for row in range(7)), ZERO) == ZERO,
                "Cokernel identity failed at column " + str(col))
    odd_minor = determinant([M[i] for i in [0, 2, 3, 4, 5, 6]])
    require(odd_minor == -F(35, 32) * w, "Odd transverse minor failed")

    # Even coordinates with w fixed: e0,e2,e3,e4,b,S4,S2,p.
    # u4=S4/2+w/8, v4=S4/2-w/8, u2=p, v2=S2-p.
    even_rows = [0, 2, 4, 8, 14, 12, 10, 6]
    even_columns = [one, x2, Q, R, jb, pscale(padd(ju4, jv4), F(1, 2)),
                    jv2, padd(ju2, pscale(jv2, -1))]
    even = [[entry(col, row) for col in even_columns] for row in even_rows]
    even_pivots = [ONE, ONE, ONE, ONE, L(2), ONE, ONE, -F(1, 4) * w]
    for pivot in range(8):
        require(even[pivot][pivot] == even_pivots[pivot],
                "Even transverse pivot failed at index " + str(pivot))
        inverse = even_pivots[pivot]**-1
        require(inverse * even_pivots[pivot] == ONE, "Even pivot inverse failed")
        for row in range(pivot + 1, 8):
            factor = even[row][pivot] * inverse
            for col in range(pivot, 8):
                even[row][col] = even[row][col] - factor * even[pivot][col]

    # Verify the parity block decomposition of the selected 14 coordinates.
    for col in odd_columns:
        require(all(entry(col, row) == ZERO for row in even_rows), "Odd-to-even derivative is nonzero")
    for col in even_columns:
        require(all(entry(col, row) == ZERO for row in odd_rows), "Even-to-odd derivative is nonzero")

    # H=F3-a3 after solving the other equations, so H_a11=-lambda11/lambda3.
    K = -lam[5] * (lam[1]**-1)
    expected_K = F(1, 1280) * (w**2 + 2 - 35 * w**-2)
    require(K == expected_K, "Normalized residual derivative failed")
    require(lam[6] == ZERO, "Degree13 cokernel coefficient must vanish")
    require(at_sqrt5(K) == [F(0), F(0)], "Residual coefficient does not vanish at sqrt5")
    require(at_sqrt5(K.derivative()) == [F(0), F(3, 800)],
            "Scalar implicit-function derivative failed")
    require(at_sqrt5(odd_minor) != [F(0), F(0)], "Odd minor vanishes at sqrt5")

    print(json.dumps({
        "result": "PASS",
        "method": "Exact rational Laurent-polynomial arithmetic and reverse polynomial adjoints",
        "parameter_domain": "Every complex w != 0; distinguished real point w=sqrt(5)",
        "full_output": "x^14+x^16",
        "retained_coefficient_count": 17,
        "original_contact_jacobian_shape": [15, 15],
        "transverse_even_rank": 8,
        "transverse_odd_rank": 6,
        "omitted_equation_degree": 3,
        "odd_minor": "-35*w/32",
        "even_last_pivot": "-w/4",
        "normalized_residual_derivative_a11": "(w^2-5)*(w^2+7)/(1280*w^2)",
        "at_sqrt5": {"K": "0", "dK_dw": "3*sqrt(5)/800"},
        "full_output_canonical_sha256": digest([canonical(v) for v in output]),
        "full_jacobian_canonical_sha256": digest([[canonical(v) for v in row] for row in full_jacobian]),
        "cokernel_canonical_sha256": digest([canonical(v) for v in lam]),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "scope": "Checks the finite algebra supporting the manuscript. Parity, joint analytic division, both implicit-function steps, real descent, density, full-tail convergence, and the universal upper bound are mathematical arguments in the manuscript."
    }, indent=2))


if __name__ == "__main__":
    main()
