#!/usr/bin/env python3
"""Independent exact six-product contact checker, using reverse derivatives.

Only Python's standard library is required. Polynomial coefficients are pairs
of integers over a common power of the seed denominator. No coefficient is
truncated and no floating-point quantity supports an acceptance decision.
"""

import hashlib
import json
from math import gcd
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent
SEED_SHA = "5bd91df66616d9ac8b9a791ec77fac64edc13afc1dadb08c134968908d8b2445"
D = None
POWERS = None


def ca(a, b):
    return a[0] + b[0], a[1] + b[1]


def cm(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def cs(a, n):
    return a[0] * n, a[1] * n


def cnorm(a):
    return abs(a[0]) + abs(a[1])


def ppow(k):
    if k not in POWERS:
        POWERS[k] = D ** k
    return POWERS[k]


def mono(k, value=1):
    return ([(0, 0)] * k + [(value, 0)], 0)


def scalar(z):
    return ([tuple(z)], 1)


def padd(a, b):
    aa, ea = a
    bb, eb = b
    e = max(ea, eb)
    fa, fb = ppow(e - ea), ppow(e - eb)
    out = [(0, 0)] * max(len(aa), len(bb))
    for i, z in enumerate(aa):
        out[i] = ca(out[i], cs(z, fa))
    for i, z in enumerate(bb):
        out[i] = ca(out[i], cs(z, fb))
    return out, e


def pmul(a, b):
    aa, ea = a
    bb, eb = b
    out = [(0, 0)] * (len(aa) + len(bb) - 1)
    for i, z in enumerate(aa):
        if z == (0, 0):
            continue
        for j, w in enumerate(bb):
            if w != (0, 0):
                out[i + j] = ca(out[i + j], cm(z, w))
    return out, ea + eb


def psum(terms):
    out = mono(0, 0)
    for term in terms:
        out = padd(out, term)
    return out


def evaluate_and_reverse(theta):
    one, x, x2, x3, x4 = (mono(k) for k in [0, 1, 2, 3, 4])
    alpha, b, c, eta = [scalar(z) for z in theta[:4]]
    Q = padd(x4, pmul(alpha, x3))
    R = psum([pmul(Q, Q), pmul(pmul(b, x2), Q),
              pmul(pmul(c, x), Q), pmul(eta, x3)])
    q = [one, x, x2, Q, R]
    gates = []
    offset = 4
    for size in (3, 4, 5):
        u = [scalar(z) for z in theta[offset:offset + size]]
        v = [scalar(z) for z in theta[offset + size:offset + 2 * size]]
        earlier = q[1:-1]
        if len(earlier) != size:
            raise ValueError("Earlier-polynomial indexing mismatch")
        left = psum([q[-1]] + [pmul(a, r) for a, r in zip(u, earlier)])
        right = psum([q[-1]] + [pmul(a, r) for a, r in zip(v, earlier)])
        gates.append((len(q), offset, u, v, earlier, left, right))
        q.append(pmul(left, right))
        offset += 2 * size
    if offset != 28 or [len(p[0]) - 1 for p in q[2:]] != [2, 4, 8, 16, 32, 64]:
        raise ValueError("Incorrect six-product degree sequence")
    weights = [scalar(z) for z in theta[28:35]] + [one]
    output = psum([pmul(a, r) for a, r in zip(weights, q)])
    if len(output[0]) != 65:
        raise ValueError("Full coefficient vector was not retained")

    # Polynomial adjoints d(output)/d(q_i); process descendants first.
    adj = list(weights)
    columns = [None] * 35
    for index, start, u, v, earlier, left, right in reversed(gates):
        lam = adj[index]
        size = len(u)
        for j, r in enumerate(earlier):
            columns[start + j] = pmul(pmul(lam, right), r)
            columns[start + size + j] = pmul(pmul(lam, left), r)
            derivative = padd(pmul(u[j], right), pmul(v[j], left))
            adj[j + 1] = padd(adj[j + 1], pmul(lam, derivative))
        adj[index - 1] = padd(adj[index - 1], pmul(lam, padd(left, right)))
    lamR = adj[4]
    columns[1] = pmul(pmul(lamR, x2), Q)
    columns[2] = pmul(pmul(lamR, x), Q)
    columns[3] = pmul(lamR, x3)
    dRdQ = psum([padd(Q, Q), pmul(b, x2), pmul(c, x)])
    adjQ = padd(adj[3], pmul(lamR, dRdQ))
    columns[0] = pmul(adjQ, x3)
    columns[28:35] = q[:7]
    if any(col is None or len(col[0]) > 65 for col in columns):
        raise ValueError("Invalid full derivative columns")
    eJ = max(col[1] for col in columns)
    matrix = [[(0, 0) for _ in range(35)] for _ in range(35)]
    for j, (col, exponent) in enumerate(columns):
        factor = ppow(eJ - exponent)
        for i, z in enumerate(col[:35]):
            matrix[i][j] = cs(z, factor)
    return output, matrix, ppow(eJ)


def ba(a, b):
    return tuple(x + y for x, y in zip(a, b))


def bm(a, b):
    V, G, H = a
    W, K, L = b
    return V * W, G * W + V * K, H * W + 2 * G * K + V * L


def bsum(terms):
    ans = (0, 0, 0)
    for term in terms:
        ans = ba(ans, term)
    return ans


def coarse_majorant(theta):
    # Each active coordinate varies within diamond radius <= 1.
    params = [((cnorm(z) + D - 1) // D + 1, 1, 0) for z in theta[:35]]
    fixed = (1, 0, 0)
    alpha, b, c, eta = params[:4]
    Q = ba(fixed, bm(alpha, fixed))
    R = bsum([bm(Q, Q), bm(bm(b, fixed), Q),
              bm(bm(c, fixed), Q), bm(eta, fixed)])
    q = [fixed, fixed, fixed, Q, R]
    offset = 4
    for size in (3, 4, 5):
        u = params[offset:offset + size]
        v = params[offset + size:offset + 2 * size]
        earlier = q[1:-1]
        left = bsum([q[-1]] + [bm(a, r) for a, r in zip(u, earlier)])
        right = bsum([q[-1]] + [bm(a, r) for a, r in zip(v, earlier)])
        q.append(bm(left, right))
        offset += 2 * size
    return bsum([bm(a, r) for a, r in zip(params[28:35] + [fixed], q)])


def canonical(z, den):
    g = gcd(gcd(abs(z[0]), abs(z[1])), den)
    return [str(z[0] // g), str(z[1] // g), str(den // g)]


def digest(data):
    return hashlib.sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()


def upper_power_ten(num, den):
    if num == 0:
        return None
    power = 0
    if num <= den:
        while num * 10 <= den:
            num *= 10
            power -= 1
    else:
        while num > den:
            den *= 10
            power += 1
    return power


def main():
    global D, POWERS
    started = perf_counter()
    raw = (ROOT / "refined_seed.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SEED_SHA:
        raise ValueError("Frozen seed hash mismatch")
    seed = json.loads(raw)
    if seed["active_indices"] != list(range(35)) or seed["target_degree"] != 34 or seed["full_degree"] != 64:
        raise ValueError("Wrong contact problem")
    D, E = int(seed["theta_denominator"]), int(seed["inverse_denominator"])
    POWERS = {0: 1, 1: D}
    theta = [tuple(map(int, z)) for z in seed["theta_numerators"]]
    inverse = [[tuple(map(int, z)) for z in row] for row in seed["inverse_numerators"]]
    if D <= 0 or E <= 0 or len(theta) != 36 or theta[35] != (D, 0):
        raise ValueError("Wrong parameter dimensions or fixed e7")
    if len(inverse) != 35 or any(len(row) != 35 for row in inverse):
        raise ValueError("Wrong approximate-inverse dimensions")
    rn = int(seed["certificate_radius"]["numerator"])
    rd = int(seed["certificate_radius"]["denominator"])
    if not 0 < rn <= rd:
        raise ValueError("Radius must be positive and at most one")
    output, J, Jden = evaluate_and_reverse(theta)
    p, ep = output
    Fden = ppow(ep)
    F = list(p[:35])
    F[34] = ca(F[34], (-Fden, 0))
    beta_num = max(sum(cnorm(z) for z in row) for row in inverse)
    epsilon_num = 0
    delta_num = 0
    for i, row in enumerate(inverse):
        residual = (0, 0)
        for z, f in zip(row, F):
            residual = ca(residual, cm(z, f))
        epsilon_num = max(epsilon_num, cnorm(residual))
        defect_row = 0
        for j in range(35):
            value = (E * Jden if i == j else 0, 0)
            for k, z in enumerate(row):
                value = ca(value, cs(cm(z, J[k][j]), -1))
            defect_row += cnorm(value)
        delta_num = max(delta_num, defect_row)
    epsilon_den, delta_den = E * Fden, E * Jden
    V, G, H = coarse_majorant(theta)
    qnum = delta_num * E * rd + beta_num * H * rn * delta_den
    qden = delta_den * E * rd
    checks = {
        "inverse_defect_lt_one": delta_num < delta_den,
        "contraction_lt_half": 2 * qnum < qden,
        "strict_self_mapping": epsilon_num * qden * rd + qnum * rn * epsilon_den < rn * epsilon_den * qden,
        "actual_chart_b_separated_from_two": abs(theta[1][0] - 2 * D) * rd > rn * D,
        "output_monic_degree64": p[64] == (Fden, 0),
        "simple_epsilon_bound_1e_minus150": epsilon_num * 10**150 <= epsilon_den,
        "simple_delta_bound_1e_minus150": delta_num * 10**150 <= delta_den,
        "simple_inverse_norm_bound_1e6": beta_num <= E * 10**6,
        "simple_H_bound_1e30": H <= 10**30,
    }
    if not all(checks.values()):
        raise ArithmeticError(checks)
    result = {
        "status": "INDEPENDENT EXACT CONTACT AND NONSINGULARITY CERTIFICATE PASS",
        "method": "full polynomial Gaussian-integer arithmetic; reverse adjoints; integer coarse Hessian majorant",
        "seed_sha256": SEED_SHA,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "coefficient_count": len(p),
        "active_parameter_count": 35,
        "fixed_parameter": "e7=1",
        "checks": checks,
        "radius": [str(rn), str(rd)],
        "coarse_majorant_VGH": [str(V), str(G), str(H)],
        "epsilon_upper_power_of_ten": upper_power_ten(epsilon_num, epsilon_den),
        "delta_upper_power_of_ten": upper_power_ten(delta_num, delta_den),
        "inverse_norm_upper_power_of_ten": upper_power_ten(beta_num, E),
        "contraction_upper_power_of_ten": upper_power_ten(qnum, qden),
        "full_output_canonical_sha256": digest([canonical(z, Fden) for z in p]),
        "F_canonical_sha256": digest([canonical(z, Fden) for z in F]),
        "J_canonical_sha256": digest([[canonical(z, Jden) for z in row] for row in J]),
        "wall_seconds": perf_counter() - started,
        "scope": "Existence of an order34 contact and invertible low35 coefficient differential. Full-space closure coverage and the matching upper bound are separate mathematical arguments.",
    }
    (ROOT / "independent_exact_receipt.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
