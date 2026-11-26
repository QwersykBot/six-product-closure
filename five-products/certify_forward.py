#!/usr/bin/env python3
"""Exact forward-jet contraction check for a five-product order-23 contact.

Gaussian-integer polynomial jets retain all 33 coefficients. Every jet
has denominator D**parameter_degree. An active scalar parameter has
derivative numerator D, so derivatives are with respect to the rational
parameters, not their integer encodings. Fixed e6=1 has derivative zero.

The diamond-norm contraction and full-graph derivative-triple majorant
adapt Webb's pinned degree-47 method to q4..q5. This finite exact check
is not a proof-kernel formalization; an independent reverse-adjoint
implementation reconstructs the contact map separately.
"""
import hashlib, json, math, time
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O or -OO")

BASE = Path(__file__).resolve().parent
SEED = BASE / "refined_seed.json"
EXPECTED = "e1f1f1bb62f46962f38bca140148e9b3c5e77fb865c89759a0c27cf3efac41a6"
raw = SEED.read_bytes()
assert hashlib.sha256(raw).hexdigest() == EXPECTED
data = json.loads(raw)
assert data["active_indices"] == list(range(24))
assert data["target_degree"] == 23 and data["full_degree"] == 32
D = int(data["theta_denominator"])
DB = int(data["inverse_denominator"])
theta = [tuple(map(int, z)) for z in data["theta_numerators"]]
B = [[tuple(map(int, z)) for z in row] for row in data["inverse_numerators"]]
assert len(theta) == 25 and theta[24] == (D, 0)
assert len(B) == 24 and all(len(row) == 24 for row in B)
r = Q(int(data["certificate_radius"]["numerator"]),
      int(data["certificate_radius"]["denominator"]))
POW = [D**k for k in range(10)]
ZERO = (0, 0)
CPU = time.process_time()


def gauss_mul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])


def diamond(a):
    return abs(a[0])+abs(a[1])


def trim(p):
    while p and p[-1] == ZERO:
        p.pop()
    return p


def pscale(p, s):
    if not p:
        return []
    if s == 1:
        return p
    return [(s*a, s*b) for a, b in p]


def padd(a, b):
    n = max(len(a), len(b))
    out = []
    for j in range(n):
        x = a[j] if j < len(a) else ZERO
        y = b[j] if j < len(b) else ZERO
        out.append((x[0]+y[0], x[1]+y[1]))
    return trim(out)


def pmul(a, b):
    if not a or not b:
        return []
    out = [[0, 0] for _ in range(len(a)+len(b)-1)]
    aa = [(i, x, y) for i, (x, y) in enumerate(a) if x or y]
    bb = [(j, x, y) for j, (x, y) in enumerate(b) if x or y]
    for i, ar, ai in aa:
        for j, br, bi in bb:
            out[i+j][0] += ar*br-ai*bi
            out[i+j][1] += ar*bi+ai*br
    return trim([tuple(x) for x in out])


# Jet = (polynomial numerator, 24 derivative-polynomial numerators, D exponent).
def mono(k):
    return ([ZERO]*k+[(1, 0)], [None]*24, 0)


def param(j):
    grads = [None]*24
    if j < 24:
        grads[j] = [(D, 0)]
    return (trim([theta[j]]), grads, 1)


def jadd(a, b):
    d = max(a[2], b[2])
    sa, sb = POW[d-a[2]], POW[d-b[2]]
    value = padd(pscale(a[0], sa), pscale(b[0], sb))
    grad = []
    for x, y in zip(a[1], b[1]):
        if x is None and y is None:
            grad.append(None)
        else:
            grad.append(padd(pscale(x or [], sa), pscale(y or [], sb)))
    return (value, grad, d)


def jsum(items):
    out = ([], [None]*24, 0)
    for item in items:
        out = jadd(out, item)
    return out


def jmul(a, b):
    grad = []
    for x, y in zip(a[1], b[1]):
        if x is None and y is None:
            grad.append(None)
        else:
            grad.append(padd(pmul(x or [], b[0]), pmul(a[0], y or [])))
    return (pmul(a[0], b[0]), grad, a[2]+b[2])


one, x, x2, x3, x4 = [mono(k) for k in range(5)]
par = [param(j) for j in range(25)]
alpha, b, c, eta = par[:4]
Qjet = jadd(x4, jmul(alpha, x3))
R = jsum([jmul(Qjet, Qjet), jmul(jmul(b, x2), Qjet),
          jmul(jmul(c, x), Qjet), jmul(eta, x3)])
basis = [one, x, x2, Qjet, R]
off = 4
for k in (4, 5):
    count = k-1
    left = jsum([basis[-1]]+[jmul(par[off+j], basis[j+1]) for j in range(count)])
    right = jsum([basis[-1]]+[jmul(par[off+count+j], basis[j+1]) for j in range(count)])
    basis.append(jmul(left, right))
    off += 2*count
    print(json.dumps({"stage": f"exact_q{k}",
                      "cpu_seconds": time.process_time()-CPU}), flush=True)
phi = jsum([jmul(par[18+j], basis[j]) for j in range(7)])
assert phi[2] == 9
DEN = POW[9]
coeffs = phi[0]+[ZERO]*(33-len(phi[0]))
assert len(coeffs) == 33 and coeffs[32] == (DEN, 0)
F = coeffs[:24].copy()
F[23] = (F[23][0]-DEN, F[23][1])
J = []
for i in range(24):
    J.append([(g[i] if g is not None and i < len(g) else ZERO) for g in phi[1]])
assert len(J) == 24 and all(len(row) == 24 for row in J)
print(json.dumps({"stage": "full_values_and_forward_J_ready",
                  "cpu_seconds": time.process_time()-CPU}), flush=True)

# Exact integer matrix products; B rows correspond to active variables.
COMMON = DB*DEN
BF = []
for row in B:
    acc = [0, 0]
    for a, f in zip(row, F):
        v = gauss_mul(a, f)
        acc[0] += v[0]
        acc[1] += v[1]
    BF.append(tuple(acc))
eps = Q(max(map(diamond, BF)), COMMON)
defect_rows = []
for i in range(24):
    row_total = 0
    for j in range(24):
        re = 0
        im = 0
        for k in range(24):
            z = gauss_mul(B[i][k], J[k][j])
            re += z[0]
            im += z[1]
        if i == j:
            re -= COMMON
        row_total += abs(re)+abs(im)
    defect_rows.append(row_total)
delta = Q(max(defect_rows), COMMON)
beta = Q(max(sum(diamond(z) for z in row) for row in B), DB)
print(json.dumps({"stage": "exact_inverse_bounds_ready",
                  "cpu_seconds": time.process_time()-CPU}), flush=True)

# Full coefficient-norm triple bounds: no polynomial truncation occurs.
def tadd(a, b):
    return tuple(x+y for x, y in zip(a, b))


def tsum(items):
    out = (Q(0), Q(0), Q(0))
    for p in items:
        out = tadd(out, p)
    return out


def tmul(a, b):
    v, d, h = a
    w, e, k = b
    return (v*w, d*w+v*e, h*w+2*d*e+v*k)


const = (Q(1), Q(0), Q(0))
tp = [(Q(diamond(theta[j]), D)+r, Q(1), Q(0)) if j < 24 else const
      for j in range(25)]
tQ = tadd(const, tmul(tp[0], const))
tR = tsum([tmul(tQ, tQ), tmul(tmul(tp[1], const), tQ),
           tmul(tmul(tp[2], const), tQ), tmul(tp[3], const)])
tb = [const, const, const, tQ, tR]
off = 4
for k in (4, 5):
    count = k-1
    left = tsum([tb[-1]]+[tmul(tp[off+j], tb[j+1]) for j in range(count)])
    right = tsum([tb[-1]]+[tmul(tp[off+count+j], tb[j+1]) for j in range(count)])
    tb.append(tmul(left, right))
    off += 2*count
H = tsum([tmul(tp[18+j], tb[j]) for j in range(7)])[2]
q = delta+beta*H*r
selfmap = eps+q*r
bsep = abs(Q(theta[1][0], D)-2)
assert r > 0 and eps >= 0 and delta >= 0 and beta > 0 and H >= 0
assert delta < 1, "center inverse defect not below1"
assert q < Q(1, 2), "contraction bound not below1/2"
assert selfmap < r, "self-map bound fails"
assert bsep > r, "b!=2 not certified"
# Deliberately loose exact headlines, also convenient for the proof text.
thresholds = {"epsilon_le_1e_minus_150": eps <= Q(1, 10**150),
              "delta_le_1e_minus_150": delta <= Q(1, 10**150),
              "beta_le_1e6": beta <= 10**6,
              "H_le_1e30": H <= 10**30,
              "q_lt_1e_minus_60": q < Q(1, 10**60)}
assert all(thresholds.values())


def norm_entry(z, den):
    g = math.gcd(math.gcd(abs(z[0]), abs(z[1])), den)
    return [str(z[0]//g), str(z[1]//g), str(den//g)]


def canonical_hash(obj):
    return hashlib.sha256(json.dumps(obj, separators=(",", ":")).encode()).hexdigest()


Fcan = [norm_entry(z, DEN) for z in F]
Jcan = [[norm_entry(z, DEN) for z in row] for row in J]
Pcan = [norm_entry(z, DEN) for z in coeffs]


def fraction(v):
    return {"numerator": str(v.numerator), "denominator": str(v.denominator)}


def order10(v):
    if not v:
        return "zero"
    e = len(str(abs(v.numerator)))-len(str(v.denominator))
    while v < Q(10)**e:
        e -= 1
    while v >= Q(10)**(e+1):
        e += 1
    return {"floor_log10": e,
            "scientific_approx_DIAGNOSTIC": f"{float(v/Q(10)**e):.12g}e{e}"}


exact_output = BASE / "full_output_exact.json"
exact_output.write_text(json.dumps({
    "format": "complex Gaussian rational triples [real numerator,imag numerator,positive denominator], joint gcd reduced",
    "source_seed_sha256": EXPECTED, "coefficients_0_to_32": Pcan}, indent=2)+"\n")
report = {
    "status": "PASS_EXACT_ARITHMETIC", "proof_kernel_formalized": False,
    "seed_sha256": EXPECTED,
    "checker_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "method": "independent forward Gaussian-integer polynomial jets; all33coefficients; degree9 common denominator; full-graph rational triple Hessian bound",
    "active_indices": list(range(24)), "fixed_e6": [1, 0],
    "rational_bounds": {
        "radius": fraction(r), "epsilon": fraction(eps), "delta": fraction(delta),
        "beta": fraction(beta), "H": fraction(H), "q": fraction(q),
        "epsilon_plus_qr": fraction(selfmap), "abs_real_b_minus_2": fraction(bsep)},
    "exact_inequalities": {"delta_lt_1": delta < 1, "q_lt_half": q < Q(1, 2),
                           "selfmap_strict": selfmap < r, "b_separation": bsep > r,
                           **thresholds},
    "diagnostics_NOT_PROOF": {name: order10(v) for name, v in [
        ("epsilon", eps), ("delta", delta), ("beta", beta), ("H", H),
        ("q", q), ("epsilon_plus_qr", selfmap)]},
    "canonical_hashes": {"F24": canonical_hash(Fcan), "J24x24": canonical_hash(Jcan),
                         "full33": canonical_hash(Pcan)},
    "full_output_file_sha256": hashlib.sha256(exact_output.read_bytes()).hexdigest(),
    "cpu_seconds": time.process_time()-CPU,
    "analytic_inference": "Exact inequalities imply a unique zero of F in the stated diamond ball and invertible selected complex Jacobian by Banach and Neumann; external mathematical proof still separately reviewed."
}
dest = BASE / "author_certificate.json"
dest.write_text(json.dumps(report, indent=2)+"\n")
print(json.dumps({"stage": "PASS_EXACT_ARITHMETIC", "report": str(dest),
                  "report_sha256": hashlib.sha256(dest.read_bytes()).hexdigest(),
                  "canonical_hashes": report["canonical_hashes"],
                  "diagnostics": report["diagnostics_NOT_PROOF"],
                  "cpu_seconds": report["cpu_seconds"]}), flush=True)
