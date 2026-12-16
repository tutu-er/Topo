"""One classroom example with four trees, six homes and two actuators.

All inequalities for the integer comparison use outward-rounded normal
tails. The continuous calculation is separate: only the 48-trial count
vectors below are schedules. See the short derivation accompanying the
paper for the analytic optimality of the distance designs.
"""
from fractions import Fraction as F
from math import ceil, floor
import json

from multi.algebra import menu, proper, require
from multi.reliability_check import Q, S
from multi.solve import as_lower, as_upper
from .converse import root, tails
from .panel import explicit
from .proof import E, exact_values, fixed, normal, quantile

HALF = F(1, 2)
EPS = F(1, 20)
# Hypotheses: contracted, AB, AC, BC. Only A and C can actuate.
PANEL = explicit(proper(3), menu(3, [0, 2]))
KL = [20, 0, 0, 10, 0, 0, 10, 8]
RISK = [18, 0, 0, 9, 0, 0, 9, 12]
RELAXED = [12, 0, 0, 6, 0, 0, 6, 5]  # proportions, denominator 29


def price_vector():
    """Numerator of 6 F_AB + 17 F_AC + 6 F_BC at fixed trunk gaps."""
    p = PANEL
    require(p.edge_masks[:3].tolist() == [[0, 3], [0, 5], [0, 6]], "Ordering")
    price = []
    for j in range(p.m):
        raw = F(0)
        for i, (weight, shift) in enumerate([(6, F(1, 4)), (17, HALF), (6, F(1, 4))]):
            raw += weight*(int(p.sa[i, j])+2*int(p.sb[i, j])*shift+int(p.sc[j])*shift**2)/3
        price.append(raw)
    require(price == [0, 8, 5, 24, 5, 8, 24, 12], "Unexpected slot prices")
    return list(map(int, price))


def universal():
    """A supporting line for the necessary flat-tree error at K=133.

    Write h=F_AC. The other two average at most 1-17h/12. Tangents
    to q(f)=Q(sqrt(E K f)-u) at a nearby feasible design give a
    global lower bound. If any distance is below 2u the binary
    converse already applies. The witness 0.37265 requires no solver.
    """
    k = 133
    h = F(37265, 100000)
    f = 1-F(17, 12)*h
    u, uh = quantile(.05)

    def line(x):
        d, dh = root(E*k*x)
        low, high = floor((d-uh)*Q), ceil((dh-u)*Q)
        require(low > 0, "Tangent domain")
        q, _, phi, _ = normal(high)
        c_lo = E*k*phi/(2*S*dh)
        c_hi = E*k*normal(low)[3]/(2*S*d)
        return F(q, S)+c_lo*x, c_hi

    a, b = line(f)
    c, d = line(h)
    # 6(F_AB+F_BC)+17 F_AC <= 12
    low = 2*a+c-12*max(b/6, d/17)
    require(low > EPS, "Missing universal converse")
    return as_lower(low)


def flat(f, k):
    u, _ = quantile(.05)
    return sum(tails(root(E*k*v)[1]-u)[0] for v in f[:3])


def check(n, k, penalty, name):
    """Bound every row without assuming independence across rivals."""
    p = PANEL
    f = exact_values(p, n)
    costs = sum(int(c)*v for c, v in zip(p.price, n, strict=True))
    slots = sum(int(m)*v for m, v in zip(p.meters, n, strict=True))
    require(costs <= 80*sum(n) and slots <= sum(n) and min(f) > 0, "Resource or separation")
    d = [[F(0) for _ in range(4)] for _ in range(4)]
    for x, i, j in zip(f, p.graph.left, p.graph.right, strict=True):
        d[i][j] = d[j][i] = E*k*x
    bias = [-F(t, 1000) for t in penalty]

    def margin(i, j):
        numer = d[i][j]/2+bias[i]-bias[j]
        require(numer > 0, "Margin sign")
        return root(numer**2/d[i][j])

    risks = [sum(tails(margin(0, j)[0])[1] for j in range(1, 4))]
    for i in range(1, 4):
        bl, b = margin(i, 0)
        value = tails(bl)[1]
        for j in range(1, 4):
            if i == j:
                continue
            # Given a loss to j, charge only outcomes beating flat.
            # rho is the cosine between comparison normals i->0 and i->j.
            a = margin(i, j)[0]
            num = d[i][0]+d[i][j]-d[0][j]
            r, _ = root(num**2/(4*d[i][0]*d[i][j]))
            require(0 < r < 1 and num > 0 and a >= b, "Monotone conditioning")
            lo, hi = root(1-r*r)
            v = r*a-b
            value += tails(a)[1]*tails(v/(hi if v >= 0 else lo))[1]
        risks.append(value)
    low = universal() if name == "risk" else as_lower(flat(f, k-1))
    require(max(risks) < EPS and low > .05, "Unclosed sample interval")
    cert, _ = fixed(p, n)
    return dict(name=name, n=n, penalty=penalty, samples=k, excluded=k-1,
                lower=low, upper=list(map(as_upper, risks)), separation=list(map(str, f)),
                cost_per_trial=costs/(10*sum(n)), slots_per_trial=slots/sum(n), sufficient=cert)


def example():
    # Analytic integer maximin: a slot left unused loses 12 units
    # of supporting price. A one-meter pulse loses at least four.
    # Meeting z=59/144 forces D>=20 double pulses, from 48 F_AC
    # <= D+S/4. The mean of the other two distances forces S=0, D=20.
    z = F(59, 144)
    defect = 48*(12-29*z)
    require(4 < defect < 7 and 48*z-F(1, 4) > 19 and 48-F(17, 12)*20 == 48*z,
            "Integer optimality argument")
    require(min(exact_values(PANEL, KL)) == z and
            min(exact_values(PANEL, RELAXED)) == F(12, 29), "Distance witnesses")
    return dict(prices=price_vector(),
                risk=check(RISK, 134, [0, 1318, 439, 1318], "risk"),
                distance=check(KL, 139, [0, 890, 958, 890], "distance"),
                fractional=check(RELAXED, 138, [0, 912, 912, 912], "fractional"))


if __name__ == "__main__":
    print(json.dumps(example(), indent=2))
