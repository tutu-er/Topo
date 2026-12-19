"""Exact algebra and a deliberately strict scalar relaxation. Run python -m audit.general."""

import sympy as sp


def sharp():
    a, t, x, R = sp.symbols("a t x R", positive=True)
    D = a * (R + t)
    # x=d-d*, D(d)=D+a*x. Stationarity fixes k-d*=D*(1+D)/a.
    info = (D * (1 + D) / a - x) * (D + a * x) / (1 + D + a * x)
    assert sp.factor(D**2 / a - info - a * x * x / (1 + D + a * x)) == 0
    b, c = sp.symbols("b c", positive=True)
    cross = b / (b + c)
    assert sp.cancel(cross / (b * (R + cross)) - 1 / ((R + 1) * b + R * c)) == 0
    limit = (2 * sp.sqrt(2) + sp.sqrt(3)) ** -2
    d = sp.sqrt(6) - 1
    assert sp.simplify(1 - 2 / d**2 - limit) == 0
    assert sp.simplify(d - 1 - sp.sqrt(2) / (sp.sqrt(2) + sp.sqrt(3))) == 0
    assert (2 - sp.sqrt(3)) / 4 > limit
    print("Exact ceiling, percent:", (100 * limit).evalf(14))


def strict():
    # v=(1,1.44,4,9), prices=1, n=1. A rational diagonal shift certifies 2/3.
    v = [1, sp.Rational(36, 25), 4, 9]
    C = sp.diag(*v) + sp.ones(4)
    M = sp.ones(4) - sp.diag(1, *([sp.Rational(3, 2)] * 3))
    residual = sp.Rational(3, 2) * C - M * M.T
    assert residual[0, :] == sp.zeros(1, 4)
    assert all(residual[1:i, 1:i].det() > 0 for i in (2, 3, 4))
    u = sp.Matrix([0, 1, 1, 1]) / sp.sqrt(3)
    w = sp.Matrix([1, 0, 0, 0]) / sp.sqrt(3)
    assert u.dot(u) == 1 and w.multiply_elementwise(u).is_zero_matrix
    assert sum(u) * sum(w) == 1 and w.dot(C * w) == sp.Rational(2, 3)
    D = sp.sqrt(2 + 3 / v[1]) - 1
    d = 1 + v[1] * (D - 1)
    assert 1 < d < 2 and 1 / (v[1] * D**2) < sp.Rational(2, 3)
    print("Unattainable sorted floor:", (1 / (v[1] * D**2)).evalf(), "attained optimum 2/3")


def two():
    A, B, z, G = sp.symbols("A B z G", positive=True)
    H = A * z + B * (1 - z)
    D = H**2 - 4 * G**2 * z * (1 - z)
    f = (H + sp.sqrt(D)) / 2
    assert sp.factor(sp.diff(f, z, 2) - 2 * G**2 * (A * B - G**2) / D ** sp.Rational(3, 2)) == 0
    eta = sp.symbols("eta", positive=True)
    k = (B - eta) / (A + B - 2 * eta)
    subs = {z: k, G**2: A * B - eta**2}
    assert sp.factor(D.subs(subs) - eta**2) == 0
    assert sp.factor((2 * sp.diff(H, z) * eta + sp.diff(D, z)).subs(subs)) == 0
    print("Two-lateral convexity and stationary point verified.")


def balanced():
    # Ten homes and the example forcing three trials. The mixture is interior.
    for prices in ([2, 2, 1, 1], [2, 2, 2, 1]):
        K, P = sum(prices), sum(1 / sp.Integer(x) for x in prices)
        d = P / (1 + sp.sqrt(1 + P * K / 20))
        c = [d * x * x / K for x in prices]
        assert max(c) < 1 and all(1 < sp.Rational(20 * x, K) < 9 for x in prices)
        assert sp.simplify(P - 2 * d - K * d**2 / 20) == 0
        b = [sp.sqrt(1 - x) for x in c]
        if prices[2] == 2:
            assert b[0] < b[-1] < 3 * b[0]
            assert all(sp.simplify(b[-1] - j * b[0]) != 0 for j in (-3, -1, 1, 3))
        print("Prices", prices, "exact equal-power variance:", sp.radsimp(20 / (K * d**2)))


def protection():
    # b=sqrt(2)-1. The chord of sqrt(b^2+(1-b^2)c) is b+(1-b)c.
    b, r = sp.sqrt(2) - 1, 1 + sp.sqrt(2)
    y, s = sp.symbols("y s", nonnegative=True)
    assert sp.simplify(b + (1 - b) * y**2 - y - (1 - b) * (1 - y) * (1 / sp.sqrt(2) - y)) == 0
    assert sp.simplify(1 / (1 - b * b) - r / 2) == 0
    # Sharp case k=4, g=1, mu=2r. First two cosines are 1, other two are b.
    P, A, d = 2 + 2 / r, 2 + 2 * b, 2 / r + 2 * b**2
    assert sp.simplify(P - d - b * A * (1 + A**2 / (8 * r))) == 0
    assert 1 < 8 * r * b / A < 8 * r / A < 4 * r - 1
    assert sp.simplify((1 + 8 * r / A**2) / (P - d) / ((1 + r) / 2) - r / 2) == 0
    # The sharper price-two bound for x=gm/mu<=1, s=sqrt(1+9x/4).
    assert (
        sp.factor(
            6 * sp.Rational(1, 5)
            - 8 * (1 + s) ** 2 / (3 * (5 + 4 * s**2))
            - 2 * (4 * s - 5) ** 2 / (15 * (5 + 4 * s**2))
        )
        == 0
    )
    print("Sharp protection ratios: (1+sqrt(2))/2 and 6/5 for price ratio two.")


if __name__ == "__main__":
    sharp()
    strict()
    two()
    balanced()
    protection()
