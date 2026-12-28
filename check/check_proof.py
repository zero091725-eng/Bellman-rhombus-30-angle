#!/usr/bin/env python3
"""Optional checks of the statements in the paper on the 30-degree rhombus.

The proof in the paper does not use this program.  The program checks the
trigonometric identities exactly (sympy) and tries to find counterexamples to
the individual statements with random input (numpy).  Passing these checks is
not a proof.

Usage:   python3 check_proof.py [seed]          (about 15 seconds)
Numbers of lemmas and formulas refer to the paper.
"""
import sys
import numpy as np

SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = np.random.default_rng(SEED)
DEG = np.pi / 180
S15 = np.sin(15 * DEG)
TARGET = 4 * S15                      # the claimed length sqrt(6) - sqrt(2)
EPS = 1e-9


def u(t):
    """unit vector of the direction t (degrees)"""
    return np.array([np.cos(t * DEG), np.sin(t * DEG)])


def p(t):
    """point of the unit circle, t degrees counterclockwise from (0, 1)"""
    return np.array([-np.sin(t * DEG), np.cos(t * DEG)])


def width(points, t):
    return np.ptp(points @ u(t))


def length(points):
    return np.hypot(*np.diff(points, axis=0).T).sum()


def random_path(kmax=8):
    """random polygonal path whose end point lies directly above its starting point"""
    n = rng.integers(1, kmax + 1)
    e = rng.normal(size=(n, 2)) * rng.exponential(1, (n, 1))
    if rng.random() < .2:             # closed path
        e = np.vstack([e, -e.sum(0)])
    E = e.sum(0)
    r = np.hypot(*E)
    if r > 1e-9:                      # rotate the end-to-end vector to (0, r)
        e = e @ np.array([[E[1], E[0]], [-E[0], E[1]]]) / r
    return np.vstack([[0, 0], np.cumsum(e, axis=0)])


# ---------------------------------------------------------------- identities
def check_identities():
    import sympy as sp
    s15, c15 = (sp.sqrt(6) - sp.sqrt(2))/4, (sp.sqrt(6) + sp.sqrt(2))/4     # sin and cos of 15 degrees
    s, t = sp.symbols('s t', real=True)
    up = lambda x: sp.Matrix([sp.cos(x), sp.sin(x)])
    pp = lambda x: sp.Matrix([-sp.sin(x), sp.cos(x)])
    rot = lambda x: sp.Matrix([[sp.cos(x), -sp.sin(x)], [sp.sin(x), sp.cos(x)]])
    d = sp.pi/180
    zero = lambda M: all(sp.simplify(sp.expand(x, trig=True)) == 0 for x in M)
    ok = {
        'value of sin 15': sp.expand(s15**2 + c15**2 - 1) == 0 and sp.expand(2*s15*c15 - sp.Rational(1, 2)) == 0
                           and 0 < s15 < c15,
        '4 sin 15 = sqrt6 - sqrt2': sp.expand(4*s15 - (sp.sqrt(6) - sp.sqrt(2))) == 0,
        '(3) s cos 15 = 1/2': sp.expand(2*s15*c15 - sp.Rational(1, 2)) == 0,
        '(10) chord formula': zero(pp(s - t) - pp(s + t) - 2*sp.sin(t)*up(s)),
        'A + B = P': zero(rot(60*d) + rot(-60*d) - sp.eye(2)),
        'sides of the parallelogram': zero(pp(-60*d) - pp(60*d) - sp.sqrt(3)*up(0))
                                      and zero(pp(-60*d) - sp.Matrix([sp.sqrt(3) - 1, 0]) - (pp(60*d) - pp(90*d))),
    }
    return all(ok.values()), ', '.join(k for k in ok if not ok[k]) or f'{len(ok)} identities hold exactly'


# ------------------------------------------------------------------- Lemma 2
def check_lemma2(n=4000):
    """Q fits into a rotated rhombus after a translation  <=>  both widths < 1/2."""
    c30 = np.cos(30 * DEG)
    V = np.array([[0, 0], [1, 0], [1 + c30, .5], [c30, .5]]) - [(1 + c30)/2, .25]
    fits = 0
    for _ in range(n):
        Q = random_path(4)
        Q = Q * rng.uniform(.1, 1.2) / max(np.ptp(Q, axis=0).max(), 1e-9)
        phi = rng.uniform(0, 180)
        R = V @ np.array([u(phi - 90), p(phi - 90)])      # strips measured in phi, phi + 30
        w1, w2 = width(Q, phi), width(Q, phi + 30)
        if abs(max(w1, w2) - .5) < 1e-6:
            continue
        A = np.array([u(phi), u(phi + 30)])
        mid = [(x.max() + x.min())/2 for x in (Q @ A[0], Q @ A[1])]
        T = Q - np.linalg.solve(A, mid)                   # the translation used in the proof
        e = np.roll(R, -1, axis=0) - R
        cr = e[:, 0]*(T[:, None, 1] - R[:, 1]) - e[:, 1]*(T[:, None, 0] - R[:, 0])
        inside = (cr > 0).all()
        assert inside == (max(w1, w2) < .5)
        fits += inside
    return True, f'{n} cases, {fits} of them fit'


# ------------------------------------------------------------- Proposition 3
def check_prop3():
    s = 2*S15
    V = np.array([[0, 0], s*u(30), [0, s]])
    t = np.arange(0, 180, .005)
    A = V @ np.array([np.cos(t*DEG), np.sin(t*DEG)])
    w = np.ptp(A, axis=0)
    m = np.maximum(w, np.roll(w, -6000)).min()
    return m > .5 - 1e-12 and abs(length(V) - TARGET) < 1e-14, f'min of max(w(t), w(t+30)) = {m:.12f}'


# ------------------------------------------------------------------- Lemma 4
def random_Z():
    """centrally symmetric convex polygon in the upper half-disc: (lengths, directions)"""
    k = rng.integers(1, 8)
    t, m = rng.uniform(-90, 90, k), rng.exponential(1, k)
    if rng.random() < .3:
        t[0] = 0
    e = m[:, None] * np.array([u(x) for x in t])
    e[e[:, 1] < 0] *= -1
    o = np.argsort(np.arctan2(e[:, 1], e[:, 0]))
    half = np.vstack([[0, 0], np.cumsum(e[o], axis=0)])
    V = np.vstack([half, half[-1] - half])
    V[:, 0] -= (V[:, 0].max() + V[:, 0].min())/2 + rng.normal() * .2 * np.ptp(V[:, 0])
    V[:, 1] += rng.exponential(.1) if rng.random() < .5 else 0
    return m / np.hypot(*V.T).max(), t


def check_lemma4(n=12000):
    worst = 1.
    for _ in range(n):
        m, t = random_Z()
        Q = random_path()
        L = length(Q)
        worst = min(worst, (L - sum(a*width(Q, b) for a, b in zip(m, t))) / L)
    return worst > -EPS, f'{n} cases, smallest relative slack {worst:.1e}'


# --------------------------------------------------------------- Section 5.2
def check_case1():
    V = np.array([p(90), p(60), p(-60), [np.sqrt(3) - 1, 0]])
    e = np.roll(V, -1, axis=0) - V
    ok = (np.hypot(*V.T) < 1 + 1e-12).all() and V[:, 1].min() > -1e-12
    ok &= np.allclose(e[0], 2*S15*u(75)) and np.allclose(e[1], np.sqrt(3)*u(0)) and np.allclose(e[:2], -e[2:])
    b = (np.sqrt(3) + 2*S15) / 2
    return ok and b > TARGET, f'bound {b:.6f} > {TARGET:.6f}'


# ------------------------------------------------------------------- Lemma 5
def random_wide_set(G):
    """Random closed set of wide directions satisfying (8).

    The 180 degrees are cut into 6G arcs; even indices are the dividing points
    and odd indices the open arcs between them.  bad[k] = 'not wide'."""
    n = 6 * G
    arc = np.zeros(n, bool)
    for _ in range(rng.integers(1, 14)):
        c, L = rng.integers(n), rng.integers(1, G + 1)
        for k in range(c, c + L):
            if not arc[(k + G) % n] and not arc[(k - G) % n]:
                arc[k % n] = True
    bad = np.zeros(2*n, bool)
    bad[1::2] = arc
    bad[0::2] = arc & np.roll(arc, 1) & (rng.random(n) < .9)
    assert not (bad & np.roll(bad, 2*G)).any()
    return bad


def check_lemma5(n=20000):
    count = [0, 0, 0]
    for _ in range(n):
        G = int(rng.choice([2, 4, 6, 10, 14, 20]))
        bad = random_wide_set(G)
        unit = G                                          # 15 degrees = G index steps
        wide = lambda k: not bad[k % len(bad)]
        if wide(0):
            count[0] += 1
            continue
        a = -unit                                         # largest a with [30, a+45] wide
        while a < unit and wide(a + 1 + 3*unit):
            a += 1
        b = unit                                          # smallest b with [b-45, -30] wide
        while b > -unit and wide(b - 1 - 3*unit):
            b -= 1
        if a >= b:
            a = b = next(s for s in range(b, a + 1) if wide(s + unit) and wide(s - unit))
            count[1] += 1
        else:
            count[2] += 1
            assert wide(a + 5*unit) and wide(b - 5*unit)
        assert -unit < a <= b < unit
        assert wide(a + 3*unit) and wide(a + unit) and wide(b - unit) and wide(b - 3*unit)
    return True, f'0 wide: {count[0]}, a = b: {count[1]}, a < b: {count[2]}'


# ------------------------------------------------------------------- Lemma 6
def rotate(v, t):
    c, s = np.cos(t*DEG), np.sin(t*DEG)
    return np.array([c*v[0] - s*v[1], s*v[0] + c*v[1]])


def polygon(a, b):
    """upper polygonal line C of Lemma 6 with the claimed directions and lengths of its edges"""
    if a == b:
        C = [p(a + 60), p(a + 30), p(a), p(a - 30), p(a - 60)]
        return np.array(C), np.array([a + 45, a + 15, a - 15, a - 45]), np.full(4, 2*S15), p(a)
    # intersection of the chords p(a+30)p(a) and p(b)p(b-30)
    P0, P1, Q0, Q1 = p(a + 30), p(a), p(b), p(b - 30)
    s, t = np.linalg.solve(np.array([P1 - P0, Q0 - Q1]).T, Q0 - P0)
    assert -EPS < s < 1 + EPS and -EPS < t < 1 + EPS       # the chords do cross
    P = P0 + s*(P1 - P0)
    q = np.hypot(*(P - P1))
    C = [rotate(P, 60), p(a + 60), p(a + 30), P, p(b - 30), p(b - 60), rotate(P, -60)]
    return (np.array(C), np.array([a + 75, a + 45, a + 15, b - 15, b - 45, b - 75]),
            np.array([q, 2*S15, 2*S15 - q, 2*S15 - q, 2*S15, q]), P)


def check_lemma6(n=30000):
    low, err = 1., 0.
    for _ in range(n):
        a, b = np.sort(rng.uniform(-15, 15, 2))
        if rng.random() < .1:
            b = a
        if b - a > 29.99:                                  # chords almost on one line: badly conditioned
            continue
        C, t, L, P = polygon(a, b)
        e = np.diff(C, axis=0)
        err = max(err, abs(L.sum() - 8*S15), np.abs(e - L[:, None]*np.array([u(x) for x in t])).max(),
                  np.abs(C[0] + C[-1] - P).max())
        Z = np.vstack([C, (C[0] + C[-1] - C)[1:-1]])
        E = np.roll(Z, -1, axis=0) - Z
        F = np.roll(E, -1, axis=0)
        assert (E[:, 0]*F[:, 1] - E[:, 1]*F[:, 0] < 1e-12).all()            # convex
        assert np.hypot(*Z.T).max() < 1 + 1e-12
        low = min(low, Z[:, 1].min())
    return low > -1e-12 and err < 1e-9, f'{n} cases, lowest point {low:.1e}, largest error {err:.1e}'


# ------------------------------------------------------------------ Theorem 1
def both(Q, t):
    """max(w(t), w(t+30)) for an array t of directions"""
    w = [np.ptp(Q @ np.array([np.cos(x*DEG), np.sin(x*DEG)]), axis=0) for x in (t, t + 30)]
    return np.maximum(*w)


def escape_length(Q, precise=False):
    """length of Q after scaling it to the smallest escape path of the same shape

    A grid of directions gives a value that is slightly too small; with
    precise=True the grid is refined around the smallest values."""
    step = 1.
    t = np.arange(0, 180, step)
    v = both(Q, t)
    if precise:
        while step > 1e-7:
            c = t[np.argsort(v)[:20]]
            step /= 10
            t = np.unique((c[:, None] + step*np.arange(-12, 13)).ravel())
            v = both(Q, t)
    return length(Q) / (2*v.min()) if v.min() > 1e-9 else np.inf


def check_theorem(starts=24, steps=3500):
    """random local search for an escape path shorter than 4 sin 15"""
    best = np.inf
    for i in range(starts):
        Q = np.cumsum(rng.normal(size=(3 + i % 5, 2)), axis=0)
        f, h = escape_length(Q), .5
        for _ in range(steps):
            N = Q + rng.normal(size=Q.shape) * h * length(Q) * .3
            v = escape_length(N)
            if v < f:
                Q, f, h = N, v, min(h*1.5, .5)
            else:
                h = max(h*.97, 1e-6)
        best = min(best, escape_length(Q, precise=True))
    return best > TARGET - 1e-9, f'shortest path found {best:.9f}, claimed minimum {TARGET:.9f}'


if __name__ == '__main__':
    print(f'seed {SEED}')
    good = True
    for name, f in (('identities', check_identities), ('Lemma 2', check_lemma2), ('Proposition 3', check_prop3),
                    ('Lemma 4', check_lemma4), ('Section 5.2', check_case1), ('Lemma 5', check_lemma5),
                    ('Lemma 6', check_lemma6), ('Theorem 1 (search)', check_theorem)):
        ok, text = f()
        good &= bool(ok)
        print(f'{"ok  " if ok else "FAIL"} {name}: {text}')
    sys.exit(0 if good else 1)
