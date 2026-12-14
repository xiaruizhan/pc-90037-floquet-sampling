"""Construct optimal dense-momentum adversaries in period and hbar units of one.
Phase areas are in radians. A segment (dt,p,r,q,s) means h1=(p I+r n.sigma)/dt
and h2=(q I+s n.sigma)/dt. A blank inside a segment is declared by its index.
No dependence on a particular momentum grid. See theorem.md for the proof.
"""
from math import pi, inf, sin


def boundary(w, ell, gap, step):
    if not (w >= 0 and ell >= 0 and 0 < gap <= pi and step > 0):
        raise ValueError("Invalid physical bounds")
    if w < pi + gap or ell < gap:
        return inf
    d = min(1., step)
    return min(2*gap, max(0., pi-w*d, pi/2-ell*d, pi-2*ell))


def witness(w, ell, gap, step):
    b = boundary(w, ell, gap, step)
    if b == inf:
        raise ValueError("No nonzero winding is available")
    if b == 2*gap:
        # Flat textures at opposite winding. h1 uses n(k), h2 the fixed north pole.
        return dict(case="cap", beta=b, eps=sin(b/2), hidden=None,
                    segments=[(1., pi, gap, pi, gap)])
    l = min(ell, w)
    s = min(l, pi/2)
    z = pi - 2*s
    c = max(s, gap)
    u, v = c-s, gap+z/2-(c-s)
    d = max((pi-b)/w, (pi/2-b)/l)
    r = max(pi/2-b, c*d)
    p = pi-b-r
    q = max(0., gap+b-w*(1-d))
    lam = .5 if b == 0 else b/(2*b-z)
    # Outside the blank the two fields use the same constant rates.
    v0, p0, r0 = v-q, b-pi/2+r, s-r
    exterior = (1-d, v0+p0, u+r0, v0-p0, u-r0)
    segments = [tuple(lam*x for x in exterior),
                (d, q+p, r, q-p, -r),
                tuple((1-lam)*x for x in exterior)]
    return dict(case="time", beta=b, eps=sin(b/2), hidden=1, segments=segments)
