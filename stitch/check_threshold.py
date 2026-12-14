"""Independent phase replay of the analytic witness family. Use python3 -B."""
from collections import Counter
from itertools import product
from math import ceil, inf, pi, remainder, sin
from random import Random

from threshold import boundary, witness


def verify(w, ell, gap, step, result):
    tol = 1.e-10
    record = [0., 0., 0., 0.]
    clock = 0.
    err = 0.
    for i, (dt, p, a, q, b) in enumerate(result["segments"]):
        assert dt >= -tol
        assert max(abs(p)+abs(a), abs(q)+abs(b)) <= dt*w+tol
        assert max(abs(a), abs(b)) <= dt*ell+tol
        clock += dt
        if result["hidden"] == i:
            assert dt <= step+tol
        # The sampled exterior is diagonal in the texture basis.
        # For the cap case, also test the antipodal texture.
        for j, v in enumerate([p+a, p-a, q+b, q-b]):
            record[j] += v
        for j in (0,1):
            for m in ((2,3) if result["case"] == "cap" else (2+j,)):
                err = max(err, abs(sin((record[j]-record[m])/2)))
    assert abs(clock-1.) < tol
    assert abs(err-result["eps"]) < tol
    assert all(abs(remainder(t, 2*pi)) <= pi-gap+tol for t in record)
    w0,w1,w2,w3 = [round(x/(2*pi)) for x in record]
    assert (w0-w1,w2-w3 if result["case"]!="cap" else 0) == (1,0)


def cases():
    from fractions import Fraction as F
    for g, w0, l0, d in product(range(1,13), (0,1,6,12,120), (0,1,3,6,12,36), range(1,21)):
        gap = g*pi/12
        yield pi+gap+w0*pi/12, gap+l0*pi/12, gap, float(F(d,16))
    rng = Random(727)
    for _ in range(50000):
        gap = pi*rng.uniform(0.0001,1.)
        w = (pi+gap)*10**rng.uniform(0,1.2)
        ell = gap*10**rng.uniform(0,2.)
        for step in (10**rng.uniform(-3,0.2), pi/w, pi/(2*ell)):
            yield w,ell,gap,step


if __name__ == "__main__":
    counts = Counter()
    for params in cases():
        w,l,g,d = params
        sol = witness(*params)
        b = sol["beta"]
        assert b != inf
        try:
            verify(*params,sol)
        except AssertionError:
            print("failed:",params,sol)
            raise
        counts[sol["case"], "zero" if b==0 else "positive"] += 1
    print("All",sum(counts.values()),"witnesses passed",dict(counts))
    assert boundary(5, 0.49, .5, .2)==inf
    assert boundary(3., 1., .5, .6)==inf
    for g,w,l,d in [(1.2,14.,1.4,.25),(1.2,15.,1.2,.7),(pi,2*pi,pi,.5)]:
        print((g,w,l,d),witness(w,l,g,d))
