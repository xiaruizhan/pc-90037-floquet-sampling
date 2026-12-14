"""Reproducible consistency checks for proof.md. Python 3 and NumPy.

Run python3 -B check.py. Numerical checks do not prove the inequalities.
"""
from math import acos, asin, ceil, cos, pi, sin, sqrt
from dataclasses import dataclass

import numpy as np


def lower_test(gamma, d, a, eps):
    """Theorem 1 in dimensionless units. Caller supplies a nonnegative a,d,eps."""
    if d >= pi or a >= pi / 2 or eps * eps + sin(a)**2 >= cos(d / 2)**2:
        return False
    s = sin(gamma)
    return gamma >= pi / 2 or (a < pi * s / 2 and eps < s * cos(a / s))


def old_projection(gamma, d, a, eps):
    """#924 finite-projection test, excluding separate triviality conditions."""
    bound = 0 if gamma == pi else min(
        pi - gamma, sqrt(2) * (pi - gamma) * eps / sin(gamma)
    )
    return a / gamma + 2 * asin(eps) + d + bound < pi / 2


def vertex_test(gamma, B, step, a, eps):
    """Proposition 6. The time step is in units of one period."""
    D = min(1., step)
    if not 0 <= eps < 1:
        return False
    c = sqrt(1 - eps*eps)
    corner = min(1., .5 + (pi - gamma)/a) if a > 0 else 1.

    def alpha(t):
        return min(a*t, a*(1-t) + 2*(pi-gamma))

    if max(B*D/2, alpha(corner)) >= pi/2 - asin(eps):
        return False
    if gamma < pi/2:
        s = sin(gamma)
        if a >= pi*s/2 or eps >= s*cos(a/s):
            return False

    def theta(x):
        return asin(min(1., sin(x)/c))

    cuts = (0., corner, 1.)
    vertices = {(u, v) for u in cuts for v in cuts if 0 <= v-u <= D}
    vertices.update((u, u+D) for u in cuts if u+D <= 1.)
    vertices.update((v-D, v) for v in cuts if v-D >= 0.)
    return all(theta(alpha(u)) + theta(alpha(v))
               + 2*theta(B*(v-u)/2) < pi for u, v in vertices)


@dataclass(frozen=True)
class Witness:
    # T = 1 throughout this numerical example.
    gamma: float = 0.8
    B: float = 4.5
    A: float = 2.
    step: float = 0.25
    f0: float = 0.1

    @property
    def S(self):
        return sin(self.gamma)

    @property
    def C(self):
        return cos(self.gamma)

    @property
    def N(self):
        return ceil(1 / self.step)

    @property
    def M(self):
        angle = acos(self.C**2 + self.S**2 * cos(self.f0))
        ratio = (self.C*sin(self.f0/2))**2 / (1 - (self.S*sin(self.f0/2))**2)
        return self.S * sqrt(1 + ((angle/sin(angle))**2-1)*ratio)

    @property
    def r0(self):
        return self.M * self.f0 / self.A

    @property
    def seams(self):
        start = 2 * self.r0
        stop = start + 20 * self.gamma * self.S * self.f0 / self.A
        equator = stop + self.gamma * (pi / 2 - self.f0) / self.A
        outer = equator + self.gamma * pi / (2 * self.A)
        return self.r0, start, stop, equator, outer

    def bounds(self):
        a = self.A * self.r0
        return (self.S * cos(a / self.S), self.S * cos(self.f0),
                self.S * cos(a / self.gamma))

    def hypotheses(self):
        return (0 < self.gamma < pi / 2 and 0 < self.f0 <= 0.5
                and self.seams[-1] <= pi and self.B >= pi + self.gamma
                and self.A > self.gamma
                and sin(self.gamma * (1 - 1 / self.N)) + self.gamma * self.f0
                <= self.S * cos(self.f0))

    def profile(self, r, sign):
        r0, start, stop, eq, outer = self.seams
        f = np.interp(r, self.seams, [self.f0, self.f0, self.f0, pi / 2, 0.])
        f = np.where(r < r0, self.A * r / self.M, f)
        eta = self.gamma * np.clip((stop - r) / (stop - start), 0., 1.)
        polar = np.where((r < eq) & (sign == -1), pi - f, f)
        return polar, sign * eta

    def axis(self, r, theta, sign):
        polar, eta = self.profile(r, sign)
        return np.stack((np.sin(polar)*np.cos(theta),
                         np.sin(polar)*np.sin(theta), np.cos(polar)), axis=-1)

    def generator(self, r, theta, sign, t):
        polar, eta = self.profile(r, sign)
        alpha = np.arccos(np.clip(self.C*np.cos(eta)
                                  + self.S*np.cos(polar)*np.sin(eta), -1., 1.))
        fac = 1 / np.sinc(alpha / pi)
        horizontal = self.S*np.sin(polar)*fac
        vertical = eta + fac*(self.S*np.cos(polar)*np.cos(eta)
                              - self.C*np.sin(eta))
        az = theta + (2*t - 1)*eta
        spin_y = horizontal*np.sin(az)
        rotation = 2*pi*t
        return np.stack((pi + horizontal*np.cos(az),
                         cos(rotation)*spin_y - sin(rotation)*vertical,
                         sin(rotation)*spin_y + cos(rotation)*vertical), axis=-1)

    def exact(self, r, theta, sign, t):
        # Obtain the logarithm through complex matrix operations, separately
        # from the real-vector generator implementation above.
        polar, eta = self.profile(r, sign)
        terminal = self.C*eye - 1j*self.S*matrix(self.axis(r, theta, sign))
        residual = z_exp(-eta) @ terminal
        angle = np.arccos(np.clip(residual[..., 0, 0].real, -1., 1.))
        imag = residual - arr(np.cos(angle))*eye
        ratio = t*np.sinc(t*angle/pi) / np.sinc(angle/pi)
        common = cos(pi*t)*eye - 1j*sin(pi*t)*pauli[0]
        return common @ z_exp(t*eta) @ (
            arr(np.cos(t*angle))*eye + arr(ratio)*imag
        )


eye = np.eye(2, dtype=complex)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def arr(x):
    return np.asarray(x)[..., None, None]


def matrix(x):
    return np.einsum("...j,jkl->...kl", x, pauli)


def z_exp(angle):
    return arr(np.cos(angle))*eye - 1j*arr(np.sin(angle))*pauli[2]


def op(x):
    return np.linalg.norm(x, axis=(-2, -1), ord=2)


def comparisons(w):
    lo, hi, static = w.bounds()
    a, d = w.A*w.r0, w.B*w.step
    eps = 0.7137
    assert w.hypotheses() and lower_test(w.gamma, d, a, eps)
    assert eps < lo < hi < static
    assert not old_projection(w.gamma, d, a, eps)
    # #925 Theorem 2 requires E_T < 2 gamma independently of its LP.
    assert min(2*asin(eps) + 2*a, 2*(pi - w.gamma)) >= 2*w.gamma
    # #925 Family 2 requires min(B,A/ell)*(1-gamma/B) >= pi, ell >= 1.
    assert w.A*(1 - w.gamma/w.B) < pi
    # Family 3 requires gamma > pi/2. Family 1 has threshold 'static'.
    print(f"net radius {w.r0:.15f}    support {w.seams[-1]:.12f}")
    print(f"noise bracket [{lo:.12f}, {hi:.12f}]    static {static:.12f}")
    assert not lower_test(w.gamma, d, a, hi)
    assert not lower_test(pi, pi, 0., 0.)
    assert not lower_test(pi, 0., pi*.5, 0.)
    assert not Witness(A=1.).hypotheses()
    assert Witness(B=pi + w.gamma).hypotheses()
    assert not Witness(B=3.9).hypotheses()
    assert not Witness(step=0.01).hypotheses()

    # A second point with gamma=pi. At t=1/2, u=v=D/2 in #925's LP,
    # b1=b2=B, b3=b6=beta+a+(B-a)D and b4=b5=beta+a+BD.
    a, d, eps, B = 0.3, 1.5, 0.65, 7.
    assert lower_test(pi, d, a, eps) and not old_projection(pi, d, a, eps)
    lp_witness = min(B, 2*asin(eps) + a + (B-a)*d/B)
    assert lp_witness > pi
    print(f"temporal witness LP lower bound {lp_witness:.12f}")
    assert vertex_test(pi, B, d/B, a, eps)
    assert vertex_test(pi, B, d/B, 0.6, eps)
    assert not lower_test(pi, d, 0.6, eps)
    for radius in (0., .1, 1., 2., 3., 3.2):
        for width in (.01, .1, .2, .4, .55, 1.):
            assert vertex_test(pi, B, width, radius, 0.) == (
                radius + max(0., B-radius)*width < pi
            )
    for f in [0.1, 0.05, 0.025, 0.0125]:
        ex = Witness(f0=f)
        lo, hi, static = ex.bounds()
        a = ex.A * ex.r0
        assert ex.hypotheses() and lo < hi < static
        print(f"f={f:.4f}    (upper-lower)/a^6={(hi-lo)/a**6:.8f}")


def check_records(w):
    n = ceil(2 * sqrt(2) * pi / w.r0)
    grid = (np.arange(n) + n//2) % n - n//2
    x, y = np.meshgrid(grid*2*pi/n, grid*2*pi/n)
    r = np.r_[np.maximum(w.r0, np.hypot(x, y).ravel()), np.full(6, w.r0)]
    theta = np.r_[np.arctan2(y, x).ravel(), np.arange(6)*pi/3]
    assert sqrt(2)*pi/n <= w.r0 / 2 and r.min() >= w.r0
    assert 1/w.N <= w.step
    worst = []
    for t in np.linspace(0, 1, w.N+1):
        first, second = [w.exact(r, theta, sign, t) for sign in [1, -1]]
        midpoint = (first+second)/2
        worst.append(max(op(u-midpoint).max() for u in (first, second)))
    assert abs(max(worst) - w.bounds()[1]) < 1e-12
    for u in [first, second]:
        gap = pi - np.abs(np.angle(np.linalg.eigvals(u)))
        assert np.max(abs(gap - w.gamma)) < 1e-12
    print(f"net {n} x {n} plus 6, worst error {max(worst):.12f}")


def check_rk4(w):
    r = np.r_[0., w.seams, np.linspace(0, w.seams[-1], 97)]
    theta = np.linspace(0, 2*pi, r.size)
    steps = 400
    dt = 1/steps
    worst = 0.
    for sign in [1, -1]:
        def rhs(time, u):
            return -1j*matrix(w.generator(r, theta, sign, time)) @ u

        u = np.broadcast_to(eye, (r.size, 2, 2))
        for j in range(steps):
            t = j*dt
            k1 = rhs(t, u)
            k2 = rhs(t+dt/2, u+k1*dt/2)
            k3 = rhs(t+dt/2, u+k2*dt/2)
            k4 = rhs(t+dt, u+k3*dt)
            u = u + (dt/6)*(k1+2*k2+2*k3+k4)
            if (j+1) % (steps//w.N) == 0:
                err = op(u - w.exact(r, theta, sign, (j+1)*dt)).max()
                worst = max(worst, err)
        v1, v2 = [w.generator(w.r0, 0., sign, t) for t in [0., .5]]
        assert np.linalg.norm(np.cross(v1, v2)) > 1e-3
    assert worst < 2e-9
    print(f"maximum RK4 error {worst:.3e}")


def check_lipschitz(w):
    # Largest singular value of the polar-coordinate differential.
    r = np.r_[np.linspace(1e-4, w.r0, 300, endpoint=False),
              np.linspace(w.r0, w.seams[-1], 2400)]
    theta = np.linspace(0, 2*pi, r.size)
    h = 1e-6
    # Include the equatorial momentum whose axis aligns with the common pulse.
    lip = 0.
    speed = np.linalg.norm(w.generator(w.seams[-2], 0., 1, 0.))
    for sign in [-1, 1]:
        for t in np.linspace(0., 1., 19):
            v = w.generator(r, theta, sign, t)
            speed = max(speed, np.linalg.norm(v, axis=-1).max())
            vr = (w.generator(r+h, theta, sign, t)
                  - w.generator(r-h, theta, sign, t))/(2*h)
            va = (w.generator(r, theta+h, sign, t)
                  - w.generator(r, theta-h, sign, t))/(2*h*r[:, None])
            lip = max(lip, op(np.stack([vr, va], axis=-1)).max())
    assert abs(speed - pi - w.gamma) < 1e-7 and lip <= w.A + 1e-7
    print(f"sampled dimensionless speed {speed:.10f}, Lipschitz norm {lip:.10f}")


def check_patch():
    """Local metric and regular point in the spatial equality argument."""
    theta, r = np.meshgrid(np.linspace(0, pi / 2, 401),
                           np.linspace(3.00001, pi + .025, 300))
    t = r - 3.
    h = t / (2*(1+20*t))
    hp = .5/(1+20*t)**2
    c = np.maximum(0., -np.cos(4*theta))
    b = c*c
    bp = 8*c*np.sin(4*theta)
    polar = np.maximum(0., pi-r+b*h)
    pr = -1 + b*hp
    pa = bp*h
    metric = pr**2 + pa**2/(r*r-np.sin(polar)**2)
    assert np.max(metric) <= 1.+1e-14
    assert pi+.025 < pi/cos(pi/8)
    r0 = 3.01
    dx = 1 - .5/(1+20*.01)**2
    dy = sin(pi - r0 + .01/(2*(1+20*.01)))/r0
    assert 0 < dy < dx < 1.
    print(f"spatial threshold patch singular values {dx:.10f}, {dy:.10f}")


def check_degree(w):
    def area(a, b, c):
        dot = lambda x, y: (x*y).sum(axis=-1)
        return 2*np.arctan2(dot(a, np.cross(b, c)),
                            1 + dot(a, b) + dot(b, c) + dot(c, a))
    grid = np.linspace(-pi, pi, 300, endpoint=False)
    x, y = np.meshgrid(grid, grid, indexing="ij")
    r, theta = np.hypot(x, y), np.arctan2(y, x)
    deg = []
    for sign, target in [(1, 0), (-1, -1)]:
        a = w.axis(r, theta, sign)
        b = np.roll(a, -1, axis=0)
        c = np.roll(b, -1, axis=1)
        d = np.roll(a, -1, axis=1)
        val = (area(a, b, c) + area(a, c, d)).sum()/(4*pi)
        assert abs(val - target) < 1e-11
        deg.append(f"{val:.12f}")
    print("oriented polar degrees", *deg)


if __name__ == "__main__":
    example = Witness()
    comparisons(example)
    check_records(example)
    check_rk4(example)
    check_lipschitz(example)
    check_degree(example)
    check_patch()
