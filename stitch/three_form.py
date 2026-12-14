"""Independent check via the 3-form of periodized propagation on a momentum mesh.

Requires NumPy. Uses matrix-valued time evolution, including the identity term,
and obtains the return from the numerical eigenphases. No texture-degree or
winding shortcut is used to calculate the integral.
"""
import numpy as np
from threshold import witness

PI = np.pi
I2 = np.eye(2, dtype=complex)


def texture(n):
    x = (np.arange(n) + .27) * (2 * PI / n) - PI
    y = (np.arange(n) + .71) * (2 * PI / n) - PI
    x, y = np.meshgrid(x, y, indexing="ij")
    r = np.hypot(x, y)
    polar = np.maximum(PI - r, 0)
    z = np.cos(polar)
    u = np.sin(polar) * (x - 1j*y) / r
    return np.stack((z, u, u.conj(), -z), axis=-1).reshape(n,n,2,2)


def unitary(vals, vecs, t):
    return (vecs * np.exp(-1j*vals*t)[...,None,:]) @ adj(vecs)


def adj(v):
    return v.swapaxes(-1,-2).conj()


def form(params, n, reverse=False):
    data = witness(*params)
    h = texture(n)
    if reverse:
        h = h[::-1]
    result = []
    endpoints = []
    a, b = np.polynomial.legendre.leggauss(12)
    step = (2*PI)/n
    for side in range(2):
        spin = np.diag([1.,-1.]) if side and data["case"]=="cap" else h
        current = np.broadcast_to(I2, h.shape)
        start = 0.
        dynamics = []
        for j, seg in enumerate(data["segments"]):
            tau = float(seg[0])
            if tau<1e-14:
                continue
            p, v = seg[1+2*side:3+2*side]
            ham = (p*I2+v*spin)/tau
            values, vectors = np.linalg.eigh(ham)
            dynamics.append((start,tau,current,ham,values,vectors))
            current = unitary(values,vectors,tau) @ current
            start += tau
            if len(endpoints)<=side:
                endpoints.append([])
            endpoints[side].append(current)
        # Diagonalize a generic Hermitian combination with the same eigenbasis.
        # Degenerate Floquet multipliers give a scalar logarithm.
        mix = (.5+.176j)*current+(.5-.176j)*adj(current)
        _, basis = np.linalg.eigh(mix)
        phases = -np.angle(np.diagonal(adj(basis) @ current @ basis, axis1=-2,axis2=-1))
        if np.max(np.abs(unitary(phases,basis,1)-current))>1.e-9:
            raise ValueError("unresolved Floquet basis")
        k = (basis*phases[...,None,:]) @ adj(basis)
        val = 0.
        for start,tau,initial,ham,values,vectors in dynamics:
            for xi,wi in zip(a,b):
                t = (1+xi)*tau/2
                u = unitary(values,vectors,t) @ initial
                v = u @ unitary(phases,basis,-start-t)
                def deriv(axis):
                    def shift(offset):
                        return np.roll(v, -offset, axis=axis)
                    diff = (shift(-2)-8*shift(-1)+8*shift(1)-shift(2))/(12*step)
                    term = adj(v) @ diff
                    return (term-adj(term))/2
                ax,ay = deriv(0),deriv(1)
                at = -1j*(adj(v) @ ham @ v - k)
                val += (wi*tau/4)*np.einsum("...ij,...ji->...",at,ax@ay-ay@ax).real.mean()
        result.append(float(val))
    noise = max(float(np.linalg.svd(a-b,compute_uv=False).max())*.5
                for a,b in zip(*endpoints))
    if noise > data["eps"]+1.e-10:
        raise ValueError("shared record fails")
    return np.array(result)


if __name__ == "__main__":
    for params in [(14.,1.4,1.2,.25),(15.,1.2,1.2,.7),(6.,1.,.4,.15),
                   (2*PI,PI,PI,.5),(6.,1.8,1.4,.29)]:
        a, b = [form(params,n) for n in (32,72)]
        print(params,"W32",a,"W72",b)
        if max(abs(b-[1.,0.]))>.002 or max(abs(a-[1.,0.]))>.01:
            raise ValueError("unexpected winding")
    back = form((14.,1.4,1.2,.25),64,True)
    if max(abs(back-[-1.,0.]))>.002:
        raise ValueError("failed sign control")
    print("reflection",back,"PASS")
