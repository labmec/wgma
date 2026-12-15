"""
Analytical reference values used in the wgma regression tests.

- rectangular waveguide (PEC walls, hollow): TE/TM modes
- step-index fiber: HE11 mode from the exact (vectorial) eigenvalue equation
- dielectric slab between air and substrate: Airy formulas (normal incidence)

Usage: python reference_values.py
"""
import numpy as np
from scipy.special import jv, kv, jvp, kvp
from scipy.optimize import brentq

np.set_printoptions(precision=17)


def rect_wg_neff(a, b, wl, nmodes):
    """effective indices of a hollow PEC rectangular waveguide, sorted (desc).
    TE_mn: m,n >= 0 (not both zero); TM_mn: m,n >= 1"""
    vals = []
    for m in range(0, 10):
        for n in range(0, 10):
            if m == 0 and n == 0:
                continue
            neff2 = 1 - (m*wl/(2*a))**2 - (n*wl/(2*b))**2
            if neff2 <= 0:
                continue
            vals.append((np.sqrt(neff2), "TE{}{}".format(m, n)))
            if m >= 1 and n >= 1:
                vals.append((np.sqrt(neff2), "TM{}{}".format(m, n)))
    vals.sort(key=lambda v: -v[0])
    return vals[:nmodes]


def fiber_hybrid_eq(neff, nu, a, n1, n2, wl):
    """exact eigenvalue equation for hybrid modes of a step-index fiber
    (Snyder & Love, eq. 12-3). roots are HE and EH modes of order nu"""
    k0 = 2*np.pi/wl
    u = a*k0*np.sqrt(n1**2 - neff**2)
    w = a*k0*np.sqrt(neff**2 - n2**2)
    fj = jvp(nu, u)/(u*jv(nu, u))
    fk = kvp(nu, w)/(w*kv(nu, w))
    d = (n2/n1)**2
    lhs = (fj + fk)*(fj + d*fk)
    rhs = nu**2*(1/u**2 + 1/w**2)*(1/u**2 + d/w**2)
    return lhs - rhs


def fiber_he11(a, n1, n2, wl):
    """HE11 is the root of the nu=1 equation with the largest neff"""
    eps = 1e-12
    grid = np.linspace(n1 - eps, n2 + eps, 200001)
    f = np.array([fiber_hybrid_eq(x, 1, a, n1, n2, wl) for x in grid])
    for i in range(len(grid)-1):
        if np.isfinite(f[i]) and np.isfinite(f[i+1]) and f[i]*f[i+1] < 0:
            r = brentq(fiber_hybrid_eq, grid[i+1], grid[i],
                       args=(1, a, n1, n2, wl), xtol=1e-16)
            # discard poles (zeros of J_1(u)), where the function jumps
            if abs(fiber_hybrid_eq(r, 1, a, n1, n2, wl)) < 1e-8:
                return r
    raise RuntimeError("HE11 not found")


def slab_reflectance(n1, n2, n3, d, wl):
    """normal incidence from medium n1 on a slab (n2, thickness d)
    over a substrate n3. returns R (= 1 - T for lossless media)"""
    r12 = (n1 - n2)/(n1 + n2)
    r23 = (n2 - n3)/(n2 + n3)
    beta = 2*np.pi/wl*n2*d
    e = np.exp(2j*beta)
    r = (r12 + r23*e)/(1 + r12*r23*e)
    return abs(r)**2


if __name__ == "__main__":
    print("rectangular waveguide a=2, b=1.3, wl=1:")
    for neff, name in rect_wg_neff(2.0, 1.3, 1.0, 7):
        print("  {:6s} {!r}".format(name, float(neff)))
    print("step-index fiber (a=8, n1=1.4457, n2=1.4378, wl=1.55):")
    print("  HE11 {!r}".format(fiber_he11(8, 1.4457, 1.4378, 1.55)))
    print("slab (air / n=2, d=0.2 / substrate n=1.5):")
    for wl in [1.0, 1.1]:
        print("  wl {} R {!r}".format(wl, float(slab_reflectance(1.0, 2.0, 1.5, 0.2, wl))))
