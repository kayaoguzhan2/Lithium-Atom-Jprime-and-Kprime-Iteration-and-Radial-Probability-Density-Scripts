"""Partial second-order correction from 2s -> ns single excitations of the
valence electron (hydrogenic H0, Z=3, Li 1s^2 2s). Convergence study.
Atomic units internally; output in eV."""
import numpy as np
from scipy.special import eval_genlaguerre, gammaln
from scipy.integrate import cumulative_trapezoid as ctz, trapezoid as tz

H = 27.211386       # eV / Hartree
Z = 3.0
NMAX = 100
r = np.linspace(1e-8, 60.0, 600001)

def R(n, l=0, z=Z):
    rho = 2*z*r/n
    lnN = 1.5*np.log(2*z/n) + 0.5*(gammaln(n-l) - np.log(2*n) - gammaln(n+l+1))
    return np.exp(lnN - rho/2) * rho**l * eval_genlaguerre(n-l-1, 2*l+1, rho)

def Y0(f):
    """monopole potential int f(r2) r2^2 / r_> dr2"""
    inner = ctz(f*r**2, r, initial=0)/r
    outer = tz(f*r, r) - ctz(f*r, r, initial=0)
    return inner + outer

R1, R2 = R(1), R(2)
U11, U12 = Y0(R1*R1), Y0(R1*R2)
rows = []
for n in range(3, NMAX+1):
    Rn = R(n)
    J = tz(r**2*Rn*R2*U11, r)
    K = tz(r**2*Rn*R1*U12, r)
    dE = -Z**2/2*(1/4 - 1/n**2)
    rows.append((n, J*H, K*H, dE*H, (2*J-K)**2/dE*H))
rows = np.array(rows)
cum = np.cumsum(rows[:, 4])
# tail n>NMAX: e2(n) ~ C n^-3  -> sum_{n>N} ~ C/(2 N^2)
C = rows[-1, 4]*NMAX**3
tail = C/(2*NMAX**2)
np.savetxt("pt2_convergence.dat", np.column_stack([rows, cum]),
           header="n J'(eV) K'(eV) dE(eV) e2(eV) cumulative(eV)", fmt="%4d %.6f %.6f %.6f %.6e %.6f")
for n in [3,4,5,6,8,10,15,20,30,40,60,80,100]:
    i = n-3; print(f"n={n:3d}  e2={rows[i,4]: .5f}  cum={cum[i]: .4f}  n^3*e2={rows[i,4]*n**3: .3f}")
print(f"sum n=3..{NMAX} = {cum[-1]:.4f} eV; tail estimate = {tail:.4f} eV; total discrete = {cum[-1]+tail:.4f} eV")
print(f"E0+E1+E2(partial) = {-275.51+83.50+cum[-1]+tail:.2f} eV")
