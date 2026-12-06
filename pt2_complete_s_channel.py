"""Complete 2s -> s single-excitation channel (bound + continuum) via
finite-difference diagonalisation of the hydrogenic radial s-wave Hamiltonian
in a large box. The discretised spectrum is complete, so the sum over all
pseudo-states (except 1s, 2s) gives bound+continuum contributions."""
import sys, numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import cumulative_trapezoid as ctz, trapezoid as tz
H=27.211386; Z=3.0
L=float(sys.argv[1]) if len(sys.argv)>1 else 150.; h=float(sys.argv[2]) if len(sys.argv)>2 else 0.004
Ecut=float(sys.argv[3]) if len(sys.argv)>3 else 300.
r=np.arange(1,int(L/h))*h
d=1/h**2 - Z/r; e=-0.5/h**2*np.ones(len(r)-1)
w,v=eigh_tridiagonal(d,e,select='v',select_range=(-10,Ecut))
v/=np.sqrt(h)                       # normalise  sum u^2 h = 1
u1,u2=v[:,0],v[:,1]
def Y(f):                           # f = u_a u_b ; monopole potential
    return ctz(f,r,initial=0)/r + (tz(f/r,r)-ctz(f/r,r,initial=0))
U11,U12=Y(u1*u1),Y(u1*u2)
E0=2*w[0]+w[1]
J=(v[:,2:]*(u2*U11)[:,None]).sum(0)*h
K=(v[:,2:]*(u1*U12)[:,None]).sum(0)*h
dE=w[1]-w[2:]
e2=(2*J-K)**2/dE
b=w[2:]<0
print(f"L={L} h={h} Ecut={Ecut}: E1s={w[0]:.5f} E2s={w[1]:.5f} (exact -4.5,-1.125), states={len(w)}")
print(f"bound part (E<0, {b.sum()} states) = {e2[b].sum()*H:.4f} eV")
print(f"continuum part (E>0)          = {e2[~b].sum()*H:.4f} eV")
print(f"complete 2s->s channel         = {e2.sum()*H:.4f} eV")
