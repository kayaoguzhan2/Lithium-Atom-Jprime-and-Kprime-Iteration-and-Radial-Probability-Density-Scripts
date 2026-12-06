"""First-order perturbed 2s orbital, phi = 2s + sum_k c_k k,  c_k = (2J'_k - K'_k)/(E_2s - E_k),
(a) n = 3-6 only (as in the original figure), (b) complete s channel (bound + continuum, box pseudo-states).
Also produces the revised radial-density figure."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import cumulative_trapezoid as ctz, trapezoid as tz
Z=3.0; L=120.; h=0.004
r=np.arange(1,int(L/h))*h
w,v=eigh_tridiagonal(1/h**2-Z/r,-0.5/h**2*np.ones(len(r)-1),select='v',select_range=(-10,300.))
v/=np.sqrt(h); v*=np.sign(v[5])            # u ~ +r near origin
u1,u2=v[:,0],v[:,1]
Y=lambda f: ctz(f,r,initial=0)/r+(tz(f/r,r)-ctz(f/r,r,initial=0))
U11,U12=Y(u1*u1),Y(u1*u2)
J=(v[:,2:]*(u2*U11)[:,None]).sum(0)*h; K=(v[:,2:]*(u1*U12)[:,None]).sum(0)*h
c=(2*J-K)/(w[1]-w[2:])
print("E2 complete channel = %.3f eV"%(((2*J-K)*c).sum()*27.211386))
phi_full=u2+v[:,2:]@c
# (a) analytic hydrogenic 3s-6s with the original coefficients
from scipy.special import eval_genlaguerre
Rn=lambda n,z: (1/(np.sqrt(2)*n))*(2*z/n)**1.5*eval_genlaguerre(n-1,1,2*z*r/n)*np.exp(-z*r/n)
cc=[(2*4.125-0.916)/-17.007,(2*2.344-0.582)/-22.960,(2*1.590-0.413)/-25.715,(2*1.176-0.312)/-27.211]
phi_36=r*(Rn(2,Z)+sum(ci*Rn(n,Z) for ci,n in zip(cc,[3,4,5,6])))
def norm(u): return u/np.sqrt(tz(u*u,r))
phi_full,phi_36=norm(phi_full),norm(phi_36)
var2=norm(r*Rn(2,1.8683)); var1=norm(r*Rn(1,2.6797)); bare2=norm(r*Rn(2,Z)); bare1=norm(r*Rn(1,Z))
for lab,u in [("bare 2s",bare2),("PT 2s (3-6s)",phi_36),("PT 2s (complete s)",phi_full),("var 2s",var2),("bare 1s",bare1),("var 1s",var1)]:
    print(f"{lab:20s} <r> = {tz(u*u*r,r):.3f} a0")
fig,ax=plt.subplots(figsize=(11,6)); m=r<=8
ax.plot(r[m],bare1[m]**2,"--",color="purple",label="1s, bare nucleus (zeroth/first order)")
ax.plot(r[m],var1[m]**2,color="orange",lw=2,label=r"1s, two-parameter variational ($\zeta_1=2.68$)")
ax.plot(r[m],bare2[m]**2,"-.",color="c",label="2s, bare nucleus (zeroth/first order)")
ax.plot(r[m],phi_36[m]**2,":",color="green",lw=2,label=r"2s + first-order admixture of $3s$–$6s$")
ax.plot(r[m],phi_full[m]**2,color="darkgreen",lw=1.5,label=r"2s + first-order admixture, complete $s$ channel")
ax.plot(r[m],var2[m]**2,color="red",lw=2,label=r"2s, two-parameter variational ($\zeta_2=1.87$)")
ax.set_xlabel(r"$r$ ($a_0$)",fontweight="bold"); ax.set_ylabel(r"$P(r)=r^2|R(r)|^2$",fontweight="bold")
ax.grid(alpha=0.3); ax.legend(); fig.tight_layout(); fig.savefig("figures/prob-density.png",dpi=150)
