import sympy as sp
r,r1,r2,a,b=sp.symbols('r r1 r2 zeta1 zeta2',positive=True); Z=3
f1=lambda x:2*a**sp.Rational(3,2)*sp.exp(-a*x)
f2=lambda x:b**sp.Rational(3,2)/(2*sp.sqrt(2))*(2-b*x)*sp.exp(-b*x/2)
I=lambda e:sp.simplify(sp.integrate(e,(r,0,sp.oo)))
S=I(r**2*f1(r)*f2(r))
T12=I(r**2*sp.Rational(1,2)*sp.diff(f1(r),r)*sp.diff(f2(r),r))
VN12=I(-Z*r*f1(r)*f2(r))
def two(ga,gb):  # int int ga(r1) gb(r2) r1^2 r2^2 / r>
    inner=sp.integrate(gb.subs(r,r2)*r2**2,(r2,0,r1))/r1+sp.integrate(gb.subs(r,r2)*r2,(r2,r1,sp.oo))
    return sp.simplify(sp.integrate(sp.expand(ga.subs(r,r1)*r1**2*inner),(r1,0,sp.oo)))
V1112=two(f1(r)**2,f1(r)*f2(r))
J12=two(f1(r)**2,f2(r)**2); K12=two(f1(r)*f2(r),f1(r)*f2(r))
T1=a**2/2;T2=b**2/8;VN1=-Z*a;VN2=-Z*b/4;J11=sp.Rational(5,8)*a
for n,e in [("S",S),("T12",T12),("VN12",VN12),("V1112",V1112),("J12",J12),("K12",K12)]: print(n,"=",sp.factor(e))
num=2*T1+T2-T1*S**2-2*T12*S+2*VN1+VN2-VN1*S**2-2*VN12*S+2*J12+J11-2*V1112*S-K12
E=num/(1-S**2)
import scipy.optimize as so
f=sp.lambdify([(a,b)],E)
res=so.minimize(lambda p:f(p),[2.7,1.9],method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-12))
print(res.x,res.fun,res.fun*27.211386)
# check printed formulas
Sp=32*sp.sqrt(2)*a**sp.Rational(3,2)*b**sp.Rational(3,2)*(a-b)/(2*a+b)**4
Tp=-4*sp.sqrt(2)*a**sp.Rational(5,2)*b**sp.Rational(5,2)*(b-4*a)/(2*a+b)**4
Jp=a*b*(b**4+10*a*b**3+8*a**4+20*a**3*b+12*a**2*b**2)/(2*a+b)**5
Kp=16*a**3*b**3*(13*b**2+20*a**2-30*b*a)/(b+2*a)**7
for n,x,y in [("S",S,Sp),("T12",T12,Tp),("J12",J12,Jp),("K12",K12,Kp)]: print(n,"printed ok:",sp.simplify(x-y)==0, float((x-y).subs({a:2.68,b:1.87})))
