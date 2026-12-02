"""Exact symbolic verification of the Rosenhain computation.

Run: python verify_rosenhain_X5.py
Dependency: SymPy (tested here with the installed SymPy).

This checks polynomial identities over Q(u,v) and Q(a,b), not just
specializations. It independently computes the four Igusa--Clebsch
invariants using normalized binary transvectants, and verifies the
Satake transformation and the simplified first Rosenhain coordinate.
The inverse-Satake formulas used in the answer are equations (12)-(13)
of Malmendier--Shaska, arXiv:1609.04341.
"""
import sympy as S
u,v,w,z,x,a,b,r,s,g,h,t=S.symbols('u v w z x a b r s g h t')
xi=(u+v+1)*x**3+(-u*v-u-v**2-2*v-1)*x**2+(-u**2*v-u**2-u*v**2-u*v-u+v**2+v)*x+u**2*v**2+2*u**2*v+u**2+u*v**3+u*v**2+u*v+u
D=4*u**5*v**3+12*u**5*v**2+12*u**5*v+4*u**5-12*u**4*v**3-24*u**4*v**2-12*u**4*v-8*u**3*v**5-12*u**3*v**4+16*u**3*v**3+16*u**3*v**2-12*u**3*v-8*u**3+12*u**2*v**5+u**2*v**4-26*u**2*v**3+u**2*v**2+12*u**2*v+4*u*v**7-6*u*v**5+2*u*v**4+2*u*v**3-6*u*v**2+4*u+v**6-2*v**4+v**2
Q=u**2*v+u**2+2*u*v**2+2*u*v+2*u+v**3+v**2+v+1
rv=(u**2*v+u**2-2*u*v**2-2*u*v+v**3+v**2-v-1)/Q
sv=(4*u*v**2+4*u*v)/Q
param1=[(r*r+r*s)/2,(r*s*s+s**3-s*s)/(2*(r*r+r*s)),-s/2]
gv=S.factor(param1[0].subs({r:rv,s:sv}));hv=S.factor(param1[1].subs({r:rv,s:sv}))
f0=2*x**5-(2*g-1)*x**4+2*g*h*x**3+2*g*h*x**2+g*g*h*h
# Degree-six resolvent parametrization; a,b here are independent of r,s.
H=a**3+(-2*b**2+5*b+8)*a**2+(-8*b**3-2*b**2+30*b+22)*a-8*b**4-16*b**3+14*b**2+42*b+16
N=a**4+(-2*b**2+8*b+12)*a**3+(-14*b**3-18*b**2+28*b+8)*a**2+(16*b**4+20*b**2-32*b-72)*a-32*b**3+16*b**2+92
M=a**3+(-4*b**2+b+4)*a**2+(4*b**4-b**2+16*b+8)*a-4*b**5-12*b**4-17*b**3+28*b**2+56*b+32
B=b**2+2*b+2
G0=-2*B*N/H**2
H0=2*M/H
c0=2*B
c1=a**3+(-2*b**2+5*b+8)*a**2+(-8*b**3-22*b**2-10*b-18)*a+16*b**4+20*b**3+6*b**2-46*b-48
c2=-4*(a**4+(-2*b**2+8*b+12)*a**3+(-18*b**3-22*b**2+28*b+16)*a**2+(8*b**5+16*b**4-24*b**3-12*b**2-16*b-40)*a-8*b**6+8*b**5+30*b**4+40*b**3-24*b**2-128*b-92)
c3=2*(3*a**5+(-6*b**2+33*b+48)*a**4+(-84*b**3-50*b**2+248*b+176)*a**3+(48*b**5-52*b**4-430*b**3-8*b**2+496*b+176)*a**2+(48*b**6+272*b**5-44*b**4-420*b**3-232*b**2-360*b-364)*a-96*b**7-112*b**6+152*b**5+524*b**4+632*b**3-256*b**2-1076*b-672)
c4=-2*(2*a**6+(-4*b**2+28*b+40)*a**5+(-76*b**3-7*b**2+318*b+230)*a**4+(48*b**5-168*b**4-628*b**3+264*b**2+1256*b+608)*a**3+(144*b**6+304*b**5-996*b**4-1580*b**3+740*b**2+1824*b+624)*a**2+(544*b**6+512*b**5-1176*b**4-1368*b**3-208*b**2-128*b-352)*a-192*b**8-384*b**7+288*b**6+1504*b**5+1908*b**4+144*b**3-2964*b**2-3704*b-1672)
c5=H*(a**4+(12*b+16)*a**3+(-16*b**3-8*b**2+52*b+36)*a**2+(-16*b**4-72*b**3+24*b**2+120*b+96)*a+32*b**5+16*b**4-40*b**3-84*b**2-56*b-12)
f=c0*x**5+c1*x**4+c2*x**3+c3*x**2+c4*x+c5

from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import factorial,comb
import time
R,aa,bb=ring('a,b',QQ)

def tv(F,G,k):
 m=len(F)-1;n=len(G)-1
 out=[R.zero for _ in range(m+n-2*k+1)]
 def falling(a,b):return factorial(a)//factorial(a-b) if a>=b else 0
 const=QQ(factorial(m-k)*factorial(n-k),factorial(m)*factorial(n))
 for i,ff in enumerate(F):
  if not ff:continue
  for j,gg in enumerate(G):
   if not gg:continue
   h=i+j-k
   if h<0 or h>=len(out):continue
   coeff=sum((-1)**p*comb(k,p)*falling(i,k-p)*falling(m-i,p)*falling(j,p)*falling(n-j,k-p) for p in range(k+1))
   if coeff:out[h]+=const*coeff*ff*gg
 return out



if __name__ == "__main__":
    start_time = time.time()
    A0 = u+v+1
    R0 = u*(v+1)+v*v+1
    B0 = u*(v+1)-v
    compact_xi = A0*(x**3-(v+1)*x*x-B0*x)+u*(v+1)*R0
    assert S.expand(xi-compact_xi) == 0
    assert S.expand(S.discriminant(xi,x)-A0*A0*D) == 0
    print("Cubic and discriminant identities: PASS")

    cc = 2*u*v*(v+1)/(A0*R0)
    fe = S.Poly((x+1)*(x+v)*xi/A0,x)
    old = S.Poly(f0,x)
    for deg in range(6):
        lhs = old.nth(deg).subs({g:gv,h:hv})
        rhs = 2*fe.nth(5-deg)*cc**(5-deg)/fe.nth(0)
        assert S.cancel(lhs-rhs) == 0
    print("First quintic = 2*product(X-c/e_i): PASS")

    J = A0*(3*w*w-2*(v+1)*w-B0)
    SS = v+1-w
    EE = w*w-(v+1)*w-B0
    assert S.rem(D-J*J*(SS*SS-4*EE),xi.subs(x,w),w) == 0
    tau = A0*w/(2*u*(v+1))
    k1 = -R0-2
    k2 = -R0/v-2*v
    k3 = R0/w+2*w
    m0 = (1-tau)*SS
    d2 = (1+tau)**2*(SS*SS-4*EE)
    lam1 = S.Rational(1,2)+((k1+m0)**2-d2+2*m0*(k2+k3))/(2*(k1+k2)*(k1+k3))
    simple_lam1 = v*w*(u+v-1)**2/((w-1)*A0*(R0-2*w))
    num = S.fraction(S.cancel(lam1-simple_lam1))[0]
    assert S.rem(num,xi.subs(x,w),w) == 0
    print("Remaining cubic roots and simplified lambda_1: PASS")

    # Characteristic polynomial of gh/q-q, followed by Satake normalization.
    rt = S.Poly(S.resultant(f0,x*x+t*x-g*h,x),t).monic()
    sat = S.Poly(S.cancel((t-1)*rt.as_expr().subs(t,(1-2*g)*(t+S.Rational(1,2))/3)
                         *(3/(1-2*g))**5),t)
    sums = {0:S.Integer(6)}
    coeffs = sat.all_coeffs()[1:]
    for j in range(1,7):
        sums[j] = S.factor(-j*coeffs[j-1]-sum(coeffs[i-1]*sums[j-i] for i in range(1,j)))
    s2,s3,s5,s6 = [sums[j] for j in (2,3,5,6)]
    assert sums[1] == 0
    assert S.cancel(sums[2]**2-4*sums[4]) == 0

    P2 = 4*(4*g+3*h*h-6*h+1)
    P4 = 4*g*g-48*g*h-4*g+1
    P6 = (24*g**3+52*g*g*h*h-228*g*g*h-20*g*g-192*g*h**3
          +368*g*h*h-80*g*h+2*g+4*h*h-8*h+1)
    P10 = 2*g**4*h*h
    target = [P2,P4,P6,P10]
    from_satake = [
        S.Rational(5,3)*(3*s2**3+8*s3*s3-48*s6)/(5*s2*s3-12*s5),
        s2/3,
        (15*s2**4+10*s2*s3*s3-240*s2*s6+72*s3*s5)/(27*(5*s2*s3-12*s5)),
        -s2*s3/2916+s5/1215,
    ]
    for power,actual,expected in zip([1,2,3,5],from_satake,target):
        assert S.cancel(actual*(1-2*g)**power-expected) == 0
    print("Satake quartic and its four Igusa--Clebsch invariants: PASS")

    # Homogenize the displayed quintic as a binary sextic.
    F = [R.from_expr(c) for c in [c5,c4,c3,c2,c1,c0,0]]
    ii = tv(F,F,4)
    dd = tv(ii,ii,2)
    y1 = tv(F,ii,4)
    y2 = tv(ii,y1,2)
    y3 = tv(ii,y2,2)
    Ac = tv(F,F,6)[0]
    Bc = tv(ii,ii,4)[0]
    Cc = tv(ii,dd,4)[0]
    Dc = tv(y3,y1,2)[0]
    actual_I = [
        -120*Ac,
        -720*Ac**2+6750*Bc,
        8640*Ac**3-108000*Ac*Bc+202500*Cc,
        -62208*Ac**5+972000*Ac**3*Bc+1620000*Ac**2*Cc
        -3037500*Ac*Bc**2-6075000*Bc*Cc-4556250*Dc,
    ]
    HR,NR,MR,BR = [R.from_expr(c) for c in [H,N,M,B]]
    for power,p,actual in zip([1,2,3,5],target,actual_I):
        expected = R.zero
        for (i,j),coef in S.Poly(p,g,h).terms():
            expected += (QQ.from_sympy(coef)*(8*BR)**power*(-2*BR*NR)**i
                         *(2*MR)**j*HR**(2*power-2*i-j))
        assert expected == actual
        print("Displayed quintic I_%d identity over Q(a,b): PASS" % (2*power))
    print("All exact checks passed in %.2f seconds." % (time.time()-start_time))
