<!-- BEGIN ORIGINAL CONVERSATION -->

## 001 — USER

<!-- BEGIN MESSAGE 001 -->
Have a look at the following maps. I have the following map of degree 120 (it is an S_5 cover). First let X_5 be the surface&#x20;
```css
    xi := (u + v + 1)*x^3 + (-u*v - u - v^2 - 2*v - 1)*x^2 + 
          (-u^2*v - u^2 - u*v^2 - u*v - u + v^2 + v)*x + u^2*v^2 + 2*u^2*v 
          + u^2 + u*v^3 + u*v^2 + u*v + u;
    
    // Use the squarefree part of the discriminant
    D := (4*u^5*v^3 + 12*u^5*v^2 + 12*u^5*v + 4*u^5 - 12*u^4*v^3 - 
      24*u^4*v^2 - 12*u^4*v - 8*u^3*v^5 - 12*u^3*v^4 + 16*u^3*v^3 + 16*u^3*v^2 - 
      12*u^3*v - 8*u^3 + 12*u^2*v^5 + u^2*v^4 - 26*u^2*v^3 + u^2*v^2 + 12*u^2*v + 
      4*u*v^7 - 6*u*v^5 + 2*u*v^4 + 2*u*v^3 - 6*u*v^2 + 4*u + v^6 - 2*v^4 + v^2);
    
    assert IsSquare(D*Discriminant(xi));
    
    ret := [Evaluate(xi, w), z^2 - D];    
```

in A^4 with u,v,w,z as the coordinates.&#x20;



Now consider the map to A_2 with coords g,h given by&#x20;
```css
K<u,v> := FunctionField(Rationals(), 2);

param2 := [
  (u^2*v + u^2 - 2*u*v^2 - 2*u*v + v^3 + v^2 - v - 1)/(u^2*v + u^2 + 2*u*v^2 +
      2*u*v + 2*u + v^3 + v^2 + v + 1),
  (4*u*v^2 + 4*u*v)/(u^2*v + u^2 + 2*u*v^2 + 2*u*v + 2*u + v^3 + v^2 + v + 1),
  2*v/(u*v + u + v^2 + 1)
];
a,b,_ := Explode(param2);

param1 := [
  (1/2*r^2 + 1/2*r*s),
  (1/2*r*s^2 + 1/2*s^3 - 1/2*s^2)/(r^2 + r*s),
  -1/2*s
];
g,h := Explode(param1);
```



Now consider a map of degree 6 from A_2 (coordinates a,b) to A_2 (coordinates g,h) given as&#x20;
```markdown
param0 := [ 
  -1*(2)*(b^2 + 2*b + 2)*(a^4 - 2*a^3*b^2 + 8*a^3*b + 12*a^3 - 14*a^2*b^3 - 
    18*a^2*b^2 + 28*a^2*b + 8*a^2 + 16*a*b^4 + 20*a*b^2 - 32*a*b - 72*a - 32*b^3 + 
    16*b^2 + 92)/((a^3 - 2*a^2*b^2 + 5*a^2*b + 8*a^2 - 8*a*b^3 - 2*a*b^2 + 30*a*b + 
    22*a - 8*b^4 - 16*b^3 + 14*b^2 + 42*b + 16)^(2)), 
  1*(2)*(a^3 - 4*a^2*b^2 + a^2*b + 4*a^2 + 4*a*b^4 - a*b^2 + 16*a*b + 8*a - 
    4*b^5 - 12*b^4 - 17*b^3 + 28*b^2 + 56*b + 32)/((a^3 - 2*a^2*b^2 + 5*a^2*b + 
    8*a^2 - 8*a*b^3 - 2*a*b^2 + 30*a*b + 22*a - 8*b^4 - 16*b^3 + 14*b^2 
    + 42*b + 16)^(1))];
```



The point is that the u,v,w,z is solving a quintic polynomial and the a,b plane is solving its resolvent sextic. The quintic is:


```css
2*x^5 - (2*g - 1)*x^4 + 2*g*h*x^3 + 2*g*h*x^2 + g^2*h^2
```



Now the quintic polynomial


```yaml
    c0 := 2*(b^2 + 2*b + 2);
    c1 := a^3 + (-2*b^2 + 5*b + 8)*a^2 + (-8*b^3 - 22*b^2 - 10*b - 18)*a + 16*b^4 + 
        20*b^3 + 6*b^2 - 46*b - 48;
    c2 := -4*(a^4 + (-2*b^2 + 8*b + 12)*a^3 + (-18*b^3 - 22*b^2 + 28*b + 16)*a^2 + (8*b^5
        + 16*b^4 - 24*b^3 - 12*b^2 - 16*b - 40)*a - 8*b^6 + 8*b^5 + 30*b^4 + 
        40*b^3 - 24*b^2 - 128*b - 92);
    c3 := 2*(3*a^5 + (-6*b^2 + 33*b + 48)*a^4 + (-84*b^3 - 50*b^2 + 248*b + 176)*a^3 + 
        (48*b^5 - 52*b^4 - 430*b^3 - 8*b^2 + 496*b + 176)*a^2 + (48*b^6 + 
        272*b^5 - 44*b^4 - 420*b^3 - 232*b^2 - 360*b - 364)*a - 96*b^7 - 112*b^6
        + 152*b^5 + 524*b^4 + 632*b^3 - 256*b^2 - 1076*b - 672);
    c4 := -2*(2*a^6 + (-4*b^2 + 28*b + 40)*a^5 + (-76*b^3 - 7*b^2 + 318*b + 230)*a^4 + 
        (48*b^5 - 168*b^4 - 628*b^3 + 264*b^2 + 1256*b + 608)*a^3 + (144*b^6 + 
        304*b^5 - 996*b^4 - 1580*b^3 + 740*b^2 + 1824*b + 624)*a^2 + (544*b^6 + 
        512*b^5 - 1176*b^4 - 1368*b^3 - 208*b^2 - 128*b - 352)*a - 192*b^8 - 
        384*b^7 + 288*b^6 + 1504*b^5 + 1908*b^4 + 144*b^3 - 2964*b^2 - 3704*b - 
        1672);
    c5 := (a^3 + (-2*b^2 + 5*b + 8)*a^2 + (-8*b^3 - 2*b^2 + 30*b + 22)*a - 8*b^4 - 
          16*b^3 + 14*b^2 + 42*b + 16)*
        (a^4 + (12*b + 16)*a^3 + (-16*b^3 - 8*b^2 + 52*b + 36)*a^2 + (-16*b^4 - 
          72*b^3 + 24*b^2 + 120*b + 96)*a + 32*b^5 + 16*b^4 - 40*b^3 - 84*b^2 - 
          56*b - 12);
    
    f := c0*x^5 + c1*x^4 + c2*x^3 + c3*x^2 + c4*x + c5;    
```

splits over QQ(S_5) (under any of the 6 conjugate embeddings QQ(a,b) \subset QQ(S_5)). I would like to reduce it into Rosenhein form over QQ(S_5) and give "nice" equation for that (in the variables fo QQ(S_5)). Do this calculation and return to me the Rosenhein invariants.
<!-- END MESSAGE 001 -->

## 002 — ASSISTANT

*Archive metadata: visible assistant timing summary.*

<!-- BEGIN MESSAGE 002 -->
Worked for 29m 26s
<!-- END MESSAGE 002 -->

## 003 — ASSISTANT

<!-- BEGIN MESSAGE 003 -->
Yes. **The Rosenhain invariants have compact expressions in \(u,v,w,z\)**—the large coefficients of your final quintic do not have to appear in them. In particular, one of the three invariants is independent of \(z\).

I interpret your first composition as \(r=\mathrm{param2}[1]\), \(s=\mathrm{param2}[2]\); the \(a,b\) in \(\mathrm{param0}\) are the separate sextic-cover coordinates.

## 1. The invariants

Work in \(L=\mathbf Q(X_5)\), and put
\[
\begin{aligned}
A&=u+v+1,\\
R&=u(v+1)+v^2+1,\\
B&=u(v+1)-v,\\
J&=A\bigl(3w^2-2(v+1)w-B\bigr)=\xi'(w).
\end{aligned}
\]
Define
\[
d=\frac{z}{J},\qquad
s=v+1-w,\qquad
\tau=\frac{Aw}{2u(v+1)}.
\]

The following five auxiliary functions are enough:
\[
\boxed{
\begin{aligned}
k_1&=-R-2,\\
k_2&=-\frac{R}{v}-2v,\\
k_3&=\frac{R}{w}+2w,\\
k_4&=(1-\tau)s+(1+\tau)d,\\
k_5&=(1-\tau)s-(1+\tau)d.
\end{aligned}}
\]
Thus only \(k_4,k_5\) involve \(z\), and they are linear in it.

Write \(t_{ij}=k_i+k_j\). **One Rosenhain triple for your final quintic \(f\) is**
\[
\boxed{
\begin{aligned}
\lambda_1
&=
\frac{t_{12}t_{13}+t_{14}t_{15}+t_{23}t_{45}}
     {2t_{12}t_{13}},\\[2mm]
\lambda_2
&=
\frac{t_{13}t_{24}+t_{25}t_{45}-t_{15}t_{35}}
     {2t_{13}t_{24}},\\[2mm]
\lambda_3
&=
\frac{t_{12}t_{24}-t_{14}t_{35}-t_{25}t_{23}}
     {2t_{12}t_{24}}.
\end{aligned}}
\tag{1}
\]

These are explicit rational functions on your given surface: **there is no further polynomial to solve, and no need to calculate an embedding of \(a,b\) first.**

The first coordinate simplifies substantially:
\[
\boxed{
\lambda_1=
\frac{v\,w\,(u+v-1)^2}
{(w-1)(u+v+1)\bigl(u(v+1)+v^2+1-2w\bigr)}.
}
\tag{2}
\]
I checked that (1) and (2) agree modulo \(\xi(w)=0\), \(z^2=D\).

Consequently, the associated monic Rosenhain equation is
\[
\boxed{
Y^2=X(X-1)(X-\lambda_1)(X-\lambda_2)(X-\lambda_3).
}
\tag{3}
\]

There is the usual distinction between branch invariants and the exact double cover: the original equation \(y^2=f(x)\) can differ from (3) by a quadratic twist over \(L\). An \(L\)-isomorphic normalization of the exact original curve therefore retains a scalar
\[
Y^2=\delta\,X(X-1)(X-\lambda_1)(X-\lambda_2)(X-\lambda_3),
\qquad \delta\in L^\times.
\]
The triple requested here does not record that scalar.

All formulas are at the generic point, or on the open subset where their denominators are nonzero.

## 2. How the functions arise

The essential step is **not** to take cross-ratios of the roots of your first quintic. Those are not the branch points of your final quintic. Instead, a simple transformation of the first roots gives the *Satake coordinates*, from which one recovers the required Rosenhain invariants by rational formulas. The inverse-Satake formulas used below are equations (12)–(13) of Malmendier–Shaska. ([arxiv.org](https://arxiv.org/html/1609.04341))

### Splitting the first quintic in your coordinates

Your cubic can be written
\[
\xi(T)
=
A\bigl(T^3-(v+1)T^2-BT\bigr)+u(v+1)R.
\]
Its discriminant satisfies the exact identity
\[
\operatorname{Disc}(\xi)=A^2D.
\]

Since \(w\) is one root, the other two are
\[
w_+=\frac{s+d}{2},\qquad
w_-=\frac{s-d}{2}.
\]
Indeed,
\[
d^2
=(v+1-w)^2
-4\bigl(w^2-(v+1)w-B\bigr).
\]

Set
\[
(e_1,e_2,e_3,e_4,e_5)
=
(-1,-v,w,w_+,w_-),
\qquad
c=\frac{2uv(v+1)}{AR}.
\]
Then the five roots of
\[
F_0(X)=2X^5-(2g-1)X^4+2ghX^3+2ghX^2+g^2h^2
\]
are exactly
\[
\boxed{q_i=\frac{c}{e_i}\qquad(1\leq i\leq5).}
\tag{4}
\]
Equivalently, under your map to \(g,h\),
\[
F_0(X)=2\prod_{i=1}^5\left(X-\frac{c}{e_i}\right).
\]

The auxiliary functions above have the symmetric description
\[
\boxed{k_i=2e_i+\frac{R}{e_i}.}
\tag{5}
\]
For \(i=4,5\), reducing (5) using the cubic relations gives precisely the short expressions involving \(s,d,\tau\) in §1.

### The Satake transformation

The transformation that links the two quintics is
\[
\boxed{
S_i=-\frac12+\frac{3(gh/q_i-q_i)}{1-2g}
\quad(1\leq i\leq5),
\qquad S_6=1.
}
\tag{6}
\]

These six functions satisfy
\[
\sum_{i=1}^6S_i=0,
\qquad
\left(\sum_{i=1}^6S_i^2\right)^2
=
4\sum_{i=1}^6S_i^4,
\]
the equations of the Satake model in these coordinates. ([arxiv.org](https://arxiv.org/html/1609.04341))

In fact, if \(K=k_1+\cdots+k_5\), their homogeneous coordinates are simply
\[
\boxed{
[S_1:\cdots:S_6]
=
[3k_1-K:\cdots:3k_5-K:2K].
}
\tag{7}
\]
Thus the apparent denominator \(1-2g\) in (6) is unnecessary in the final answer.

The theta fourth-powers entering the inverse-Satake formulas can now be taken, up to a common factor, as
\[
\begin{array}{llll}
\Theta_1=t_{14},&
\Theta_2=t_{12},&
\Theta_3=t_{15},&
\Theta_4=t_{13},\\[1mm]
\Theta_5=-t_{25},&
\Theta_7=-t_{23},&
\Theta_8=-t_{35},&
\Theta_9=t_{45},\\[1mm]
\Theta_{10}=t_{24}.
\end{array}
\]
Substitution into
\[
\begin{aligned}
\lambda_1&=\frac12+
 \frac{\Theta_1\Theta_3-\Theta_7\Theta_9}
 {2\Theta_2\Theta_4},\\
\lambda_2&=\frac12+
 \frac{\Theta_3\Theta_8-\Theta_5\Theta_9}
 {2\Theta_4\Theta_{10}},\\
\lambda_3&=\frac12+
 \frac{\Theta_1\Theta_8-\Theta_5\Theta_7}
 {2\Theta_2\Theta_{10}}
\end{aligned}
\]
gives exactly (1). These formulas use fourth-powers only, so no additional square-root choices are being hidden in the construction. ([arxiv.org](https://arxiv.org/html/1609.04341))

## 3. Verification against your large quintic

To check that this reconstructs **your displayed \(f\)**, rather than merely some curve with the same splitting field, I computed its four Igusa–Clebsch invariants symbolically.

Let \(H(a,b)\) be the common denominator polynomial in your \(\mathrm{param0}\), so that its second coordinate is \(h=2M/H\), and put
\[
\rho=8(b^2+2b+2)H^2.
\]
Define
\[
\begin{aligned}
P_2={}&4(4g+3h^2-6h+1),\\
P_4={}&(2g-1)^2-48gh,\\
P_6={}&24g^3+52g^2h^2-228g^2h-20g^2\\
&\quad-192gh^3+368gh^2-80gh+2g+4h^2-8h+1,\\
P_{10}={}&2g^4h^2.
\end{aligned}
\]

For the coefficients \(c_0,\ldots,c_5\) in your question, the following are **exact polynomial identities after substituting \(\mathrm{param0}\)**:
\[
\boxed{
\begin{aligned}
I_2(f)&=\rho P_2,\\
I_4(f)&=\rho^2P_4,\\
I_6(f)&=\rho^3P_6,\\
I_{10}(f)&=\rho^5P_{10}.
\end{aligned}}
\tag{8}
\]
Here \(f\) is homogenized as a binary sextic, including its branch point at infinity.

On the other hand, applying the inverse-Satake invariant formulas to the coordinates (6) gives
\[
\left(
\frac{P_2}{1-2g},
\frac{P_4}{(1-2g)^2},
\frac{P_6}{(1-2g)^3},
\frac{P_{10}}{(1-2g)^5}
\right).
\tag{9}
\]
The formulas relating Satake power sums to these invariants are equations (14)–(15) of the same reference. ([arxiv.org](https://arxiv.org/html/1609.04341))

Equations (8) and (9) represent the same weighted-projective invariant point. This identifies the reconstructed curve with your final quintic up to geometric isomorphism.

It also explains why **the same answer works for all six embeddings of \(\mathbf Q(a,b)\) into \(L\)**: the weighted invariant point depends only on \(g,h\). Changing the embedding changes the identification and ordering of the branch points, not this moduli point. Since both branch configurations split over \(L\), the corresponding projective identification of their branch divisors is defined over \(L\); the quadratic-twist qualification above concerns the double covers.

## 4. Code

The Magma function implements the five \(k_i\) and formula (1), with assertions checking the cubic relations and the simplified expression (2):

[**Magma: `rosenhain_X5.m`**](assets/rosenhain_X5.m)

After loading it into a session containing your function-field elements \(u,v,w,z\):
```magma
lambda := RosenhainX5(u,v,w,z);

P<X> := PolynomialRing(Parent(lambda[1]));
RosenhainPolynomial :=
    X*(X-1)*&*[X-t : t in lambda];
```

I also included the **exact symbolic verification script I ran**. It checks the first-quintic factorization, the discriminant identity, the simplified \(\lambda_1\), the Satake transformation, and all four identities (8) over \(\mathbf Q(a,b)\). The invariant calculation uses normalized binary transvectants, with the standard Igusa–Clebsch normalization documented by Sage. ([doc.sagemath.org](https://doc.sagemath.org/html/en/reference/arithmetic_curves/sage/schemes/hyperelliptic_curves/invariants.html))

[**Symbolic verification script**](sandbox:/mnt/data/verify_rosenhain_X5.py) · [**Verification output**](sandbox:/mnt/data/rosenhain_verification.txt)
<!-- END MESSAGE 003 -->

## 004 — USER

<!-- BEGIN MESSAGE 004 -->
Can you use this to give exact equations for the forgetful map to the (a,b) plane from the (u,v,w,z) model?
<!-- END MESSAGE 004 -->

## 005 — ASSISTANT

*Archive metadata: visible assistant timing summary.*

<!-- BEGIN MESSAGE 005 -->
Worked for 36m 9s
<!-- END MESSAGE 005 -->

## 006 — ASSISTANT

<!-- BEGIN MESSAGE 006 -->
Yes. **I obtained an explicit rational map to exactly the \((a,b)\)-coordinates of your \(\mathrm{param0}\), and checked both composition identities symbolically.** Its generic degree is \(120/6=20\).

Both coordinates simplify to expressions that are **quadratic in \(w\) and linear in \(z/\xi'(w)\)**. The complete formulas are in this standalone Magma file:

[**Explicit map: `forgetful_X5.m`**](assets/forgetful_X5.m) · [**All coefficient polynomials, as plain text**](assets/forgetful_X5_equations.txt)

Here is a shorter mathematical presentation, including the full \(b\)-coordinate and a compact way to specify \(a\).

## 1. Auxiliary functions

Put
\[
\begin{aligned}
s&=v+1, &
A&=u+v+1,\\
\Delta&=u^2-(v+1)^2, &
T&=(u-v-1)\bigl(u^2-(v-1)^2\bigr),\\
R&=u(v+1)+v^2+1.
\end{aligned}
\]
As in the Rosenhain calculation, define
\[
\boxed{
J=\xi'(w)=A\bigl(3w^2-2sw-us+v\bigr),
\qquad d=\frac{z}{J}.
}
\]
In particular,
\[
d^2=-3w^2+2sw+s^2+4(us-v).
\]

Your original map to the base, after composing \(\mathrm{param2}\) with \(\mathrm{param1}\), simplifies to
\[
\boxed{
g=\frac{s^2T}{2AR^2},
\qquad
h=-\frac{16u^2v^2}{ART}.
}
\tag{1}
\]

## 2. The \(b\)-coordinate

Define the following six polynomials:
\[
\begin{aligned}
B_0={}&
(2su+4v^2+5v+3)\Delta^2\\
&+4s\bigl((v^2+2v+2)u+v^3+5v^2+3v+1\bigr)\Delta\\
&+4vs\bigl((3v^2+5v+4)u+s(3v^2+3v+2)\bigr),\\[2mm]
B_1={}&
-(v+2)\Delta^2+4v(u-2s)\Delta+4vs(u-s),\\[2mm]
B_2={}&
-3\Delta^2-4s(u+v+2)\Delta-12vsA,
\end{aligned}
\]
and
\[
\begin{aligned}
C_0={}&
-(v+2)(2v+1)\Delta^2\\
&-2s\bigl((v^2+v+1)u+v^3+6v^2+8v+1\bigr)\Delta\\
&-4vs\bigl((v^2+2v+2)u+s(v^2+4v+2)\bigr),\\[2mm]
C_1={}&
(v+2)\Delta^2+4s(u+2v+1)\Delta+4vs(v+2)A,\\[2mm]
C_2={}&2(v-1)A\Delta.
\end{aligned}
\]

Then the desired sextic-cover coordinate is
\[
\boxed{
b=
\frac{
v(B_0+B_1w+B_2w^2)
+(C_0+C_1w+C_2w^2)d
}{
4uvsT
}.
}
\tag{2}
\]

Thus (2), with \(d=z/J\), is a rational function in your original four coordinates.

## 3. The \(a\)-coordinate

The completely expanded, simplified expression has the form
\[
\boxed{
a=
\frac{
P_0+P_1w+P_2w^2
+v(Q_0+Q_1w+Q_2w^2)d
}{
4u^2v^2s^2T
},
}
\tag{3}
\]
where \(P_i,Q_i\in\mathbf Z[u,v]\). All six coefficient polynomials are given explicitly in the linked files; the Magma function evaluates (3) directly.

There is also a compact exact specification of \(a\) that avoids displaying these longer coefficients. Write your \(\mathrm{param0}\) as
\[
g=-\frac{2(b^2+2b+2)\mathcal N(a,b)}
        {\mathcal H(a,b)^2},
\qquad
h=\frac{2\mathcal M(a,b)}{\mathcal H(a,b)},
\]
so that \(\mathcal H,\mathcal N,\mathcal M\) are precisely the three polynomials occurring in your displayed map.

In the auxiliary variable \(Y\), form
\[
\begin{aligned}
F(Y)&=
g\,\mathcal H(Y,b)^2
+2(b^2+2b+2)\mathcal N(Y,b),\\
G(Y)&=
h\,\mathcal H(Y,b)-2\mathcal M(Y,b).
\end{aligned}
\]
Let
\[
\sigma_1Y+\sigma_0
=
\operatorname{Sres}_{Y,1}(F,G)
\]
be their first subresultant. Then
\[
\boxed{
a=-\frac{\sigma_0}{\sigma_1},
}
\tag{4}
\]
after substituting (1) and (2).

Equation (4) is a rational expression, not a further algebraic equation to solve: the subresultant coefficients are polynomial expressions in \(g,h,b\). **The attached implementation already has this recovery expanded and simplified into (3), so it does not calculate a subresultant at evaluation time.**

For example, two of the shorter coefficients in (3) are
\[
\begin{aligned}
Q_1=-A\Bigl(
&s(v+2)u^5-2vu^4-s(v+2)(2v^2-v+1)u^3\\
&-(v-2)s^3u^2
+v(v-1)s^2(v^2+v+2)u\\
&+(v-1)^2s^2(v^2-3v-2)
\Bigr),
\end{aligned}
\]
and
\[
Q_2=
2(v-1)A\Bigl(
u^4-su^3-2s^2u^2+s^3u+(v-1)^2s^2
\Bigr).
\]

## 4. Exact verification

For the rational functions \(a,b\) in the file, I checked the identities
\[
\boxed{
\begin{aligned}
g\,\mathcal H(a,b)^2
+2(b^2+2b+2)\mathcal N(a,b)&=0,\\
h\,\mathcal H(a,b)-2\mathcal M(a,b)&=0,
\end{aligned}}
\tag{5}
\]
with \(g,h\) given by (1).

These were checked as **polynomial identities over \(\mathbf Q(u,v)\), not merely at sample points**. To avoid rational denominators during verification, I used
\[
W=Aw,\qquad \varepsilon=Ad.
\]
Their relations are
\[
\begin{aligned}
W^3&=AsW^2+A^2(us-v)W-A^2usR,\\
\varepsilon^2&=-3W^2+2AsW+A^2\bigl(s^2+4(us-v)\bigr).
\end{aligned}
\]
Reduction in the basis
\[
1,\ W,\ W^2,\ \varepsilon,\ \varepsilon W,\ \varepsilon W^2
\]
makes both expressions in (5) identically zero.

Consequently, the diagram commutes:
\[
\begin{array}{ccc}
X_5&\dashrightarrow&\mathbf A^2_{a,b}\\
&\searrow&\downarrow\mathrm{param0}\\
&&\mathbf A^2_{g,h}.
\end{array}
\]
The displayed formulas fix one of the six conjugate embeddings of \(\mathbf Q(a,b)\) into \(\mathbf Q(X_5)\); the other five are its \(S_5\)-conjugates.

## 5. Using the formulas

After loading the file, with your \(u,v,w,z\) in the function field of \(X_5\):
```magma
load "forgetful_X5.m";

ab := ForgetfulX5ToAB(u,v,w,z);
a := ab[1];
b := ab[2];

// Check against exactly your param0:
assert X5Param0(a,b) eq X5SourceGH(u,v);
```

The formulas are defined on the generic open set
\[
uv(v+1)T\,J\ne0.
\]

[**Complete bundle: formulas and exact verification script**](assets/forgetful_X5_complete.zip) · [**Verification output**](assets/forgetful_verification.txt)

The polynomial identities and all twelve coefficient expressions in the Magma file were checked with SymPy. I have not executed the wrapper in a Magma interpreter.
<!-- END MESSAGE 006 -->

## 007 — USER

<!-- BEGIN MESSAGE 007 -->
output for me the simplest description of the Rosenhein lambda_i you can find in terms of the u,v,w,z. The description of lambda_1 = v*w*(u + v - 1)^2/((w - 1)*A*(R - 2*w)) is good (I'm looking for similar constructions for 2, 3
<!-- END MESSAGE 007 -->

## 008 — ASSISTANT

*Archive metadata: visible assistant timing summary.*

<!-- BEGIN MESSAGE 008 -->
Worked for 15m 54s
<!-- END MESSAGE 008 -->

## 009 — ASSISTANT

<!-- BEGIN MESSAGE 009 -->
Yes—both admit short factored expressions. **Keeping exactly the same ordering of the \(\lambda_i\) as before**, put
\[
\begin{aligned}
A&=u+v+1, &
R&=u(v+1)+v^2+1,\\
U&=u-v+1, &
C&=R-w^2-1,
\end{aligned}
\]
and define the single auxiliary function
\[
\boxed{
\ell=v+w-1-\frac{z}{J},
\qquad
J=\xi'(w)
=A\bigl(3w^2-2(v+1)w-u(v+1)+v\bigr).
}
\]

Then the three invariants are
\[
\boxed{\displaystyle
\lambda_1=
\frac{vw(u+v-1)^2}
     {(w-1)A(R-2w)},
}
\]
\[
\boxed{\displaystyle
\lambda_2=
\frac{(\ell+2)^2(\ell-2w)^2}
     {4C\ell^2},
}
\]
and
\[
\boxed{\displaystyle
\lambda_3=
\frac{v(\ell+U)(A\ell+2U)}
     {A\ell\bigl(v\ell+(v+1)U\bigr)}.
}
\]

**I checked all three against the earlier formulas by exact symbolic reduction using the defining equations of your surface.** These are the same ordered invariants—not a different Rosenhain normalization.

### Magma
```magma
A := u + v + 1;
R := u*(v + 1) + v^2 + 1;
U := u - v + 1;
C := R - w^2 - 1;

J := A*(3*w^2 - 2*(v + 1)*w - u*(v + 1) + v);
ell := v + w - 1 - z/J;

lambda := [
    v*w*(u + v - 1)^2 / ((w - 1)*A*(R - 2*w)),
    (ell + 2)^2*(ell - 2*w)^2 / (4*C*ell^2),
    v*(ell + U)*(A*ell + 2*U)
        / (A*ell*(v*ell + (v + 1)*U))
];
```

The meaning of \(\ell\) is also simple. If the other two roots of \(\xi\) are
\[
p=\frac{v+1-w+z/J}{2},
\qquad
q=\frac{v+1-w-z/J}{2},
\]
then
\[
\ell=2(v-p),\qquad
\ell+2=2(v+1-p),\qquad
\ell-2w=2(q-1).
\]
Thus the second formula can equivalently be read as
\[
\lambda_2=\frac1C
\left(\frac{(v+1-p)(q-1)}{v-p}\right)^2.
\]
All formulas are understood on the generic open set where their displayed denominators are nonzero.
<!-- END MESSAGE 009 -->

## 010 — USER

<!-- BEGIN MESSAGE 010 -->
great, I don't like having so many variables. I am happy for you to give me equations which do not use A, R, U, C, and ell. Whenever J appears, just write \xi'. Export to me in two ways, firstly as latex and secondly as computer algebra so i can copy it
<!-- END MESSAGE 010 -->

## 011 — ASSISTANT

*Archive metadata: visible assistant timing summary.*

<!-- BEGIN MESSAGE 011 -->
Worked for 1m 32s
<!-- END MESSAGE 011 -->

## 012 — ASSISTANT

<!-- BEGIN MESSAGE 012 -->
Here \(\xi'\) denotes the derivative of your cubic evaluated at \(w\). The ordering of the three invariants is unchanged.

### LaTeX

```latex
% The derivative is evaluated at w:
\[
\xi'=(u+v+1)\bigl(3w^2-2(v+1)w-u(v+1)+v\bigr).
\]

\[
\begin{aligned}
\lambda_1
&=
\frac{
    vw(u+v-1)^2
}{
    (w-1)(u+v+1)\bigl(u(v+1)+v^2+1-2w\bigr)
},
\\[6pt]
\lambda_2
&=
\frac{
    \left(v+w+1-\frac{z}{\xi'}\right)^2
    \left(v-w-1-\frac{z}{\xi'}\right)^2
}{
    4\bigl(u(v+1)+v^2-w^2\bigr)
    \left(v+w-1-\frac{z}{\xi'}\right)^2
},
\\[6pt]
\lambda_3
&=
\frac{
    v\left(u+w-\frac{z}{\xi'}\right)
    \left[(u+v+1)\left(v+w+1-\frac{z}{\xi'}\right)-4v\right]
}{
    (u+v+1)\left(v+w-1-\frac{z}{\xi'}\right)
    \left[u(v+1)+v\left(w-1-\frac{z}{\xi'}\right)+1\right]
}.
\end{aligned}
\]
```

### Computer algebra — Magma

Here `xi_prime` is precisely \(\xi'(w)\).

```magma
xi_prime := (u + v + 1) *
    (3*w^2 - 2*(v + 1)*w - u*(v + 1) + v);

lambda1 :=
    v*w*(u + v - 1)^2
    / (
        (w - 1)*(u + v + 1)
        *(u*(v + 1) + v^2 + 1 - 2*w)
    );

lambda2 :=
    (v + w + 1 - z/xi_prime)^2
    *(v - w - 1 - z/xi_prime)^2
    / (
        4*(u*(v + 1) + v^2 - w^2)
        *(v + w - 1 - z/xi_prime)^2
    );

lambda3 :=
    v*(u + w - z/xi_prime)
    *((u + v + 1)*(v + w + 1 - z/xi_prime) - 4*v)
    / (
        (u + v + 1)*(v + w - 1 - z/xi_prime)
        *(u*(v + 1) + v*(w - 1 - z/xi_prime) + 1)
    );

lambda := [lambda1, lambda2, lambda3];
```
<!-- END MESSAGE 012 -->

## 013 — USER

<!-- BEGIN MESSAGE 013 -->
if w_1,w_2,w_3 are the roots of \xi do the e_i have a nice way of being written? I guess this completely avoids z. Then we can just present it in terms of w_i and then write the w_i in terms of z and w.
<!-- END MESSAGE 013 -->

## 014 — ASSISTANT

*Archive metadata: visible assistant timing summary.*

<!-- BEGIN MESSAGE 014 -->
Worked for 4m 19s
<!-- END MESSAGE 014 -->

## 015 — ASSISTANT

<!-- BEGIN MESSAGE 015 -->
Yes—and **\(\lambda_3\) simplifies further in this notation**, to an expression nearly as short as \(\lambda_1\).

The auxiliary \(e_i\) from the first construction are simply
\[
\boxed{
(e_1,e_2,e_3,e_4,e_5)=(-1,-v,w_1,w_2,w_3),
}
\]
where
\[
\xi(T)=(u+v+1)(T-w_1)(T-w_2)(T-w_3),
\qquad
w_1+w_2+w_3=v+1.
\]
These are the auxiliary \(e_i\), not the roots of the large quintic \(f\) itself.

## Rosenhain invariants

Keeping **exactly the same ordering and normalization as before**, the triple is
\[
\boxed{\displaystyle
\lambda_1=
\frac{vw_1(u+v-1)^2}
{(w_1-1)(u+v+1)\bigl(u(v+1)+v^2+1-2w_1\bigr)},
}
\]
\[
\boxed{\displaystyle
\lambda_2=
\frac{(w_1+w_3)^2(w_3-1)^2}
{(w_1+w_3-1)^2\bigl(u(v+1)+v^2-w_1^2\bigr)},
}
\]
\[
\boxed{\displaystyle
\lambda_3=
1-
\frac{w_2(u-v+1)^2}
{(w_2-v)(u+v+1)\bigl(u(v+1)+v^2+1-2vw_2\bigr)}.
}
\]

Thus \(\lambda_1\) uses only \(w_1\), \(\lambda_3\) uses only \(w_2\), and \(\lambda_2\) has a square numerator and a largely squared denominator. I checked the rewrites of \(\lambda_2,\lambda_3\) as exact rational identities using \(w_1+w_2+w_3=v+1\).

## Recovering the ordered roots from \(w,z\)

Choose
\[
\boxed{
w_1=w,\qquad
w_2=\frac{v+1-w+z/\xi'}{2},\qquad
w_3=\frac{v+1-w-z/\xi'}{2},
}
\]
where, as before,
\[
\xi'=\xi'(w)
=(u+v+1)\bigl(3w^2-2(v+1)w-u(v+1)+v\bigr).
\]
Equivalently,
\[
z=\xi'(w_1)(w_2-w_3).
\]
This fixes the ordering; changing the sign of \(z\) exchanges \(w_2,w_3\).

### Copyable LaTeX

```latex
\[
(e_1,e_2,e_3,e_4,e_5)=(-1,-v,w_1,w_2,w_3),
\qquad
\xi(T)=(u+v+1)\prod_{i=1}^3(T-w_i).
\]

\[
\begin{aligned}
\lambda_1
&=
\frac{vw_1(u+v-1)^2}
{(w_1-1)(u+v+1)\bigl(u(v+1)+v^2+1-2w_1\bigr)},
\\[6pt]
\lambda_2
&=
\frac{(w_1+w_3)^2(w_3-1)^2}
{(w_1+w_3-1)^2\bigl(u(v+1)+v^2-w_1^2\bigr)},
\\[6pt]
\lambda_3
&=
1-\frac{w_2(u-v+1)^2}
{(w_2-v)(u+v+1)\bigl(u(v+1)+v^2+1-2vw_2\bigr)}.
\end{aligned}
\]

\[
w_1=w,\qquad
w_2=\frac{v+1-w+z/\xi'}{2},\qquad
w_3=\frac{v+1-w-z/\xi'}{2},
\]
where
\[
\xi'=\xi'(w)
=(u+v+1)\bigl(3w^2-2(v+1)w-u(v+1)+v\bigr).
\]
```

### Magma

```magma
// Ordered roots of xi, starting from u,v,w,z.
// Omit this initialization if w1,w2,w3 are already given.
xi_prime := (u + v + 1) *
    (3*w^2 - 2*(v + 1)*w - u*(v + 1) + v);

w1 := w;
w2 := (v + 1 - w + z/xi_prime)/2;
w3 := (v + 1 - w - z/xi_prime)/2;

e := [-1, -v, w1, w2, w3];

// Rosenhain invariants: no z in these expressions.
lambda := [
    v*w1*(u + v - 1)^2 /
        ((w1 - 1)*(u + v + 1)
         *(u*(v + 1) + v^2 + 1 - 2*w1)),

    (w1 + w3)^2*(w3 - 1)^2 /
        ((w1 + w3 - 1)^2
         *(u*(v + 1) + v^2 - w1^2)),

    1 - w2*(u - v + 1)^2 /
        ((w2 - v)*(u + v + 1)
         *(u*(v + 1) + v^2 + 1 - 2*v*w2))
];
```
<!-- END MESSAGE 015 -->

<!-- END ORIGINAL CONVERSATION -->
