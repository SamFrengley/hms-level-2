load "equations.m";
D := 13;

// Throughout this we store lists of rational functions as pairs <p,q> so 
// that the rational function is p/q

/********************************************************************************
   Y_(13,w)
********************************************************************************/

A3<g,h,x> := AffineSpace(Rationals(),3);
A2<a,b> := AffineSpace(Rationals(),2);

// A polynomial defining the (unique up to conjugation) degree 6 sub-extension
// of QQ(A[2]) of the generic ab surface A
eqn := (68*g^3 - 64*g^2*h^2 + 108*g^2*h - 20*g^2 + 16*g*h^4 - 64*g*h^3 + 88*g*h^2 -
    48*g*h + 9*g)*x^6 + (144*g^3 - 280*g^2*h^2 + 660*g^2*h - 112*g^2 + 96*g*h^4
    - 368*g*h^3 + 456*g*h^2 - 188*g*h + 20*g)*x^5 + (80*g^3 - 424*g^2*h^2 +
    1012*g^2*h - 112*g^2 + 240*g*h^4 - 1048*g*h^3 + 1220*g*h^2 - 486*g*h + 52*g
    + 16*h^3 - 48*h^2 + 36*h - 8)*x^4 + (-192*g^2*h^2 + 416*g^2*h + 320*g*h^4 -
    1720*g*h^3 + 1284*g*h^2 - 384*g*h + 80*h^3 - 200*h^2 + 80*h)*x^3 +
    (128*g^2*h^2 - 80*g^2*h + 240*g*h^4 - 1592*g*h^3 + 60*g*h^2 + 72*g*h +
    36*h^3 - 136*h^2 - 16*h)*x^2 + (152*g^2*h^2 + 96*g*h^4 - 760*g*h^3 -
    496*g*h^2 - 320*h^3 + 160*h^2)*x + 40*g^2*h^2 + 16*g*h^4 - 144*g*h^3 -
    16*g*h^2 - 400*h^3;

X_w := Surface(A3,eqn);
print "* The map X_w -> H_13 has degree 6";

param0 := [
    <-1*(2)*(b^2 + 2*b + 2)*(a^4 - 2*a^3*b^2 + 8*a^3*b + 12*a^3 - 14*a^2*b^3 -
    18*a^2*b^2 + 28*a^2*b + 8*a^2 + 16*a*b^4 + 20*a*b^2 - 32*a*b - 72*a - 32*b^3 +
    16*b^2 + 92),
     ((a^3 - 2*a^2*b^2 + 5*a^2*b + 8*a^2 - 8*a*b^3 - 2*a*b^2 + 30*a*b +
    22*a - 8*b^4 - 16*b^3 + 14*b^2 + 42*b + 16)^(2))>,

    <1*(2)*(a^3 - 4*a^2*b^2 + a^2*b + 4*a^2 + 4*a*b^4 - a*b^2 + 16*a*b + 8*a -
    4*b^5 - 12*b^4 - 17*b^3 + 28*b^2 + 56*b + 32),
     ((a^3 - 2*a^2*b^2 + 5*a^2*b +
    8*a^2 - 8*a*b^3 - 2*a*b^2 + 30*a*b + 22*a - 8*b^4 - 16*b^3 + 14*b^2
    + 42*b + 16)^(1))>,

    <-10*a^2+20*a*b^2-20*a*b-40*a+16*b^3+16*b^2-60*b-12,
     3*a^2-8*a*b^2+2*a*b+8*a+8*b^3+2*b-38>
];
phi0 := map<A2 -> X_w | [p[1]/p[2] : p in param0]>;
assert IsInvertible(phi0);
print "* The parametrisation A2 -> X_w is birational\n";


/********************************************************************************
   CHECK THE GENERIC CURVE OVER Y_(13,w)
********************************************************************************/

// This computation is only over QQ[a,b], not an extension field.
R<a,b> := PolynomialRing(Rationals(),2);
RX<x> := PolynomialRing(R);
f_13 := RX!RecallWeierstrassYw(D : vars:=[a,b]);
IC := IgusaClebschInvariants(f_13 : Quick:=true);

param0 := [
    <-1*(2)*(b^2 + 2*b + 2)*(a^4 - 2*a^3*b^2 + 8*a^3*b + 12*a^3 - 14*a^2*b^3 -
    18*a^2*b^2 + 28*a^2*b + 8*a^2 + 16*a*b^4 + 20*a*b^2 - 32*a*b - 72*a - 32*b^3 +
    16*b^2 + 92),
     ((a^3 - 2*a^2*b^2 + 5*a^2*b + 8*a^2 - 8*a*b^3 - 2*a*b^2 + 30*a*b +
    22*a - 8*b^4 - 16*b^3 + 14*b^2 + 42*b + 16)^(2))>,

    <1*(2)*(a^3 - 4*a^2*b^2 + a^2*b + 4*a^2 + 4*a*b^4 - a*b^2 + 16*a*b + 8*a -
    4*b^5 - 12*b^4 - 17*b^3 + 28*b^2 + 56*b + 32),
     ((a^3 - 2*a^2*b^2 + 5*a^2*b +
    8*a^2 - 8*a*b^3 - 2*a*b^2 + 30*a*b + 22*a - 8*b^4 - 16*b^3 + 14*b^2
    + 42*b + 16)^(1))>,

    <-10*a^2+20*a*b^2-20*a*b-40*a+16*b^3+16*b^2-60*b-12,
     3*a^2-8*a*b^2+2*a*b+8*a+8*b^3+2*b-38>
];

// Homogeneous versions of Elkies--Kumar's invariant polynomials.
// Here the affine g,h are represented by g/t^2,h/t, respectively.
S<g,h,t> := PolynomialRing(Rationals(),3);
IC_EK_hom := [S |
    8*(4*g+3*h^2-6*h*t+t^2),
    4*(4*g^2-48*g*h*t-4*g*t^2+t^4),
    8*(24*g^3+52*g^2*h^2-228*g^2*h*t-20*g^2*t^2
       -192*g*h^3*t+368*g*h^2*t^2-80*g*h*t^3+2*g*t^4
       +4*h^2*t^4-8*h*t^5+t^6),
    64*g^4*h^2
];

// Check the homogenised version against the stored ones
assert [Evaluate(f,[g,h,1]) : f in IC_EK_hom]
    eq GetIgusaClebsch(D : vars:=[g,h]);

// Check the IC invariants match
weights := [1,2,3,5];

assert param0[1][2] eq param0[2][2]^2;
point := [param0[1][1],param0[2][1],param0[2][2]];
IC_EK := [Evaluate(f,point) : f in IC_EK_hom];

for i in [1..4] do
    assert IC[i] eq (4*(b^2+2*b+2))^weights[i]*IC_EK[i];
end for;
assert IC[4] ne 0;

print "* The Weierstrass equation over Y_(13,w) agrees with Elkies--Kumar\n";

// Keep the affine map used in the above check for comparison below.
param0_affine := param0;

/********************************************************************************
   FIRST PARAMETRISATION
********************************************************************************/

A3<g,h,x> := AffineSpace(Rationals(),3);
A2<a,b> := AffineSpace(Rationals(),2);
F_D := RecallF_D(D : vars:=[g,h]);
X_1 := Surface(A3,Evaluate(F_D,x));
print "* The map X_1 -> H_13 has degree 5";

param1 := [
    <a^2+a*b, Parent(a)!2>,
    <a*b^2+b^3-b^2, 2*a^2+2*a*b>,
    <-b, Parent(a)!2>
];

phi1 := map<A2 -> X_1 | [p[1]/p[2] : p in param1]>;
assert IsInvertible(phi1);
print "* The first parametrisation A2 -> X_1 is birational\n";
param1_affine := param1;

/********************************************************************************
   SECOND PARAMETRISATION
********************************************************************************/

A3<a,b,x> := AffineSpace(Rationals(),3);
A2<u,v> := AffineSpace(Rationals(),2);

// The quartic defining X_2 from the original theorem script.
eqn := x^4 + (-a - b + 1)*x^3 + (a^2 + 2*a*b + b^2 - 1)*x^2 + (-a^3 -
    2*a^2*b + a^2 - a*b^2 + a - b^2 + 2*b - 1)*x +  (a^2*b + 2*a*b^2
    - 2*a*b + b^3 - 2*b^2 + b);

X_2 := Surface(A3,eqn);
print "* The map X_2 -> X_1 has degree 4";

param2 := [
  <
    u^2*v + u^2 - 2*u*v^2 - 2*u*v + v^3 + v^2 - v - 1,
    u^2*v + u^2 + 2*u*v^2 + 2*u*v + 2*u + v^3 + v^2 + v + 1
  >,
  <
    4*u*v^2 + 4*u*v,
    u^2*v + u^2 + 2*u*v^2 + 2*u*v + 2*u + v^3 + v^2 + v + 1
  >,
  <
    2*v,
   u*v+u+v^2+1
  >
];

phi2 := map<A2 -> X_2 | [p[1]/p[2] : p in param2]>;
assert IsInvertible(phi2);
print "* The second parametrisation A2 -> X_2 is birational\n";
param2_affine := param2;


/********************************************************************************
   CHECK THE EQUATION FOR S_13
********************************************************************************/

// Load some stored polynomials representing the above maps.
load "A-3-thm_13_store_polynomials.m";

// From this point onwards every source calculation is polynomial.
// The definitions file introduces P<Z,W,u,v> with lex order Z>W>u>v.
// Here W=(u+v+1)*w and Z=(u+v+1)*z/xi'(w); Z is NOT the original z.
I := ideal<P | relations>;
Groebner(I);
assert (P!1) notin I;
assert (u+v+1) notin I;

// Obtain the original equations from equations.m, in formal variables.
R0<u0,v0,w0,z0> := PolynomialRing(Rationals(),4);
eqns := RecallEquationHilbert(D : vars:=[u0,v0,w0,z0]);
xi := Evaluate(eqns[1],[PX | u,v,x,0]);
disc := -Evaluate(eqns[2],[P | u,v,0,0]);
assert Discriminant(xi) eq (u+v+1)^2*disc;

// Verify that the scaled monic cubic is exactly xi, after W=(u+v+1)*w.
xi_scaled := x^3 - (u + v + 1)*(v + 1)*x^2 -(u + v + 1)^2*(u*(v + 1) - v)*x
             +(u + v + 1)^2*u*(v + 1)*(u*(v + 1) + v^2 + 1);
assert Evaluate(xi_scaled,W) in I;

// Make a polynomial which should be 0 
compare_xi_and_xi_scaled := (u + v + 1)*xi_scaled
                            - &+[Coefficient(xi,i)*(u + v + 1)^(3-i)*x^i : i in [0..3]];

// Check that we have the 0 we expected
for c in Coefficients(compare_xi_and_xi_scaled) do
  assert c eq 0;
end for;


// One irreducible specialization of a MONIC cubic proves generic
// irreducibility. A nonsquare specialized discriminant proves that
// the generic discriminant is nonsquare as well. Thus the generic
// splitting algebra has degree six. The monic relations make P/I
// torsion-free over QQ[u,v], so it injects into that field.
QX<y> := PolynomialRing(Rationals());
xi_test := QX![Evaluate(c,[0,0,2,2]) : c in Coefficients(xi_scaled)];
assert IsIrreducible(xi_test);
assert not IsSquare(Discriminant(xi_test));

// Ordered roots of xi
roots_xi := [
  <W, u+v+1>,
  <(u+v+1)*(v+1)-W+Z, 2*(u+v+1)>,
  <(u+v+1)*(v+1)-W-Z, 2*(u+v+1)>
];

// Check that the roots are roots
test_ply := (&*[p[2] : p in roots_xi]) * xi
            -(u + v + 1) * (&*[p[2] * x - p[1] : p in roots_xi]);

for c in Coefficients(test_ply) do
  assert c in I;
end for;

// Recover original w,z as pairs, and check their defining equations.
// (u+v+1)*xi'(w) = 3*W^2-2*(u+v+1)*(v+1)*W
//                              -(u+v+1)^2*(u*(v+1)-v).
w := roots_xi[1];
z := <
  Z*(3*W^2 - 2*(u + v + 1)*(v + 1)*W - (u + v + 1)^2*(u*(v + 1) - v)), 
  (u + v + 1)^2
>;
assert (z[1]^2 - disc*z[2]^2) in I;
assert z[2] notin I;
assert (3*W^2 - 2*(u + v + 1)*(v + 1)*W - (u + v + 1)^2*(u*(v + 1) - v)) notin I;
print "* The scaled equations define the same generic S_13\n";

/********************************************************************************
   THE MAP TO H_13 AND SPLITTING OF F_13
********************************************************************************/

// The stored maps are the same maps as the two parametrisations checked
// above.  For param1 the affine coordinates are r/t_source, s/t_source.
// This small check is in a rational function field, not QQ(S_13).

K_check<r_check,s_check,t_check> := FunctionField(Rationals(),3);
for i in [1..3] do
  pp := [Evaluate(param1[i][j],[r_check,s_check,t_check]) : j in [1,2]];
  qq := [Evaluate(param1_affine[i][j],[r_check/t_check,s_check/t_check]) : j in [1,2]];
  assert pp[2] ne 0 and qq[2] ne 0;
  assert pp[1]*qq[2] eq qq[1]*pp[2];

  nn := Evaluate(param2_affine[i][1],[P | u,v]);
  dd := Evaluate(param2_affine[i][2],[P | u,v]);
  assert dd notin I and param2[i][2] notin I;
  assert (nn*param2[i][2]-dd*param2[i][1]) in I;
end for;

// Evaluate param1 at the homogeneous point furnished by param2.
assert param2[1][2] eq param2[2][2];
point := [param2[1][1],param2[2][1],param2[1][2]];
param12 := [
  <Evaluate(p[1],point),Evaluate(p[2],point)> 
  : p in param1
];

for i in [1..2] do
    assert param12[i][2] notin I;
    assert param_gh[i][2] notin I;
    assert (param12[i][1]*param_gh[i][2]
           -param12[i][2]*param_gh[i][1]) in I;
end for;
print "* The recorded (g,h) map agrees with param1 composed with param2";

// The five auxiliary roots are -1,-v,w1,w2,w3.  If
// c=2*u*v*(v+1)/((u+v+1)*(u*(v+1)+v^2+1)), the roots of F_13
// are c/e.  These are NOT the branch points of f_13.
e := [<P!(-1),P!1>,<-v,P!1>] cat roots_xi;
c := <2*u*v*(v + 1), (u + v + 1)*(u*(v + 1) + v^2 + 1)>;
roots_F := [<c[1]*p[2],c[2]*p[1]> : p in e];
for i in [1..5] do
  assert roots_F[i][2] notin I;
  for j in [i+1..5] do
    assert (roots_F[i][1]*roots_F[j][2]
            -roots_F[j][1]*roots_F[i][2]) notin I;
  end for;
end for;

// First certify the denominator-cleared version against RecallF_D.
B0<G0,H0,Dg,Dh> := PolynomialRing(Rationals(),4);
B0X<T0> := PolynomialRing(B0);
F_template := 2*Dg^2*Dh^2*T0^5+(Dg-2*G0)*Dg*Dh^2*T0^4
    +2*G0*H0*Dg*Dh*(T0^3+T0^2)+G0^2*H0^2;

F_original := RecallF_D(D : vars:=[G0,H0]);
for degree in [0..5] do
  assert Evaluate(Coefficient(F_template,degree),[G0,H0,1,1])
         eq Coefficient(F_original,degree);
end for;

// F_13 after clearing the denominators of g and h.
g,h := Explode(param_gh);
F_13 := PX![Evaluate(c,[g[1],h[1],g[2],h[2]]) : c in Coefficients(F_template)];
test_ply := (&*[p[2] : p in roots_F])*F_13
            -LeadingCoefficient(F_13)*&*[p[2]*x-p[1] : p in roots_F];

for c in Coefficients(test_ply) do
  assert c in I;
end for;
print "* F_13 splits completely over QQ(S_13)";
print "* Together with the degree-5 and degree-4 maps above, the degree is 120\n";


/********************************************************************************
   THE GENERIC CURVE AND THE FORGETFUL MAP
********************************************************************************/
// NOTE:
// What follows, is the argument alluded to in Remark A.8. Most of the below code
// is LLM generated and checked by me. The main point is that, or efficiency, 
// all calculations on S_13 are done in the polynomial
// quotient ring QQ[Z,W,u,v]/I rather than its field of fractions (to make sure
// we can use Grobner bases etc efficiently). The coordinates W,Z and the 
// ideal I were checked above. We clear denominators and check equalities 
// modulo I.


// SETUP:
// Write H_13^w for the intermediate Humbert
// surface with a marked Weierstrass point (Remark A.11). We have already
// checked that g_13(x) = RecallWeierstrassYw(13 : vars:=[a,b]) has the
// Igusa--Clebsch invariants of Elkies--Kumar.
//
// It remains to check that the map S_13 --> H_13(1) factors through
// H_13^w, and that f_13(x) from Section A.5 and the pullback of g_13(x)
// define the same genus 2 curve with a marked Weierstrass point, up to
// quadratic twist.

Q13 := quo<P | I>;
Q13X<x> := PolynomialRing(Q13);


/////////////////////
// THE FORGETFUL MAP S_13 --> H_13^w --> H_13(1)
/////////////////////

// The proposed map S_13 --> H_13^w is param_ab, stored as two
// numerator/denominator pairs. The first denominator is the square of
// the second, so the image can be represented as (A/T^2,B/T).
assert param_ab[1][2] eq param_ab[2][2]^2;
assert param_ab[2][2] notin I;
point_ab := [Q13 | param_ab[1][1],param_ab[2][1],param_ab[2][2]];

// Check the homogeneous version of the map H_13^w --> H_13(1)
// against the affine map used in the Igusa--Clebsch check above.
// This is an identity of rational functions in independent A,B,T.
K_ab<A,B,T_ab> := FunctionField(Rationals(),3);
for i in [1..2] do
  pp := [Evaluate(param0[i][j],[A,B,T_ab]) : j in [1,2]];
  qq := [Evaluate(param0_affine[i][j],[A/T_ab^2,B/T_ab]) : j in [1,2]];
  assert pp[2] ne 0 and qq[2] ne 0;
  assert pp[1]*qq[2] eq qq[1]*pp[2];
end for;

// Compose the two maps by evaluating the four smaller polynomial
// components H,M,N,B0 of param0, instead of its expanded coordinates.
// The resulting map is (-2*T^2*B0*N/H^2, 2*M/H).
param0_images := [Q13 | ];
for i in [1..4] do
  printf "* Evaluating forgetful map component %o/4 ... ",i;
  started := Cputime();
  Append(~param0_images,Evaluate(param0_components[i],point_ab));
  printf "done (%o s)\n",Cputime(started);
end for;
assert (P!param0_images[1]) notin I;
param0_pulled := [
    <-2*point_ab[3]^2*param0_images[4]*param0_images[3],param0_images[1]^2>,
    <2*param0_images[2],param0_images[1]>
];

// param_gh is the map S_13 --> H_13(1) checked above using the
// intermediate surfaces of degrees 5 and 4.
for i in [1..2] do
  assert (P!param0_pulled[i][2]) notin I;
  assert param_gh[i][2] notin I;
  assert (P!(param0_pulled[i][1]*(Q13!param_gh[i][2])
             -(Q13!param_gh[i][1])*param0_pulled[i][2])) in I;
end for;
print "* The map S_13 --> H_13(1) factors through H_13^w\n";


/////////////////////
// THE WEIERSTRASS EQUATION f_13(x) FROM SECTION A.5
/////////////////////

// RecallWeierstrass(13,[u,v,w,z]) is the equation of the article.
// We first recall it over a SMALL rational function field, using
// independent variables U,V,R1,R2 for u,v,alpha_1,alpha_2. Since
// alpha_1+alpha_2+alpha_3=v+1, the third root is V+1-R1-R2.
// The choice of z below makes the definitions of alpha_i in
// RecallWeierstrass give precisely these three expressions. No cubic
// relation is needed for this formal identity.
K_f<U,V,R1,R2,T_f> := FunctionField(Rationals(),5);
R3 := V+1-R1-R2;
xi_prime := (U+V+1)*(3*R1^2-2*(V+1)*R1-U*(V+1)+V);
assert xi_prime ne 0;
f_article := RecallWeierstrass(D,[U,V,R1,xi_prime*(R2-R3)]);
xf := Parent(f_article).1;

// lambda_root_forms are homogeneous numerator/denominator pairs for
// the three Rosenhain parameters e_i in Section A.5. Certify the
// templates against the actual polynomial in equations.m, with an
// arbitrary common denominator T_f for alpha_1,alpha_2,alpha_3.
point_formal := [K_f | U,V,R1*T_f,R2*T_f,R3*T_f,T_f];
e_formal := [K_f | ];
for i in [1..3] do
  num := Evaluate(lambda_root_forms[i][1],point_formal);
  den := Evaluate(lambda_root_forms[i][2],point_formal);
  assert den ne 0;
  Append(~e_formal,num/den);
end for;
assert f_article eq xf*(xf-1)*(&*[xf-ei : ei in e_formal]);
print "* The Rosenhain templates agree with RecallWeierstrass(13,...)";

// Now evaluate the certified templates on S_13. The ordered roots
// alpha_i = roots_xi[i][1]/roots_xi[i][2] were checked above. Use
// 2*(u+v+1) as their common denominator, exactly as in Section A.4.
point_roots := [Q13 | u,v,2*W,(u+v+1)*(v+1)-W+Z,
                        (u+v+1)*(v+1)-W-Z,2*(u+v+1)];
assert (P!point_roots[6]) notin I;
for i in [1..3] do
  assert (P!(point_roots[i+2]*(Q13!roots_xi[i][2])
             -point_roots[6]*(Q13!roots_xi[i][1]))) in I;
end for;

// lambda in the data file consists of smaller polynomial pairs for
// these same e_i, not additional parameters or independent inputs.
// Check the pairs before using them to build f_13(x).
e_13 := [<Q13!p[1],Q13!p[2]> : p in lambda];
for i in [1..3] do
  original := <Evaluate(lambda_root_forms[i][1],point_roots),
               Evaluate(lambda_root_forms[i][2],point_roots)>;
  assert (P!original[2]) notin I;
  assert (P!e_13[i][2]) notin I;
  assert (P!(original[1]*e_13[i][2]-e_13[i][1]*original[2])) in I;
end for;

// The six branch points of f_13 are infinity,0,1,e_1,e_2,e_3.
for p in e_13 do
  assert (P!p[1]) notin I;
  assert (P!(p[1]-p[2])) notin I;
end for;
for i in [1..3] do
  for j in [i+1..3] do
    assert (P!(e_13[i][1]*e_13[j][2]-e_13[j][1]*e_13[i][2])) notin I;
  end for;
end for;

// Clear the denominators of the polynomial from equations.m. A common
// nonzero scalar can be removed from its coefficients (quadratic twist).
// Exact polynomial division merely keeps the representative small.
f_cubic := &*[p[2]*x-p[1] : p in e_13];
scalar_f := v*(u+v+1)^2;
assert scalar_f notin I;
f_cubic := Q13X![Q13!((P!c) div scalar_f) : c in Coefficients(f_cubic)];
f_13 := x*(x-1)*f_cubic;
assert Degree(f_13) eq 5;
assert (P!LeadingCoefficient(f_13)) notin I;
print "* The Weierstrass equation from Section A.5 has six distinct branch points\n";


/////////////////////
// THE PULLBACK OF g_13(x) FROM H_13^w
/////////////////////

// For (a,b)=(A/T^2,B/T), the stored polynomial f_13_w is
// T^14*g_13(X/T^2). Check this directly against equations.m over
// QQ(A,B,T), before substituting the large expressions on S_13.
g_original := RecallWeierstrassYw(D : vars:=[A/T_ab^2,B/T_ab]);
assert Degree(g_original) eq 5 and Degree(f_13_w) eq 5;
for degree in [0..5] do
  assert Evaluate(Coefficient(f_13_w,degree),[A,B,T_ab])
         eq T_ab^(14-2*degree)*Coefficient(g_original,degree);
end for;
print "* The homogeneous quintic agrees with RecallWeierstrassYw(13,...)";

// Evaluate its coefficients at the image of S_13 in H_13^w.
g_pulled := Q13X!0;
for degree in [5,4,3,2,1,0] do
  printf "* Pulling back coefficient of x^%o ... ",degree;
  started := Cputime();
  g_pulled +:= Evaluate(Coefficient(f_13_w,degree),point_ab)*x^degree;
  printf "done (%o s)\n",Cputime(started);
end for;

// Replace the pullback by a smaller representative: an affine scaling
// of x fixing infinity and a nonzero common scalar (a quadratic twist).
scalar_g := 64*u^2*v^2*(u-v-1)^2*(u+v+1)^7*(u-v+1)^2*(u+v-1)^2;
assert scalar_g notin I;
assert (u+v+1) notin I;
g_pulled := Evaluate(g_pulled,(Q13!(u+v+1))*x);
g_13 := Q13X![Q13!((P!c) div scalar_g) : c in Coefficients(g_pulled)];
assert Degree(g_13) eq 5;
assert (P!LeadingCoefficient(g_13)) notin I;
print "* The quintic g_13(x) over H_13^w has been pulled back to S_13\n";

/////////////////////
// THE MARKED-QUINTIC INVARIANTS (REMARK A.8)
/////////////////////

// Calegari--Chidambaram--Roberts [CCR20, Section 3.1] describe the
// moduli of genus 2 curves with a marked Weierstrass point. A quintic
// with leading coefficient q5 is represented by the centered monic
// quintic Y^5+J2*Y^3+J3*Y^2+J4*Y+J5. The weights [12,18,24,30]
// may equivalently be divided by 6, giving P(2,3,4,5).
//
// Check the stored centering polynomials universally: substitute
// X=(Y-q4)/(5*q5), then clear the denominator and leading coefficient.
C2<S,Tc> := PolynomialRing(C,2);
CY<Y> := PolynomialRing(C);
binary_quintic := q5*S^5+q4*S^4*Tc+q3*S^3*Tc^2+q2*S^2*Tc^3+q1*S*Tc^4+q0*Tc^5;
assert Evaluate(binary_quintic,[CY | Y-q4,5*q5]) eq
       q5*(Y^5+centered_forms[1]*Y^3+centered_forms[2]*Y^2
           +centered_forms[3]*Y+centered_forms[4]);

// Compute these same invariants for f_13 and the pullback of g_13.
// The invariants admit common weighted factors: (u+v+1)^2 for
// f_13, and (u+v+1) for g_13. Removing their weight-th powers
// leaves the point in weighted projective space unchanged.
centered := [* *];
for test in [<f_13,2>,<g_13,1>] do
  assert #Coefficients(test[1]) eq 6;
  coeffs := Reverse(Coefficients(test[1]));
  values := [Q13 | ];
  for weight in [2..5] do
    printf "* Centered coefficient J%o of quintic %o/2 ... ",weight,#centered+1;
    started := Cputime();
    value := Evaluate(centered_forms[weight-1],coeffs);
    value := Q13!((P!value) div (u+v+1)^(test[2]*weight));
    Append(~values,value);
    printf "done (%o s)\n",Cputime(started);
  end for;
  assert (P!values[1]) notin I;
  assert (P!values[2]) notin I;
  Append(~centered,values);
end for;
J_f := centered[1];
J_g := centered[2];

// On J2*J3 != 0 the three weight-zero functions below determine
// [J2:J3:J4:J5]. Indeed if r2=J2'/J2 and r3=J3'/J3, equality of
// the first gives r2^3=r3^2, so c=r3/r2 satisfies c^2=r2,c^3=r3.
// The other two give J4'=c^4*J4 and J5'=c^5*J5. In particular
// the affine change of x exists over QQ(S_13), not just its closure.
N<j2,j3,j4,j5> := PolynomialRing(Rationals(),4);
comparison_forms := [<j2^3,j3^2>,<j4,j2^2>,<j5,j2*j3>];
for i in [1..3] do
  printf "* Comparing weight-zero invariant %o/3 ... ",i;
  started := Cputime();
  JJ_f := <Evaluate(comparison_forms[i][1],J_f),
           Evaluate(comparison_forms[i][2],J_f)>;
  JJ_g := <Evaluate(comparison_forms[i][1],J_g),
           Evaluate(comparison_forms[i][2],J_g)>;
  assert (P!(JJ_f[1]*JJ_g[2]-JJ_g[1]*JJ_f[2])) in I;
  printf "passed (%o s)\n",Cputime(started);
end for;

print "* The marked-quintic invariants agree in P(2,3,4,5)";
print "* The curves y^2 = f_13(x) and y^2 = g_13(x) agree up to quadratic twist";
print "* Hence the equation in Section A.5 has the required Igusa--Clebsch invariants";
print "* All the checks for the generic curve have passed";
