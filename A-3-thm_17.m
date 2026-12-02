load "equations.m";
D := 17;
  
/********************************************************************************
   FIRST PARAMETRISATION
********************************************************************************/

A3<g,h,x> := AffineSpace(Rationals(), 3);
A2<a,b> := AffineSpace(Rationals(), 2);

// Pass to the Hilbert modular surface
eqn := x^2 - GetLambda_D(17 : vars:=[g,h]);

// The surface
X_1 := Surface(A3, eqn);
print "* The map X_1 -> H_17 has degree 2";
print "* This makes X_1 birational to Y_17, the parametrisation is due to \n"
      cat "    Elkies--Kumar";

param1 := [
  -(4*a^3 - 6*a^2*b + 12*a^2 + 2*a*b^2 + 5*a*b + 7*a - 3*b^2 + 6*b +
    1)/((2)^(1)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a - 3*b^2 + 9*b)),
  (a + b + 1)*(2*a^2 + a*b + 3*a - 2*b + 2)*(2*a^2*b - 5*a*b + 2*a + 3*b -
    1)/((2)^(2)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a - 3*b^2 + 9*b)^(2)),
  (2*a^2 - 29*a*b + 9*a + b^2 + 24*b - 9)*(2*a^2*b - 5*a*b + 2*a + 3*b -
    1)*(4*a^4 + 8*a^3 - 2*a^2*b^2 + a^2 + 5*a*b^2 - 4*a*b - 5*a - 3*b^2 + 2*b -
    3)/((2)^(2)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a - 3*b^2 + 9*b)^(3))
];

phi1 := map<A2 -> X_1 | param1>;
assert IsInvertible(phi1);
print "* The first parametrisation A2 -> X_1 is birational\n";


/********************************************************************************
   SECOND PARAMETRISATION
********************************************************************************/
// Over QQ(X_1) the polynomial F_17 splits into two cubic factors. We adjoin the
// squareroot of the discriminant of the first one

A3<a,b,x> := AffineSpace(Rationals(), 3);
A2<c,d> := AffineSpace(Rationals(), 2);

// The surface
eqn := x^2 + (a + b + 1)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a
              - 3*b^2 + 9*b);
X_2 := Surface(A3, eqn);
print "* The map X_2 -> X_1 has degree 2";

// Second parametrisation
param2 := [
  (4*c^4 - c^3*d - 7*c^3 + 4*c^2*d^2 - 4*c^2*d - 11*c^2 - 6*c*d^3 + 9*c*d^2 -
    9*c*d + 3*c + 3*d^4 - 6*d^3 + 9*d^2 - 6*d + 3)/((2)^(1)*(4*c^4 + 3*c^3*d + 5*c^3
    - 4*c^2*d^2 + 4*c^2*d + c^2 + 2*c*d^3 - 3*c*d^2 + 3*c*d - c - d^4 + 2*d^3 -
    3*d^2 + 2*d - 1)),
  -(2)^(2)*(c)^(2)*(c^2 - c*d - 2*c + d^2 - d + 1)/((4*c^4 + 3*c^3*d + 5*c^3
    - 4*c^2*d^2 + 4*c^2*d + c^2 + 2*c*d^3 - 3*c*d^2 + 3*c*d - c -
    d^4 + 2*d^3 - 3*d^2 + 2*d - 1)^(1)),
  (2)^(2)*(c)^(3)*(c - 2*d + 1)*(4*c^4 + 13*c^3*d + 19*c^3 - 12*c^2*d^2
    + 12*c^2*d - 17*c^2 - 2*c*d^3 + 3*c*d^2 - 3*c*d + c + d^4 - 2*d^3
    + 3*d^2 - 2*d + 1)/((4*c^4 + 3*c^3*d + 5*c^3 - 4*c^2*d^2 + 4*c^2*d
    + c^2 + 2*c*d^3 - 3*c*d^2 + 3*c*d - c - d^4 + 2*d^3 - 3*d^2 + 2*d - 1)^(2))
];

phi2 := map<A2 -> X_2 | param2>;
assert IsInvertible(phi2);
print "* The second parametrisation A2 -> X_2 is birational\n";


/********************************************************************************
   THIRD PARAMETRISATION
********************************************************************************/
// We now make an extension so that the first cubic (whose sqrt(disc) we
// adjoined) factors completely

A3<c,d,x> := AffineSpace(Rationals(), 3);
A2<u,v> := AffineSpace(Rationals(), 2);

// The surface
eqn := (c - 2*d + 1)*x^3 + (-5*c^2 + 3*c*d - 3*d^2 + 3)*x^2 + (-5*c^2 +
    3*c*d - 3*c - 3*d^2 + 6*d)*x + (-c + 2*d - 1);
X_3 := Surface(A3, eqn);
print "* The map X_3 -> X_2 has degree 3";

// Third parametrisation
param3 := [
  -(u^8 + 7*u^7*v + 24*u^6*v^2 - 5*u^6*v - 4*u^6 + 57*u^5*v^3 - 20*u^5*v^2 -
    21*u^5*v + 102*u^4*v^4 - 35*u^4*v^3 - 32*u^4*v^2 + 15*u^4*v + 6*u^4 +
    133*u^3*v^5 - 2*u^3*v^4 - 58*u^3*v^3 + 40*u^3*v^2 + 21*u^3*v + 119*u^2*v^6 +
    99*u^2*v^5 - 22*u^2*v^4 - 18*u^2*v^3 - 8*u^2*v^2 - 15*u^2*v - 4*u^2 + 64*u*v^7 +
    138*u*v^6 + 123*u*v^5 + 58*u*v^4 + u*v^3 - 20*u*v^2 - 7*u*v + 16*v^8 + 64*v^7 +
    127*v^6 + 157*v^5 + 120*v^4 + 53*v^3 + 16*v^2 + 5*v + 1)/((u^2 + u*v + v^2 + v -
    1)^(1)*(u^3 + 3*u^2*v - u^2 + 5*u*v^2 - 6*u*v - u + 4*v^3 + 3*v^2 + 3*v +
    1)*(u^3 + 5*u^2*v - 3*u^2 + 7*u*v^2 + 2*u*v - u + 4*v^3 + 9*v^2 + 9*v + 3)),
  (2)*(u - 1)*(u^6*v - u^6 + 4*u^5*v^2 + 2*u^5*v + 5*u^4*v^3 + 20*u^4*v^2 -
    u^4*v + 3*u^4 - u^3*v^4 + 48*u^3*v^3 - 12*u^3*v^2 - 4*u^3*v - 10*u^2*v^5 +
    48*u^2*v^4 + 10*u^2*v^3 - 8*u^2*v^2 - u^2*v - 3*u^2 - 11*u*v^6 + 9*u*v^5 +
    9*u*v^4 + 4*u*v^3 + 8*u*v^2 + 2*u*v - 4*v^7 - 9*v^6 - 23*v^5 - 40*v^4 - 35*v^3 -
    12*v^2 + v + 1)/((u^2 + u*v + v^2 + v - 1)^(1)*(u^3 + 3*u^2*v - u^2 + 5*u*v^2 -
    6*u*v - u + 4*v^3 + 3*v^2 + 3*v + 1)*(u^3 + 5*u^2*v - 3*u^2 + 7*u*v^2 + 2*u*v -
    u + 4*v^3 + 9*v^2 + 9*v + 3)),
  -(u + v + 1)*(u^3 + 3*u^2*v - u^2 + 5*u*v^2 - 6*u*v - u + 4*v^3 + 3*v^2 + 3*v
    + 1)/((v)^(1)*(u^3 + 5*u^2*v - 3*u^2 + 7*u*v^2 + 2*u*v - u + 4*v^3 + 9*v^2 + 9*v
    + 3))
];

phi3 := map<A2 -> X_3 | param3>;
assert IsInvertible(phi3);
print "* The third parametrisation A2 -> X_3 is birational\n";


/********************************************************************************
   THE GENERIC CURVE OVER Y_17(2)
********************************************************************************/
K<u,v> := FunctionField(Rationals(), 2);

param3 := [
  -(u^8 + 7*u^7*v + 24*u^6*v^2 - 5*u^6*v - 4*u^6 + 57*u^5*v^3 - 20*u^5*v^2 -
    21*u^5*v + 102*u^4*v^4 - 35*u^4*v^3 - 32*u^4*v^2 + 15*u^4*v + 6*u^4 +
    133*u^3*v^5 - 2*u^3*v^4 - 58*u^3*v^3 + 40*u^3*v^2 + 21*u^3*v + 119*u^2*v^6 +
    99*u^2*v^5 - 22*u^2*v^4 - 18*u^2*v^3 - 8*u^2*v^2 - 15*u^2*v - 4*u^2 + 64*u*v^7 +
    138*u*v^6 + 123*u*v^5 + 58*u*v^4 + u*v^3 - 20*u*v^2 - 7*u*v + 16*v^8 + 64*v^7 +
    127*v^6 + 157*v^5 + 120*v^4 + 53*v^3 + 16*v^2 + 5*v + 1)/((u^2 + u*v + v^2 + v -
    1)^(1)*(u^3 + 3*u^2*v - u^2 + 5*u*v^2 - 6*u*v - u + 4*v^3 + 3*v^2 + 3*v +
    1)*(u^3 + 5*u^2*v - 3*u^2 + 7*u*v^2 + 2*u*v - u + 4*v^3 + 9*v^2 + 9*v + 3)),
  (2)*(u - 1)*(u^6*v - u^6 + 4*u^5*v^2 + 2*u^5*v + 5*u^4*v^3 + 20*u^4*v^2 -
    u^4*v + 3*u^4 - u^3*v^4 + 48*u^3*v^3 - 12*u^3*v^2 - 4*u^3*v - 10*u^2*v^5 +
    48*u^2*v^4 + 10*u^2*v^3 - 8*u^2*v^2 - u^2*v - 3*u^2 - 11*u*v^6 + 9*u*v^5 +
    9*u*v^4 + 4*u*v^3 + 8*u*v^2 + 2*u*v - 4*v^7 - 9*v^6 - 23*v^5 - 40*v^4 - 35*v^3 -
    12*v^2 + v + 1)/((u^2 + u*v + v^2 + v - 1)^(1)*(u^3 + 3*u^2*v - u^2 + 5*u*v^2 -
    6*u*v - u + 4*v^3 + 3*v^2 + 3*v + 1)*(u^3 + 5*u^2*v - 3*u^2 + 7*u*v^2 + 2*u*v -
    u + 4*v^3 + 9*v^2 + 9*v + 3)),
  -(u + v + 1)*(u^3 + 3*u^2*v - u^2 + 5*u*v^2 - 6*u*v - u + 4*v^3 + 3*v^2 + 3*v
    + 1)/((v)^(1)*(u^3 + 5*u^2*v - 3*u^2 + 7*u*v^2 + 2*u*v - u + 4*v^3 + 9*v^2 + 9*v
    + 3))
];
c,d,_ := Explode(param3);

param2 := [
  (4*c^4 - c^3*d - 7*c^3 + 4*c^2*d^2 - 4*c^2*d - 11*c^2 - 6*c*d^3 + 9*c*d^2 -
    9*c*d + 3*c + 3*d^4 - 6*d^3 + 9*d^2 - 6*d + 3)/((2)^(1)*(4*c^4 + 3*c^3*d + 5*c^3
    - 4*c^2*d^2 + 4*c^2*d + c^2 + 2*c*d^3 - 3*c*d^2 + 3*c*d - c - d^4 + 2*d^3 -
    3*d^2 + 2*d - 1)),
  -(2)^(2)*(c)^(2)*(c^2 - c*d - 2*c + d^2 - d + 1)/((4*c^4 + 3*c^3*d + 5*c^3
    - 4*c^2*d^2 + 4*c^2*d + c^2 + 2*c*d^3 - 3*c*d^2 + 3*c*d - c -
    d^4 + 2*d^3 - 3*d^2 + 2*d - 1)^(1)),
  (2)^(2)*(c)^(3)*(c - 2*d + 1)*(4*c^4 + 13*c^3*d + 19*c^3 - 12*c^2*d^2
    + 12*c^2*d - 17*c^2 - 2*c*d^3 + 3*c*d^2 - 3*c*d + c + d^4 - 2*d^3
    + 3*d^2 - 2*d + 1)/((4*c^4 + 3*c^3*d + 5*c^3 - 4*c^2*d^2 + 4*c^2*d
    + c^2 + 2*c*d^3 - 3*c*d^2 + 3*c*d - c - d^4 + 2*d^3 - 3*d^2 + 2*d - 1)^(2))
];
a,b,_ := Explode(param2);

param1 := [
  -(4*a^3 - 6*a^2*b + 12*a^2 + 2*a*b^2 + 5*a*b + 7*a - 3*b^2 + 6*b +
    1)/((2)^(1)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a - 3*b^2 + 9*b)),
  (a + b + 1)*(2*a^2 + a*b + 3*a - 2*b + 2)*(2*a^2*b - 5*a*b + 2*a + 3*b -
    1)/((2)^(2)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a - 3*b^2 + 9*b)^(2)),
  (2*a^2 - 29*a*b + 9*a + b^2 + 24*b - 9)*(2*a^2*b - 5*a*b + 2*a + 3*b -
    1)*(4*a^4 + 8*a^3 - 2*a^2*b^2 + a^2 + 5*a*b^2 - 4*a*b - 5*a - 3*b^2 + 2*b -
    3)/((2)^(2)*(4*a^3 - 4*a^2*b + 12*a^2 + 2*a*b^2 + 9*a - 3*b^2 + 9*b)^(3))
];
g,h := Explode(param1);

////////////////////
// The Weierstrass equation from Thm A.2
f_17 := RecallWeierstrass(17, [u,v]);

// Get the normalised Igusa--Clebsch invariants from the curve y^2 = f_8(x)
// and from Elkies and Kumar
IC := IgusaClebschInvariants(HyperellipticCurve(f_17));
IC := [IC[2]/IC[1]^2, IC[3]/IC[1]^3, IC[4]/IC[1]^5];

IC_EK := GetIgusaClebsch(17 : vars:=[g,h]);
IC_EK := [IC_EK[2]/IC_EK[1]^2, IC_EK[3]/IC_EK[1]^3, IC_EK[4]/IC_EK[1]^5];

assert IC eq IC_EK;
print "* The Weierstrass equation si the Weierstrass equation of the generic curve";

////////////////////
print "* We know that the cover X_3 -> H_17 has degree 3*2*2 = 12 \n"
      cat "    thus it remains to check that f_17 splits completely over QQ(S_17)\n"
      cat "    to show that S_17 is birational to Y_17(2) (it is clear that \n"
      cat "    the cover S_17 -> X_3 --- the u,v plane --- has degree 6)\n";

assert Degree(f_17) eq 5;
assert #Roots(f_17) eq 2;
assert exists(cubic_factor){fact[1] : fact in Factorisation(f_17) |
                                Degree(fact[1]) eq 3};

print "* We simply check that the cubic factor of f_17(x) defines the same field\n"
      cat "    extension of QQ(u,v) as xi_17\n";

// Polynomial ring over QQ(u,v)
P<w> := PolynomialRing(K);
xi := RecallEquationHilbert(17 : vars:=[u,v,w,0])[1]; // the last coordinate is z

// To show QQ(u,v)[w]/(cubic_factor) is isomorphic to QQ(u,v)[w]/(xi) it
// suffices to check that xi and cubic_factor are irreducible and that cubic_factor
// has a root in QQ(u,v)[w] / (xi). We now do this
assert IsIrreducible(xi);
assert IsIrreducible(cubic_factor);

L := quo<P | xi>; // the field QQ(u,v)[x]/(xi)
assert #Roots(cubic_factor, L) eq 1;

print "* The check passed, so the polynomial F_17 splits completely over\n"
      cat "     QQ(S_17) as required\n";
