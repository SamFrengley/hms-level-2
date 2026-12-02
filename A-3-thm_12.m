load "equations.m";

D := 12;

function ResolventCubic(f)
  // Computes the resolvent cubic of a monic quartic 
  P := Parent(f);
  assert IsMonic(f);
  cc := Coefficients(f);
  c4,c3,c2,c1,c0 := Explode(cc);
  assert c0 eq 1;
  resolvent := (P.1)^3 - c2*(P.1)^2 + (c1*c3 - 4*c4)*(P.1) + 4*c2*c4 - c1^2*c4 - c3^2;  
  return resolvent;
end function;
  
/********************************************************************************
   SETUP
********************************************************************************/
K<g,h> := FunctionField(Rationals(), 2);
P<x> := PolynomialRing(K);

// Recall our polynomial F_D from Proposition A.6.
F_D := RecallF_D(D : vars:=[g,h]);
factor := x^4 - 2*g*x^2 + 4*g^2*x - g^2*h^2 + g^2;

assert Degree(F_D) eq 6;
assert Degree(F_D div factor) eq 2;

resolvent := ResolventCubic(factor);
assert resolvent eq 
     x^3 + 2*g*x^2 + (4*g^2*h^2 - 4*g^2)*x - 16*g^4 + 8*g^3*h^2 - 8*g^3;

/********************************************************************************
   FIRST PARAMETRISATION
********************************************************************************/

A3<g,h,x> := AffineSpace(Rationals(), 3);
A2<a,b> := AffineSpace(Rationals(), 2);

// Make the resolvent cubic of the quartic `factor`
resolvent := x^3 + 2*g*x^2 + (4*g^2*h^2 - 4*g^2)*x - 16*g^4 + 8*g^3*h^2 - 8*g^3;

// The surface
X_1 := Surface(A3, resolvent);
print "* The map X_1 -> H_12 has degree 3";

param1 := [
  (a^3 - 2*a^2 + b^2*a)/2,
  b,
  a^4 - 3*a^3 + a^2*b^2 + 2*a^2 - a*b^2
];

phi1 := map<A2 -> X_1 | param1>;
assert IsInvertible(phi1);
print "* The first parametrisation A2 -> X_1 is birational\n";


/********************************************************************************
   SECOND PARAMETRISATION
********************************************************************************/
// We adjoined a root of the resolvent cubic, so now f(x) has Galois group
// D_4 (we knew that it was originally S_4) we now make a quadratic extension so
// that it is contained in C_4

A3<a,b,x> := AffineSpace(Rationals(), 3);
A2<c,d> := AffineSpace(Rationals(), 2);

// The surface
eqn := x^2 + 2*a*(b + 1)*(3*a^2 - 4*a + 4*b^2 - 4);
X_2 := Surface(A3, eqn);
print "* The map X_2 -> X_1 has degree 2";

// Second parametrisation
param2 := [
  (8/3*c*d^2 + 16/9*d^3)/(c^2*d + 1/6*c + 4/3*d^3),
  (-c^2*d - 4/3*c*d^2 - 1/6*c + 4/3*d^3 - 2/9*d)/(c^2*d + 1/6*c + 
        4/3*d^3),
  (2)^(6)*(d)^(2)*(3*c + 2*d)*(6*c*d - 12*d^2 + 1)/((3)^(2)*(6*c^2*d + c + 
      8*d^3)^(2))
];

phi2 := map<A2 -> X_2 | param2>;
assert IsInvertible(phi2);
print "* The second parametrisation A2 -> X_2 is birational\n";


/********************************************************************************
   THIRD PARAMETRISATION
********************************************************************************/
// We have C_4 we now make a quadratic extension so
// that it is contained in C_2

A3<c,d,x> := AffineSpace(Rationals(), 3);
A2<e,f> := AffineSpace(Rationals(), 2);

// The surface
eqn := x^2 + 2*d*(3*c + 2*d)*(6*c*d - 12*d^2 + 1);
X_3 := Surface(A3, eqn);
print "* The map X_3 -> X_2 has degree 2";

// Third parametrisation
param3 := [
  (-1/4*e^3 + 5/6*e^2*f + e*f^2 - 1/4*e + 2/9*f^3 - 1/6*f)/(e^2*f 
     - 4/3*e*f^2 - 4/3*f^3 + f),
  (2/3*e*f + 4/9*f^2)/(e^2 - 4/3*e*f - 4/3*f^2 + 1),
  (3*e + 2*f)*(9*e^2 - 36*e*f - 28*f^2 + 9)/((3)^(1)*(3*e^2 - 4*e*f - 4*f^2 + 
    3)^(2))
];

phi3 := map<A2 -> X_3 | param3>;
assert IsInvertible(phi3);
print "* The third parametrisation A2 -> X_3 is birational\n";

/********************************************************************************
   FINAL PARAMETRISATION
********************************************************************************/
// At this point F_8 factors into a product of quadratics, 2 of which have the
// same discriminant up to squares, we first adjoin the squareroot of the
// discriminant of the original quadratic factor
A3<e,f,x> := AffineSpace(Rationals(), 3);
A2<u,v> := AffineSpace(Rationals(), 2);

// The surface x^2 - g*h
eqn := x^2 - (4*f + 3)*(36*e^2*f + 27*e^2 + 48*e*f^2 - 108*e*f + 16*f^3 
      - 84*f^2 + 36*f + 27);
X_4 := Surface(A3, eqn);
print "* The map X_4 -> X_3 has degree 2";

// Fourth parametrisation
param4 := [ 
  (u^2*v + u^2 + u*v^2 - 12*u*v - u + 16*v)/(2*(v - 1)*(u - 4)*(u - v - 1)), 
  3*u/(4*(u - 4)), 
  18*(u - 2)*(u - v^2 - 1)/((v - 1)*(u - 4)*(u - v - 1)) 
];

phi4 := map<A2 -> X_4 | param4>;
assert IsInvertible(phi4);
print "* The fourth parametrisation A2 -> X_4 is birational\n";


/********************************************************************************
   THE GENERIC CURVE OVER H_12(2)
********************************************************************************/
K<u,v> := FunctionField(Rationals(), 2);

param4 := [ 
  (u^2*v + u^2 + u*v^2 - 12*u*v - u + 16*v)/(2*(v - 1)*(u - 4)*(u - v - 1)), 
  3*u/(4*(u - 4)), 
  18*(u - 2)*(u - v^2 - 1)/((v - 1)*(u - 4)*(u - v - 1)) 
];
e,f,_ := Explode(param4);

param3 := [
  (-1/4*e^3 + 5/6*e^2*f + e*f^2 - 1/4*e + 2/9*f^3 - 1/6*f)/(e^2*f 
     - 4/3*e*f^2 - 4/3*f^3 + f),
  (2/3*e*f + 4/9*f^2)/(e^2 - 4/3*e*f - 4/3*f^2 + 1),
  (3*e + 2*f)*(9*e^2 - 36*e*f - 28*f^2 + 9)/((3)^(1)*(3*e^2 - 4*e*f - 4*f^2 + 
    3)^(2))
];
c,d,_ := Explode(param3);

param2 := [
  (8/3*c*d^2 + 16/9*d^3)/(c^2*d + 1/6*c + 4/3*d^3),
  (-c^2*d - 4/3*c*d^2 - 1/6*c + 4/3*d^3 - 2/9*d)/(c^2*d + 1/6*c + 
        4/3*d^3),
  (2)^(6)*(d)^(2)*(3*c + 2*d)*(6*c*d - 12*d^2 + 1)/((3)^(2)*(6*c^2*d + c + 
      8*d^3)^(2))
];
a,b,_ := Explode(param2);

param1 := [
  (a^3 - 2*a^2 + b^2*a)/2,
  b,
  a^4 - 3*a^3 + a^2*b^2 + 2*a^2 - a*b^2
];
g,h := Explode(param1);

////////////////////
// The Weierstrass equation from Thm A.2
f_12 := RecallWeierstrass(12, [u,v]);

// Get the normalised Igusa--Clebsch invariants from the curve y^2 = f_8(x)
// and from Elkies and Kumar
IC := IgusaClebschInvariants(HyperellipticCurve(f_12));
IC := [IC[2]/IC[1]^2, IC[3]/IC[1]^3, IC[4]/IC[1]^5];

IC_EK := GetIgusaClebsch(12 : vars:=[g,h]);
IC_EK := [IC_EK[2]/IC_EK[1]^2, IC_EK[3]/IC_EK[1]^3, IC_EK[4]/IC_EK[1]^5];

assert IC eq IC_EK;

////////////////////
print "* We know that the cover X_4 -> H_12 has degree 3*2*2*2 = 24 \n"
      cat "    thus it remains to check that f_12 splits completely over QQ(S_5)\n"
      cat "    to show that X_5 is birational to H_12(2)\n";

assert Degree(f_12) eq 5;
assert #Roots(f_12) eq 3;
assert exists(quadratic_factor){fact[1] : fact in Factorisation(f_12) | 
                                Degree(fact[1]) eq 2};
quadratic_disc := Discriminant(quadratic_factor);

// equation of the form w^2 - disc = 0
humb_eqn_disc := -RecallEquationHilbert(12: vars:=[u,v,0,0])[1];

assert IsSquare(quadratic_disc*humb_eqn_disc);
print "* The polynomial F_D splits completely over QQ(S_12) as required\n";


/********************************************************************************
   THE FINAL DOUBLE COVER Y_12(2) -> H_12(2)
********************************************************************************/

print "* Finally note that Elkies--Kumar record the lambda_D(g,h) so that the \n"
      cat "    Y_12(1) -> H_12(1) is given by z^2 = lambda_12(g,h) we simply \n"
      cat "    check that lambda_12(g,h) is equal to our polynomial, up to \n"
      cat "    squares in QQ(S_12)\n";

lambda := GetLambda_D(12 : vars:=[g,h]);

// equation of form z^2 - ...
eqn_rhs := -RecallEquationHilbert(12 : vars:=[u,v,0,0])[2]; 

assert IsSquare(lambda * eqn_rhs);
print "* And that proves that the double cover is correct for Y_12(2) -> H_12(2)";

