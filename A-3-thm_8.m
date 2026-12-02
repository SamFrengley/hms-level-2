load "equations.m";

D := 8;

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
factor := x^4 + 2*x^3 + (2*g + 1)*x^2 - g*h;

assert Degree(F_D) eq 6;
assert Degree(F_D div factor) eq 2;

resolvent := ResolventCubic(factor);
assert resolvent eq x^3 + (-2*g - 1)*x^2 + 4*g*h*x - 8*g^2*h;

/********************************************************************************
   FIRST PARAMETRISATION
********************************************************************************/

A3<g,h,x> := AffineSpace(Rationals(), 3);
A2<a,b> := AffineSpace(Rationals(), 2);

// Make the resolvent cubic of the quartic `factor`
resolvent := x^3 + (-2*g - 1)*x^2 + 4*g*h*x - 8*g^2*h;

// The surface
X_1 := Surface(A3, resolvent);
print "* The map X_1 -> H_8 has degree 3";

// First parametrisation
param1 := [
    -1/4*b/(a - b - 1),
    (1/4*a*b^2 + a*b + a - 1/4*b^3 - b^2 - b)/(a*b - b^2 - b),
    (-1/2*b - 1)/(a - b - 1)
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
eqn := x^2 - (a - b - 1)*(a + b^2 + b);
X_2 := Surface(A3, eqn);
print "* The map X_2 -> X_1 has degree 2";

// Second parametrisation
param2 := [
  (1/2*c^2 + 1/2*d^3 + d^2 + 1/2*d)/(c + 1/2*d^2 - 1/2),
  d,
  (1/2*c^2 + 1/2*c*d^2 - 1/2*c - 1/2*d^3 - d^2 - 1/2*d)/(c + 1/2*d^2 - 1/2)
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
eqn := x^2 + (2*c + d^2 - 1);
X_3 := Surface(A3, eqn);
print "* The map X_3 -> X_2 has degree 2";

// Third parametrisation
param3 := [
  (-2*e^2 + 2*e)/(f^2 + 1),
  (-2*e*f + 2*f)/(f^2 + 1),
  (2*e + f^2 - 1)/(f^2 + 1)
];

phi3 := map<A2 -> X_3 | param3>;
assert IsInvertible(phi3);
print "* The second parametrisation A2 -> X_3 is birational\n";


/********************************************************************************
   FOURTH PARAMETRISATION
********************************************************************************/
// At this point F_8 factors into a product of quadratics, 2 of which have the 
// same discriminant up to squares, we first adjoin the squareroot of the 
// discriminant of the original quadratic factor (i.e., g*h)
A3<e,f,x> := AffineSpace(Rationals(), 3);
A2<p,q> := AffineSpace(Rationals(), 2);

// The surface x^2 - g*h
eqn := x^2 - (e - f - 1)*(e^2 - e*f + f^2 + f)*(e - 1);
X_4 := Surface(A3, eqn);
print "* The map X_4 -> X_3 has degree 2";

// Fourth parametrisation
param4 := [
  (q - 1)*(p^2 + 2*p*q + q^2 + 1)*(p^2*q^2 - p^2*q + 2*p*q^3 + 2*p*q + q^4 + 
    2*q^2 + 1)/((p*q - p + q^2 + 1)*(p*q + p + q^2 + 1)*(p^2*q - p^2 
    + 2*p*q^2 + q^3 + q)),
  -(2*p*q + q^2 + 1)/((p^2*q - p^2 + 2*p*q^2 + q^3 + q)),
  -(q - 1)^(2)*(p)*(p*q + q^2 + 1)*(p^2 + 2*p*q + q^2 + 1)*(p^4*q^2 - 2*p^4*q + 
    p^4 + 4*p^3*q^3 - 4*p^3*q^2 + 6*p^2*q^4 - 2*p^2*q^3 + 6*p^2*q^2 - 2*p^2*q + 
    4*p*q^5 + 8*p*q^3 + 4*p*q + q^6 + 3*q^4 + 3*q^2 + 1)/((p*q - p + q^2 + 
    1)^(2)*(p*q + p + q^2 + 1)^(2)*(p^2*q - p^2 + 2*p*q^2 + q^3 + q)^(2))
];

phi4 := map<A2 -> X_4 | param4>;
assert IsInvertible(phi4);
print "* The second parametrisation A2 -> X_4 is birational\n";


/********************************************************************************
   FINAL PARAMETRISATION
********************************************************************************/

A3<p,q,x> := AffineSpace(Rationals(), 3);
A2<u,v> := AffineSpace(Rationals(), 2);

// The surface
eqn := x^2 - (p^2 + 2*p*q + q^2 + 1);
X_5 := Surface(A3, eqn);
print "* The map X_5 -> X_3 has degree 2";

// Final parametrisation
param5 := [
    (-u^4 - u^3 + u^2*v - u^2 - u + v)/(u^3*v - u^3 - u^2 - u*v + u + 1),
    (u^2 + u + v)/(u*v - u - 1),
    (-u^2 - 1)/(u^2 - 1)
];

phi5 := map<A2 -> X_5 | param5>;
assert IsInvertible(phi5);
print "* The second parametrisation A2 -> X_5 is birational\n";

/********************************************************************************
   DEGREE CHECK FOR THE COVER H_8(2) -> H_8
********************************************************************************/
K<u,v> := FunctionField(Rationals(), 2);

print "* We know that the cover X_5 -> H_8 has degree 3*2*2*2*2 = 48 \n"
      cat "    thus it remains to check that F_8 splits completely to show\n"
      cat "    that X_5 is birational to H_8(2)\n";

// Recall parametrisations
param5 := [
    (-u^4 - u^3 + u^2*v - u^2 - u + v)/(u^3*v - u^3 - u^2 - u*v + u + 1),
    (u^2 + u + v)/(u*v - u - 1),
    (-u^2 - 1)/(u^2 - 1)
];
p,q,_ := Explode(param5);

param4 := [
  (q - 1)*(p^2 + 2*p*q + q^2 + 1)*(p^2*q^2 - p^2*q + 2*p*q^3 + 2*p*q + q^4 +
    2*q^2 + 1)/((p*q - p + q^2 + 1)*(p*q + p + q^2 + 1)*(p^2*q - p^2
    + 2*p*q^2 + q^3 + q)),
  -(2*p*q + q^2 + 1)/((p^2*q - p^2 + 2*p*q^2 + q^3 + q)),
  -(q - 1)^(2)*(p)*(p*q + q^2 + 1)*(p^2 + 2*p*q + q^2 + 1)*(p^4*q^2 - 2*p^4*q +
    p^4 + 4*p^3*q^3 - 4*p^3*q^2 + 6*p^2*q^4 - 2*p^2*q^3 + 6*p^2*q^2 - 2*p^2*q +
    4*p*q^5 + 8*p*q^3 + 4*p*q + q^6 + 3*q^4 + 3*q^2 + 1)/((p*q - p + q^2 +
    1)^(2)*(p*q + p + q^2 + 1)^(2)*(p^2*q - p^2 + 2*p*q^2 + q^3 + q)^(2))
];
e,f,_ := Explode(param4);

param3 := [
  (-2*e^2 + 2*e)/(f^2 + 1),
  (-2*e*f + 2*f)/(f^2 + 1),
  (2*e + f^2 - 1)/(f^2 + 1)
];
c,d,_ := Explode(param3);

param2 := [
  (1/2*c^2 + 1/2*d^3 + d^2 + 1/2*d)/(c + 1/2*d^2 - 1/2),
  d,
  (1/2*c^2 + 1/2*c*d^2 - 1/2*c - 1/2*d^3 - d^2 - 1/2*d)/(c + 1/2*d^2 - 1/2)
];
a,b,_ := Explode(param2);

param1 := [
    -1/4*b/(a - b - 1),
    (1/4*a*b^2 + a*b + a - 1/4*b^3 - b^2 - b)/(a*b - b^2 - b),
    (-1/2*b - 1)/(a - b - 1)
];
g,h := Explode(param1);

////////////////////
// Check that the polynomial F_8 factors completely. 
F_D := RecallF_D(D : vars:=[g,h]);
assert #Roots(F_D) eq 6;

print "* The polynomial F_D splits completely over QQ(X_5) as required\n";

/********************************************************************************
   THE GENERIC CURVE OVER H_8(2)
********************************************************************************/

// The Weierstrass equation from Thm A.2
f_8 := RecallWeierstrass(8, [u,v]);

// Get the normalised Igusa--Clebsch invariants from the curve y^2 = f_8(x)
// and from Elkies and Kumar
IC := IgusaClebschInvariants(HyperellipticCurve(f_8));
IC := [IC[2]/IC[1]^2, IC[3]/IC[1]^3, IC[4]/IC[1]^5];

IC_EK := GetIgusaClebsch(8 : vars:=[g,h]);
IC_EK := [IC_EK[2]/IC_EK[1]^2, IC_EK[3]/IC_EK[1]^3, IC_EK[4]/IC_EK[1]^5];

assert IC eq IC_EK;

/********************************************************************************
   THE FINAL DOUBLE COVER Y_8(2) -> H_8(2)
********************************************************************************/

print "* Finally note that Elkies--Kumar record the lambda_D(g,h) so that the \n"
      cat "    Y_8(1) -> H_8(1) is given by z^2 = lambda_8(g,h) we simply \n"
      cat "    check that lambda_8(g,h) is equal to our polynomial, up to \n"
      cat "    squares in QQ(X_5)\n";


lambda_8 := GetLambda_D(8 : vars:=[g,h]);
eqn_rhs := -RecallEquationHilbert(8 : vars:=[u,v,0])[1]; // equation of form z^2 - ...
assert IsSquare(lambda_8 * eqn_rhs);

print "* And that proves that the double cover is correct for Y_8(2) -> H_8(2)";

