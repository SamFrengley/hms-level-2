load "equations.m";

D := 5;

/********************************************************************************
   FIRST PARAMETRISATION (MESTRE, WILSON)
********************************************************************************/
K<a,b> := FunctionField(Rationals(), 2);
P<x> := PolynomialRing(K);

// Mestre and Wilson's model for the degree 12 cover of H_5(1).
// Forgetful map due to Cowan--Martin.
param1 := [
  2*(3*a^3 - 8*a^2 - 5*a*b - b^2 - 3*a)/(3*(a^2 - 5*a - 2*b + 1)^2),
  -a^2*(4*a^5 - 4*a^4 - 24*a^3*b - a^2*b^2 - 40*a^3 + 34*a^2*b + 30*a*b^2 
           + 4*b^3 + 91*a^2 + 14*a*b - b^2 - 4*a)/(2*(a^2 - 5*a - 2*b + 1)^5)
];

// Recall our polynomial F_D from Proposition A.6.
F_D := RecallF_D(D : vars:=param1);

// Mestre and Wilson's quintic polynomial (the Weierstrass equation of a 
// universal curve y^2 = f(x) )
f := P!RecallWeierstrassYw(5 : vars:=[a,b]);
facts := Factorisation(f);
assert #facts eq 2;
assert Degree(facts[1][1]) eq 1;
assert Degree(facts[2][1]) eq 5;

print "* Santity check, the quintic of Mestre and Wilson defines the same \n"
      cat "   field as the polynomial from Prop A.6.";

assert IsIrreducible(facts[2][1]); // the degree 5 factor
assert IsIrreducible(F_D);

// Do a Mobius transformation to F_D to make the next calculation faster. 
F_new := F_D^DiagonalMatrix(K, [1, (a^2 - 5*a - 2*b + 1)^2/a]);
         
L := quo<P | facts[2][1]>;
assert #Roots(F_new, L) eq 1;
print "     PASSED\n";

/********************************************************************************
   SECOND PARAMETRISATION
********************************************************************************/

A3<a,b,x> := AffineSpace(Rationals(), 3);
A2<c,d> := AffineSpace(Rationals(), 2);

// Mestre and Wilson quintic polynomial
f := x^5  + (a - 3)*x^4 + (-a + b + 3)*x^3 + (a^2 - a - 2*b - 1)*x^2 + b*x + a;

// The surface parametrising 2 rational Weierstrass points
X_2 := Surface(A3, f);
                       
print "* The surface X_2 is a degree 5 cover of Mestre--Wilson";

param2 := [
  c,
  (-c^2*d^2 - c*d^4 + c*d^3 + c*d^2 - c - d^5 + 3*d^4 - 3*d^3 + d^2)/(d^3 - 
        2*d^2 + d),
  d
];

phi2 := map<A2 -> X_2 | param2>;
assert IsInvertible(phi2);

print "* The provide map parametrises X_2\n";


/********************************************************************************
   THIRD PARAMETRISATION
********************************************************************************/

// We know that H_5(2) -> H_5(1) is an S_5 cover so the degree should be 120. 
// At the moment we have reached 60, so we know that the polynomial f(x) needs
// to split into a product of 2 quadratics and a linear term (or 3 linear one 
// quadratic) and the quadratics must have the same discriminant up to squares

K<c,d> := FunctionField(Rationals(), 2);
P<x> := PolynomialRing(K);

param2 := [
  c,
  (-c^2*d^2 - c*d^4 + c*d^3 + c*d^2 - c - d^5 + 3*d^4 - 3*d^3 + d^2)/(d^3 - 
        2*d^2 + d),
  d
];

a,b,_ := Explode(param2);

// The base change of f to QQ(X_2)
f := x^5  + (a - 3)*x^4 + (-a + b + 3)*x^3 + (a^2 - a - 2*b - 1)*x^2 + b*x + a;

assert {* Degree(fact[1]) : fact in Factorisation(f) *} eq {* 1, 2, 2 *};
print "* The factors of f(x) over QQ(X_2) have degrees 1, 2, and 2";
        
deg2_facts := [fact[1] : fact in Factorisation(f) | Degree(fact[1]) eq 2];
assert IsSquare(Discriminant(deg2_facts[1]) * Discriminant(deg2_facts[2]));
print "* The degree 2 factors of f(x) over QQ(X_2) have the same discriminant";

D := d*(c^2*d + 2*c*d^2 - 6*c*d + 4*c + d^3 - 2*d^2 + d);
assert IsSquare(Discriminant(deg2_facts[1]) * D);

////////////////////
// Define the surface X_3 which is birational to Y_2(2)
A3<c,d,x> := AffineSpace(Rationals(), 3);
A2<u,v> := AffineSpace(Rationals(), 2);

D := d*(c^2*d + 2*c*d^2 - 6*c*d + 4*c + d^3 - 2*d^2 + d);
X_3 := Surface(A3, x^2 - D);

param3 := [
  (u*v - v^2)/(u^3 - 2*u^2 + u*v + u - v),
  -1/(u - 1),
  (u^3 - 2*u^2*v - u^2 + 2*u*v - v^2)/(u^4 - 3*u^3 + u^2*v + 3*u^2 - 2*u*v - 
    u + v)
];

phi3 := map<A2 -> X_3 | param3>;
assert IsInvertible(phi3);

print "* The provided map parametrises X_3\n";


/********************************************************************************
   FINAL CHECK
********************************************************************************/
K<u,v> := FunctionField(Rationals(), 2);
_<x> := PolynomialRing(K);

// Recall the forgetful map to the (a,b) plane
param3 := [
  (u*v - v^2)/(u^3 - 2*u^2 + u*v + u - v),
  -1/(u - 1),
  (u^3 - 2*u^2*v - u^2 + 2*u*v - v^2)/(u^4 - 3*u^3 + u^2*v + 3*u^2 - 2*u*v -
    u + v)
];
c,d,_ := Explode(param3);

param2 := [
  c,
  (-c^2*d^2 - c*d^4 + c*d^3 + c*d^2 - c - d^5 + 3*d^4 - 3*d^3 + d^2)/(d^3 - 
        2*d^2 + d),
  d
];
a,b,_ := Explode(param2);

////////////////////
// The base change of f to QQ(X_3) = QQ(Y_5(2))
f := RecallWeierstrassYw(5 : vars:=[a,b]);

// The Weierstrass equation from the article
fD := RecallWeierstrass(5, [u,v]);

////////////////////
// Now check that the curves are isomorphic (up to a quadratic twist)
C := HyperellipticCurve(f);
CD := HyperellipticCurve(fD);

assert G2Invariants(C) eq G2Invariants(CD);

print "* The curve from Theorem A.2 is the generic curve over Y_5(2)";
