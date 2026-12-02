load "equations.m";

/********************************************************************************
  CHECK AGAINST GRUENEWALD EQUATIONS
********************************************************************************/
A2<u,v> := AffineSpace(Rationals(), 2);
K := FieldOfFractions(CoordinateRing(A2));
A3<e1,e2,e3> := AffineSpace(Rationals(), 3);

// Degree 5 case
H5 := Surface(A3, GruenewaldHumbertEquation(5, [e1,e2,e3]));

f_5 := RecallWeierstrass(5, [K | u,v]);
e_1,e_2,e_3 := Explode([r[1] : r in Roots(f_5) | r[1] notin [0,1]]);

// to get the correct component one has to reorder the e_i
phi := map<A2 -> H5 | [e_2, e_3, e_1]>;
assert IsInvertible(phi);

// Degree 8 case
H8 := Surface(A3, GruenewaldHumbertEquation(8, [e1,e2,e3]));
f_8 := RecallWeierstrass(8, [K | u,v]);
e_1,e_2,e_3 := Explode([r[1] : r in Roots(f_8) | r[1] notin [0,1]]);

// to get the correct component one has to replace the e_i with e_i / (e_i - 1)
phi := map<A2 -> H8 | [
            e_1 / (e_1 - 1), 
            e_2 / (e_2 - 1), 
            e_3 / (e_3 - 1)
          ]>;
assert IsInvertible(phi);
