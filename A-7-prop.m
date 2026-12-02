load "equations.m";

K<g,h> := FunctionField(Rationals(), 2);
P<x> := PolynomialRing(K);

/********************************************************************************
   CASES EXCEPT D=17
********************************************************************************/

for D in [5,8,12,13,17] do
  printf "\nThe case D = %o\n-----------------\n", D;

  ss := GetSatake(D : vars:=[g,h]);

  G_D := P!(SatakeSextic(ss));
  F_D := P!(RecallF_D(D : vars:=[g,h]));

  // Replace F and G by their factorisations
  G_D := Factorisation(G_D);
  F_D := Factorisation(F_D);

  // Note factors have multiplicity 1
  assert forall{f : f in G_D | f[2] eq 1};
  assert forall{f : f in F_D | f[2] eq 1};

  // So forget the exponents
  G_D := [f[1] : f in G_D];
  F_D := [f[1] : f in F_D];

  printf "  * The degrees of the factors of G_%o are %o\n", D, [Degree(f) : f in G_D];
  printf "  * The degrees of the factors of F_%o are %o\n", D, [Degree(f) : f in F_D];

  // Check there is a unique factor of each degree
  assert #G_D eq #{Degree(f) : f in G_D};
  assert #F_D eq #{Degree(f) : f in F_D};
  print "  * Since there is a unique factor of each degree, we need only\n"
        cat "    check that those of degree >=1 define isomorphic algebras";

  // Happy to forget degree 1 stuff
  G_D := [f : f in G_D | Degree(f) ne 1];
  F_D := [f : f in F_D | Degree(f) ne 1];

  for g in G_D do
    assert exists(f){f : f in F_D | Degree(f) eq Degree(g)};
    // Make the rings QQ(g,h)[x]/f
    L_f := quo<P | f>;
    
    // Since the polynomials are irreducible it suffices to check that f has roots
    // in L_f
    assert #Roots(g, L_f) ge 1;
    
    printf "  * The factors of degree %o define isomorphic fields\n", Degree(g);
  end for;

  print "  * The claim follows";

end for;
