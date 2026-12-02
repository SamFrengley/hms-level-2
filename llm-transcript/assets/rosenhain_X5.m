/*
Rosenhain invariants for the quintic in the question, pulled to Q(X_5).

Input: u,v,w,z in a common characteristic-zero field, satisfying
    xi(w) = 0, z^2 = D(u,v).
Output: one explicitly ordered Rosenhain triple [lambda_1,lambda_2,lambda_3].

The coordinates a,b on the degree-six cover do NOT have to be computed.
All six embeddings of that cover give the same geometric genus-two moduli
point. This routine returns branch invariants; it does not discard or
compute the quadratic-twist scalar of the original equation y^2=f(x).

No root finding or factorization is used. Assertions also test the input
relations and the generic open conditions used by this formula.
*/

RosenhainX5 := function(u,v,w,z)
    A := u + v + 1;
    R := u*(v + 1) + v^2 + 1;
    B := u*(v + 1) - v;

    assert A*u*v*(v + 1)*w ne 0;
    assert A*(w^3 - (v + 1)*w^2 - B*w)
               + u*(v + 1)*R eq 0;

    J := A*(3*w^2 - 2*(v + 1)*w - B); // xi'(w)
    assert J ne 0;
    d := z/J;
    S := v + 1 - w;
    E := w^2 - (v + 1)*w - B;
    assert d^2 eq S^2 - 4*E;

    tau := A*w/(2*u*(v + 1));
    k1 := -R - 2;
    k2 := -R/v - 2*v;
    k3 := R/w + 2*w;
    k4 := (1 - tau)*S + (1 + tau)*d;
    k5 := (1 - tau)*S - (1 + tau)*d;

    t12 := k1 + k2;  t13 := k1 + k3;
    t14 := k1 + k4;  t15 := k1 + k5;
    t23 := k2 + k3;  t24 := k2 + k4;
    t25 := k2 + k5;  t35 := k3 + k5;
    t45 := k4 + k5;
    assert t12*t13*t24 ne 0;

    lambda1 := (t12*t13 + t14*t15 + t23*t45)/(2*t12*t13);
    lambda2 := (t13*t24 + t25*t45 - t15*t35)/(2*t13*t24);
    lambda3 := (t12*t24 - t14*t35 - t25*t23)/(2*t12*t24);

    // Useful independent simplification of the first coordinate.
    assert lambda1 eq
        v*w*(u + v - 1)^2/((w - 1)*A*(R - 2*w));

    return [lambda1,lambda2,lambda3];
end function;

/*
Usage, after constructing your function field L and its u,v,w,z:

    lambda := RosenhainX5(u,v,w,z);
    P<X> := PolynomialRing(Parent(lambda[1]));
    rosenhain_polynomial := X*(X-1)*&*[X-t : t in lambda];

The equation Y^2=rosenhain_polynomial has the required Rosenhain invariants.
An isomorphism of the original double cover over L may retain a scalar
quadratic twist. Rosenhain invariants do not record that scalar.
*/
