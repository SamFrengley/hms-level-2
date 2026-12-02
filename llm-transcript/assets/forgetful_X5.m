/*
Exact rational forgetful map X_5 --> A^2_(a,b).

INPUT: u,v,w,z in one characteristic-zero field, satisfying the two
       equations in the question. The function is defined on the open
       set u*v*(v+1)*T*xi_prime(w) != 0.
OUTPUT: [a,b], in the exact sextic-plane coordinates used by param0.

No roots, factorization, extension fields, resultants or matrix inversion
are used in this evaluation. One of the six conjugate embeddings is fixed
by these formulas.

The two compositions with param0 were checked as polynomial identities
in a six-dimensional algebra over Q(u,v). See verify_forgetful_X5.py.
The Magma wrapper itself has not been run in a Magma interpreter here.
*/

ForgetfulX5ToAB := function(u,v,w,z)
    s := v + 1;
    t := v - 1;
    A := u + s;
    L := u - s;
    T := L*(u^2 - t^2);
    R := u*s + v^2 + 1;
    J := A*(3*w^2 - 2*s*w - u*s + v);
    assert u*v*s*T*J ne 0;
    assert A*(w^3 - s*w^2 - (u*s - v)*w) + u*s*R eq 0;
    d := z/J;
    assert d^2 eq -3*w^2 + 2*s*w + s^2 + 4*(u*s - v);
    Delta := u^2 - s^2;

    // a = (P(w) + v*Q(w)*d)/(4*u^2*v^2*s^2*T).
    P0 := (2*v^2*s^2)*u^7
        + (s*(3*v^4 - 2*v^3 + 3*v^2 + 4*v + 2))*u^6
        + (-3*v^6 - 12*v^5 - 16*v^4 - 18*v^3 - 5*v^2 + 4*v + 2)*u^5
        + (-t*s*(3*v^2 + 3*v + 2)*(2*v^3 - 3*v - 2))*u^4
        + (2*s^3*(4*v^4 - 5*v^3 - v^2 + 2*v - 2))*u^3
        + (t*s^2*(3*v^6 + 2*v^5 - 8*v^4 - 10*v^3 - v^2 - 4*v - 2))*u^2
        + (t^2*s^2*(v^6 + 6*v^4 + 10*v^3 + 9*v^2 + 4*v + 2))*u
        + (v^2*t^4*s^3);

    P1 := (2*s*(v + 2)*(v^2 - v - 1))*u^6
        + (2*(v^5 + 2*v^4 + v^3 - 3*v - 2))*u^5
        + (-s*(4*v^5 + 3*v^4 - 3*v^3 - 12*v - 8))*u^4
        + (-4*t*s^3*(v^3 - v + 2))*u^3
        + (2*s^2*(v^6 - v^5 + v^4 + 2*v^3 - 2*v^2 - v - 2))*u^2
        + (2*t*s^2*(v^6 + v^5 - 3*v^4 - 3*v^3 - 3*v^2 + v + 2))*u
        + (v^2*t^2*s^3*(v^2 + 3*v + 4));

    P2 := (-u - v - 1)*(
        (s*(v^2 - 2*v - 2))*u^5
        + (-2*v*(2*v^2 - v - 2))*u^4
        + (-s*(2*v^4 - 5*v^3 + v^2 - 4))*u^3
        + (v*s^3*(3*v - 4))*u^2
        + (t*s^2*(v^4 - 3*v^3 - 2*v^2 - 2*v + 2))*u
        + (v^2*t^2*s^2*(v + 3))
    );

    Q0 := (-1)*(
        (t*s*(v + 2))*u^6
        + (v^4 - v^3 - 7*v^2 - 7*v - 4)*u^5
        + (-t*s*(v + 2)*(2*v^2 + 2*v + 1))*u^4
        + (-2*s^2*(v^4 - 2*v^3 - v^2 + v - 3))*u^3
        + (v*s^2*(v^4 + 2*v^3 - 6*v - 1))*u^2
        + (t^2*s^2*(v^4 + v^3 + v^2 + v - 2))*u
        + (-v*t^3*s^3)
    );

    Q1 := (-u - v - 1)*(
        (s*(v + 2))*u^5
        + (-2*v)*u^4
        + (-s*(v + 2)*(2*v^2 - v + 1))*u^3
        + (-(v - 2)*s^3)*u^2
        + (v*t*s^2*(v^2 + v + 2))*u
        + (t^2*s^2*(v^2 - 3*v - 2))
    );

    Q2 := ((2*v - 2)*A)*(
        (1)*u^4
        + (-v - 1)*u^3
        + (-2*s^2)*u^2
        + (s^3)*u
        + (t^2*s^2)
    );

    // b = (v*B(w) + C(w)*d)/(4*u*v*s*T).
    B0 := (2*u*v + 2*u + 4*v^2 + 5*v + 3)*Delta^2
        + (4*s*(u*v^2 + 2*u*v + 2*u + v^3 + 5*v^2 + 3*v + 1))*Delta
        + (4*v*s*(3*u*v^2 + 5*u*v + 4*u + 3*v^3 + 6*v^2 + 5*v + 2));

    B1 := (-v - 2)*Delta^2
        + (4*v*(u - 2*v - 2))*Delta
        + (4*v*s*L);

    B2 := (-3)*Delta^2
        + (-4*s*(u + v + 2))*Delta
        + (-12*v*s*A);

    C0 := (-(v + 2)*(2*v + 1))*Delta^2
        + (-2*s*(u*v^2 + u*v + u + v^3 + 6*v^2 + 8*v + 1))*Delta
        + (-4*v*s*(u*v^2 + 2*u*v + 2*u + v^3 + 5*v^2 + 6*v + 2));

    C1 := (v + 2)*Delta^2
        + (4*s*(u + 2*v + 1))*Delta
        + (4*v*s*(v + 2)*A);

    C2 := (2*t*A)*Delta;

    a := (P0 + P1*w + P2*w^2 + v*(Q0 + Q1*w + Q2*w^2)*d)
         /(4*u^2*v^2*s^2*T);
    b := (v*(B0 + B1*w + B2*w^2) + (C0 + C1*w + C2*w^2)*d)
         /(4*u*v*s*T);
    return [a,b];
end function;

X5SourceGH := function(u,v)
    s := v + 1;
    A := u + s;
    T := (u-s)*(u^2-(v-1)^2);
    R := u*s + v^2 + 1;
    return [s^2*T/(2*A*R^2), -16*u^2*v^2/(T*A*R)];
end function;

X5Param0 := function(a,b)
    B := b^2 + 2*b + 2;
    H := a^3 + (-2*b^2 + 5*b + 8)*a^2
       + (-8*b^3 - 2*b^2 + 30*b + 22)*a
       - 8*b^4 - 16*b^3 + 14*b^2 + 42*b + 16;
    N := a^4 + (-2*b^2 + 8*b + 12)*a^3
       + (-14*b^3 - 18*b^2 + 28*b + 8)*a^2
       + (16*b^4 + 20*b^2 - 32*b - 72)*a
       - 32*b^3 + 16*b^2 + 92;
    M := a^3 + (-4*b^2 + b + 4)*a^2
       + (4*b^4 - b^2 + 16*b + 8)*a
       - 4*b^5 - 12*b^4 - 17*b^3 + 28*b^2 + 56*b + 32;
    return [-2*B*N/H^2, 2*M/H];
end function;

/*
Usage, in the function field of your X_5:

    ab := ForgetfulX5ToAB(u,v,w,z);
    a := ab[1];
    b := ab[2];
    assert X5Param0(a,b) eq X5SourceGH(u,v);

The last assertion is optional: it rechecks the full composition in your
field, which can be more expensive than evaluating the map itself.
*/
