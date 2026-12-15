// Quick tests for the rings of Witt vectors (rngwitt.m).
// Run from this directory with:  magma -b testring.m
// Prints "All tests passed." (or stops at the first failing assert).

AttachSpec("witt.spec");

SetAssertions(true);

// true if f() raises an error
function Fails(f)
    try
        _:=f();
    catch e
        return true;
    end try;
    return false;
end function;

for p in [2,3,5] do
    printf "p = %o\n", p;
    n:=3;

    // ///////////////////////////////////////////////////////
    // finite fields: compare with MAGMA's own WittRing and with
    // the functions on sequences
    F<a>:=GF(p,3);
    B:=WittRing(F, n+1); // MAGMA's (length n+1)
    for c in [1,2,3] do
        W:=WittVectorRing(F, n : choice:=c);
        assert Length(W) eq n+1 and BaseRing(W) eq F;
        assert Characteristic(W) eq p^(n+1);
        v:=[ a^(3*i+1) : i in [0..n] ];
        w:=[ a^(5*i+2) + 1 : i in [0..n] ];
        x:=W!v; y:=W!w;
        bv:=B!v; bw:=B!w;
        assert Eltseq(x+y) eq Eltseq(bv+bw);
        assert Eltseq(x*y) eq Eltseq(bv*bw);
        assert Eltseq(x-y) eq Eltseq(bv-bw);
        assert Eltseq(-x) eq Eltseq(-bv);
        assert Eltseq(x^7) eq Eltseq(bv^7);
        assert Eltseq(x+y) eq WittSum(v,w);
        assert Eltseq(x*y) eq WittProd(v,w);
        assert Eltseq(x/y) eq WittDiv(v,w);
        assert Eltseq(x^-2) eq WittPower(WittInv(v),2);
        assert x*Inverse(x) eq 1;
        assert x/x eq One(W);
        assert x - x eq Zero(W) and IsZero(x - x);
        // integers
        assert W!(p+1) + W!(-1) eq W!p;
        assert 2*x eq x + x;
        assert x + 1 eq x + One(W);
        assert Eltseq(W!17) eq IntToWitt(17,p,n);
        // Teichmuller lift
        assert Eltseq(W!a) eq [ a ] cat [ F!0 : i in [1..n] ];
        assert [ WittCoordinate(x, i) : i in [0..n] ] eq v;
        assert Fails(func< | WittCoordinate(x, -1) >);
        assert Fails(func< | WittCoordinate(x, n+1) >);
        assert (W!a)*(W!(a^2)) eq W!(a^3);
    end for;

    // ///////////////////////////////////////////////////////
    // polynomial rings: compare with the functions on sequences
    R:=PolynomialRing(GF(p), 2*n+2);
    X:=[ R.i : i in [1..(n+1)] ];
    Y:=[ R.i : i in [(n+2)..(2*n+2)] ];
    for c in [1,2,3] do
        W:=WittVectorRing(R, n : choice:=c);
        x:=W!X; y:=W!Y;
        assert Eltseq(x+y) eq WittSum(X,Y);
        assert Eltseq(x*y) eq WittProd(X,Y);
        assert Eltseq(x-y) eq WittDiff(X,Y);
        assert Eltseq(-x) eq WittNeg(X);
        assert Eltseq(x^3) eq WittPower(X,3);
        assert x^0 eq 1 and x^1 eq x;
        // the tables are computed once and kept
        if c eq 1 then
            assert assigned W`Pols and #W`Pols eq n;
        else
            assert assigned W`BinTab and #W`BinTab eq n;
        end if;
        // not invertible in R
        assert Fails(func< | Inverse(x) >);
        assert Fails(func< | x/y >);
    end for;

    // ///////////////////////////////////////////////////////
    // rational function fields: inverses and quotients
    K<s,t>:=RationalFunctionField(GF(p),2);
    U:=WittVectorRing(K, 2);
    V:=[ s, t, s+t ];
    Wv:=[ t, s^2, s-1 ];
    z:=U!V; w:=U!Wv;
    assert Eltseq(Inverse(z)) eq WittInv(V);
    assert Eltseq(z/w) eq WittDiv(V,Wv);
    assert z*Inverse(z) eq 1;
    assert z^-3 eq Inverse(z^3);

    // ///////////////////////////////////////////////////////
    // Greenberg transform
    Z<XX,YY>:=PolynomialRing(Integers(), 2);
    f:=XX^2*YY + 3*XX - 2;
    assert GT(f, z, w) eq z^2*w + 3*z - 2;
    // (length 3, since length 4 is slow for p = 5; compared as strings,
    // since each GT call makes its own polynomial ring)
    W:=WittVectorRing(R, 2);
    assert Sprint(GT(f, W)) eq Sprint(GT(Pol_GT_Form(f,p,2)));
    T<TT>:=PolynomialRing(Integers());
    assert GT(TT^4 - TT + 5, z) eq z^4 - z + 5;
    assert GT([ [* z, 1, 1 *], [* 2, 2, 0 *] ], z, w) eq z*z*w + 2*z^2;

    // ///////////////////////////////////////////////////////
    // other checks
    assert z in U and not (z in WittVectorRing(K, 1));
    assert Fails(func< | z + WittVectorRing(K,1)![s,t] >);  // different rings
    assert Fails(func< | U![s,t] >);                         // wrong length
    assert Fails(func< | WittVectorRing(Integers(), 2) >);   // characteristic 0
    assert Fails(func< | WittVectorRing(K, 2 : choice:=4) >);
    assert WittVectorRing(K, 2) eq U;
    assert [ z, w ][2] eq w and &+[ z, w ] eq z + w;
    // length 1
    L:=WittVectorRing(K, 0);
    assert L![s] + L![t] eq L![s+t] and L![s]*L![t] eq L![s*t];
end for;

print "All tests passed.";
quit;
