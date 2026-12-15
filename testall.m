// Quick regression tests for etas.m, witt.m and gt.m.
// Run from this directory with:  magma -b testall.m
// Includes symbolic tests (coordinates in polynomial rings and
// rational function fields).
// Prints "All tests passed." (or stops at the first failing assert).

AttachSpec("witt.spec");

SetAssertions(true);

// fixed (non-random) Witt vectors over GF(p^2)
function TestVec(F, l, e)
    return [ F.1^(e*i+1) + i : i in [0..(l-1)] ];
end function;

for p in [2,3,5] do
    printf "p = %o\n", p;
    n:=3;
    F:=GF(p,2);
    v:=TestVec(F,n+1,3);
    w:=TestVec(F,n+1,5);

    // the same vectors in a (non-finite) polynomial ring,
    // which forces the eta computations instead of p-adics
    PR:=PolynomialRing(F);
    vg:=[ PR!x : x in v ];
    wg:=[ PR!x : x in w ];
    toF:=func< u | [ F!x : x in u ] >;

    pols:=etapols(p,n);
    bintab:=BinTab(p,n);

    for c in [1,2,3] do
        assert toF(WittSum(vg,wg : choice:=c)) eq WittSum(v,w);
        assert toF(WittProd(vg,wg : choice:=c)) eq WittProd(v,w);
        assert toF(WittNeg(vg : choice:=c)) eq WittNeg(v);
        assert toF(WittDiff(vg,wg : choice:=c)) eq WittDiff(v,w);
        assert toF(WittPower(vg,4 : choice:=c, pols:=pols, bintab:=bintab)) eq WittPower(v,4);
    end for;

    // inverses and division need a field: use a function field
    K:=FunctionField(F);
    vk:=[ K!x : x in v ];
    wk:=[ K!x : x in w ];
    for c in [1,2,3] do
        assert [ F!x : x in WittInv(vk : choice:=c) ] eq WittInv(v);
        assert [ F!x : x in WittDiv(vk,wk : choice:=c) ] eq WittDiv(v,w);
    end for;

    // consistency over finite fields
    assert WittSum(WittDiff(v,w),w) eq v;
    assert WittProd(WittDiv(v,w),w) eq v;
    assert WittProd(v,WittInv(v)) eq [ F!1 ] cat [ F!0 : i in [1..n] ];
    assert WittSum(v,WittNeg(v)) eq [ F!0 : i in [0..n] ];
    assert WittPower(v,3) eq WittProd(WittProd(v,v),v);

    // compatibility names
    assert WittSum1(vg,wg) eq WittSum2(vg,wg);
    assert WittSum2(vg,wg) eq WittSum3(vg,wg);
    assert WittProd1(vg,wg) eq WittProd3(vg,wg);
    assert WittPower1(vg,3) eq WittPower3(vg,3);
    assert WittPower2(vg,3) eq WittPower3(vg,3);

    // length 1 Witt vectors
    assert WittSum([ PR!2 ],[ PR!3 ]) eq [ PR!5 ];
    assert WittProd([ PR!2 ],[ PR!3 ]) eq [ PR!6 ];
    assert WittInv([ K!F.1 ]) eq [ K!(1/F.1) ];

    // integers
    assert IntToWitt(-17,p,3) eq WittNeg(IntToWitt(17,p,3));
    assert WittSum(IntToWitt(10,p,3),IntToWitt(15,p,3)) eq IntToWitt(25,p,3);

    // the three eta methods agree
    R:=PolynomialRing(GF(p),4);
    vv:=[ R.i : i in [1..4] ];
    e1:=vetav(p,2,vv);
    assert e1 eq vetav2(p,2,vv);
    assert e1 eq vetav3(p,2,vv);

    // Greenberg transform: compare with direct computations
    // f = (1,0,1,1)*x + (0,1,1,0)*x^2*y^2 + (1,1,1,1)*x^3*y
    c1:=[ GF(p) | 1, 0, 1, 1 ];
    c2:=[ GF(p) | 0, 1, 1, 0 ];
    c3:=[ GF(p) | 1, 1, 1, 1 ];
    f:=[ [* c1, 1, 0 *], [* c2, 2, 2 *], [* c3, 3, 1 *] ];
    S:=PolynomialRing(GF(p), 2*n+2);
    x:=[ S.i : i in [1..(n+1)] ];
    y:=[ S.i : i in [(n+2)..(2*n+2)] ];
    x2:=WittProd(x,x);
    y2:=WittProd(y,y);
    direct:=WittProd(c1,x);
    direct:=WittSum(direct,WittProd(c2,WittProd(x2,y2)));
    direct:=WittSum(direct,WittProd(c3,WittProd(WittProd(x2,x),y)));
    for c in [1,2,3] do
        g:=GT(f : choice:=c);
        assert [ S!t : t in g ] eq direct;
        // evaluated at vectors
        assert toF(GT(f : choice:=c, vvars:=vg cat wg)) eq
            [ Evaluate(t, v cat w) : t in direct ];
    end for;

    // ///////////////////////////////////////////////////////
    // SYMBOLIC COMPUTATIONS
    // Witt vectors whose coordinates are variables.  We check that
    // the three methods agree and that, after substituting values
    // from F for the variables, we get the same as the (p-adic)
    // computations over F.
    // ///////////////////////////////////////////////////////

    // the vectors (x0,...,xn) and (y0,...,yn) of variables
    X:=x;
    Y:=y;
    ev:=func< u | [ Evaluate(t, v cat w) : t in u ] >; // x -> v, y -> w

    sums:=[ WittSum(X,Y : choice:=c) : c in [1,2,3] ];
    prods:=[ WittProd(X,Y : choice:=c) : c in [1,2,3] ];
    negs:=[ WittNeg(X : choice:=c) : c in [1,2,3] ];
    diffs:=[ WittDiff(X,Y : choice:=c) : c in [1,2,3] ];
    pows:=[ WittPower(X,3 : choice:=c) : c in [1,2,3] ];
    for res in [ sums, prods, negs, diffs, pows ] do
        assert res[1] eq res[2] and res[2] eq res[3];
    end for;
    assert ev(sums[1]) eq WittSum(v,w);
    assert ev(prods[1]) eq WittProd(v,w);
    assert ev(negs[1]) eq WittNeg(v);
    assert ev(diffs[1]) eq WittDiff(v,w);
    assert ev(pows[1]) eq WittPower(v,3);
    assert WittSum(diffs[1],Y) eq X;
    assert WittSum(X,negs[1]) eq [ S!0 : i in [0..n] ];
    assert pows[1] eq WittProd(WittProd(X,X),X);

    // inverses and divisions: coordinates in Fp(a,b)
    L<a,b>:=RationalFunctionField(GF(p),2);
    V:=[ a, b, a+b, a*b ];
    W:=[ b, a^2, a+1, b-1 ];
    invs:=[ WittInv(V : choice:=c) : c in [1,2,3] ];
    divs:=[ WittDiv(V,W : choice:=c) : c in [1,2,3] ];
    for res in [ invs, divs ] do
        assert res[1] eq res[2] and res[2] eq res[3];
    end for;
    one:=[ L!1 ] cat [ L!0 : i in [1..n] ];
    assert WittProd(V,invs[1]) eq one;
    assert WittProd(divs[1],W) eq V;
    // substitute values for a and b
    vals:=[ F.1, F.1^2 + 1 ];
    evL:=func< u | [ F!Evaluate(t, vals) : t in u ] >;
    assert evL(invs[1]) eq WittInv(evL(V));
    assert evL(divs[1]) eq WittDiv(evL(V),evL(W));
end for;

print "All tests passed.";
quit;
