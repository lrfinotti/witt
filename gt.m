// Routines to compute the Greenberg transform

// This is a file of the witt package: use AttachSpec("witt.spec").

import "witt.m": IsFiniteFieldUniverse, FFWittOp, WittProdEta;


// /////////////////////////////////////////////////
// AUXILIARY FUNCTIONS
// /////////////////////////////////////////////////

intrinsic bin_tab(n::RngIntElt, m::RngIntElt) -> SeqEnum
{Table of the binomial coefficients up to n choose n, modulo m: res[i][j] = Binomial(i-1,j-1).}
    // binomial table up to choose n and modulo m
    // using Pascal's triangle
    F:=ResidueClassRing(m);
    res:=[[F!1],[F!1,F!1]];  // res[i][j]=bin(i-1,j-1)
    for i in [2..n] do
        v:=[F!1];
        for j in [1..(i-1)] do
            Append(~v,res[i][j] + res[i][j+1]);
        end for;
        Append(~v,F!1);
        Append(~res,v);
    end for;
    return res;
end intrinsic;


function Not_Zero_Vec(v)
    // checks if a vector is NOT the zero vector
    return exists{ x : x in v | x ne 0 };
end function;


intrinsic Pol_GT_Form(f::RngMPolElt, p::RngIntElt, n::RngIntElt) -> SeqEnum
{Converts the polynomial f in two variables over the integers to the format used by GT, with coefficients of length n+1.}
    // f a polynomial in two variables over Z
    // converts to format to use with GT below
    res:=[];
    for mon in Monomials(f) do
        coef:=IntToWitt(MonomialCoefficient(f,mon),p,n);
        Append(~res,[* coef, Degree(mon,1), Degree(mon,2) *]);
    end for;

    return res;
end intrinsic;


function Pol_Root(f,r)
    // takes "r-th root" of a polyn.
    // in fact, leaves coefficient the same and divide
    // the powers of variables by r

    P:=Parent(f);
    n:=Rank(P);
    res:=P!0;
    for mon in Monomials(f) do
        nmon:=MonomialCoefficient(f,mon);
        for i in [1..n] do
            nmon*:=(P.i)^(Degree(mon,i) div r);
        end for;
        res+:=nmon;
    end for;

    return res;
end function;


function GT_der(f,p,i,r,n,tab,eta)
    // compute f^{(i,r-i)} (assuming 0<=i<=r)
    // needs to supply: table with binomials (tab)
    //                  eta function for the products (eta)

    if r eq 0 then
        return f;  // no derivative
    end if;

    derf:=[]; // derivative
    for t in f do
        // loop over the terms of f
        coef:=t[1];
        degx:=t[2];
        degy:=t[3];

        if (degx-i ge 0) and (degy-(r-i) ge 0) and Not_Zero_Vec(coef) then
            // make sure derivative of the term is not zero
            b12:=Integers()!(tab[degx+1][i+1]*tab[degy+1][r-i+1]);
            b12:=b12 mod p^(n-r+1);
            newcoef:=coef[1..(n+1-r)];

            if b12 eq 1 then
                // no need to multiply
                Append(~derf, [* newcoef, degx-i, degy-(r-i) *]);
            elif b12 ne 0 then
                // if the term is not zero...
                v1:=IntToWitt(b12,p,n-r);
                Append(~derf,[* WittProdEta(v1, newcoef, eta), degx-i, degy-(r-i) *]);
            end if;
        end if;
    end for;

    // derivative is zero?
    if #derf eq 0 then
        derf:=[ [* [0 : s in [0..n-r]], 0, 0 *] ];
    end if;

    return derf;
end function;


// /////////////////////////////////////////////////
// THE POLYNOMIALS D (choices 1 and 2)
// /////////////////////////////////////////////////

function split_Ds(f,p,max,PR)
    // given a polynomial f (likely over Z/p^n) returns
    // [ \xi_0(f) , \xi_1(f), ... , \xi_max(f) ]

    res:=[ PR!0 : i in [0..max] ];
    for mon in Monomials(f) do
        coef:=Integers()!(MonomialCoefficient(f,mon));
        vcoef:=IntToWitt(coef,p,max);
        for i in [1..(max+1)] do
            // PR!mon gives an ambiguous coercion
            res[i]+:=PR!(vcoef[i])*Monomial(PR, Exponents(mon));
        end for;
    end for;

    return res;
end function;


function GT_Ds(i,r,n,p,PR)
    // assumes r>=1!!!

    PR1:=PolynomialRing(ResidueClassRing(p^(n+1)),2*n+2);
    PR2<t>:=PolynomialRing(PR1);

    tmp:=Min(n,n-r+1);

    t1:=&+[ PR2.1^s*PR1.(s+1)^(p^(n-s)) : s in [1..tmp] ];
    t2:=&+[ PR2.1^s*PR1.(n+s+2)^(p^(n-s)) : s in [1..tmp] ];

    t:=t1^i*t2^(r-i);
    delete t1, t2;

    t:=[ Coefficient(t,s) : s in [r..n] ];
    // t = [ D_{r,n}^{(i,r-i)}, ... , D_{n,n}^{(i,r-i)} ]

    // now, split each D_{s,n}^{(i,r-i)} into
    // [ D_{s,n,0}^{(i,r-i)}, ..., D_{r,n,n-s}^{(i,r-i)} ]
    return [ split_Ds(f,p,n-r,PR) : f in t ];
end function;


// /////////////////////////////////////////////////
// THE POLYNOMIALS D (choice 3)
// this version computes all D's for a given r at once
// /////////////////////////////////////////////////

function split_Ds3(f,p,max)
    // given a polynomial f (likely over Z/p^n) returns
    // [ \xi_0(f) , \xi_1(f), ... , \xi_max(f) ] (over GF(p))

    PR:=Parent(f);
    m:=Rank(PR);
    PR3:=PolynomialRing(GF(p),m); // will return over GF(p)

    res:=[ PR3!0 : i in [0..max] ];

    for mon in Monomials(f) do
        coef:=Integers()!(MonomialCoefficient(f,mon));
        vcoef:=IntToWitt(coef,p,max);
        for i in [1..(max+1)] do
            res[i]+:=(vcoef[i])*Monomial(PR3, Exponents(mon));
        end for;
    end for;

    return res;
end function;


function GT_Ds3(n,r,p,PR)
    // returns vecDs with vecDs[[n,r,i,k,t]] = D_{k,n,t}^{(i,r-i)}

    vecDs:=AssociativeArray(); // will have all the D[n,r,i,k,t]

    PR1:=PolynomialRing(ResidueClassRing(p^(n+1-r)),2*n+2); // x's and y's
    PR2<t>:=PolynomialRing(PR1); // t

    tmp:=Min(n,n-r+1); // in case r=0
    t1:=&+[ PR2.1^s*PR1.(s+1)^(p^(n-s)) : s in [1..tmp] ];

    vx:=[PR2!1,t1]; // contains the powers of t1

    // compute other powers
    for i in [2..r] do
        vx[i+1]:=t1*vx[i];
    end for;

    tmpeval:=[ PR1.(n+2+i) : i in [0..n] ] cat [ PR1!0 : i in [0..n] ];
    for i in [0..r] do
        tmp:=&+[ Evaluate(Coefficient(vx[r-i+1],dd),tmpeval)*t^dd : dd in [0..Degree(vx[r-i+1])] ];
        tmp1:=vx[i+1]*tmp;
        for k in [r..n] do
            tmp2:=split_Ds3(Coefficient(tmp1,k),p,n-k);
            for s in [0..(n-k)] do
                // PR!tmp2[s+1] gives an ambiguous coercion
                if tmp2[s+1] eq 0 then
                    vecDs[[n,r,i,k,s]]:= PR!0;
                else
                    vecDs[[n,r,i,k,s]]:= &+[MonomialCoefficient(tmp2[s+1], mon)*Monomial(PR, Exponents(mon)) : mon in Monomials(tmp2[s+1])];
                end if;
            end for;
        end for;
    end for;

    return vecDs;
end function;



// /////////////////////////////////////////////////
// GREENBERG TRANSFORM
// /////////////////////////////////////////////////

function GTEta(f, eta, choice : tab:=[], vvars:=[])
    // f must be given by f:=[ ... , [* [a0,a1,...,an],i,j *] , ... ]
    // eta: as given by EtaFunction (in etas.m), up to eta_n
    // choice: 3 to use GT_Ds3, otherwise GT_Ds
    n:=#(f[1][1])-1; // length of the coefficients - 1
    P:=Universe(f[1][1]);
    p:=Characteristic(P);

    PR:=PolynomialRing(P,2*n+2);
    AssignNames(~PR,
                [ "x" cat IntegerToString(i) : i in [0..n] ] cat
                [ "y" cat IntegerToString(i) : i in [0..n] ] );

    maxdegx:=Max([t[2] : t in f]);
    maxdegy:=Max([t[3] : t in f]);

    if #tab eq 0 then
        tab:=bin_tab(Max(maxdegx,maxdegy),p^(n+1)); // table of binomials to use
    end if;

    // evalv[m+1] is used to get D_{r,m} from D_{r,n}:
    // keeps x_1..x_m and y_1..y_m and sets the others to 0
    evalv:=[ ];
    for m in [0..n] do
        v:=[ PR!0 : s in [1..(2*n+2)] ];
        for s in [2..(m+1)] do
            v[s]:=PR.s;
            v[s+n+1]:=PR.(s+n+1);
        end for;
        Append(~evalv, v);
    end for;

    res:=[ [] : s in [0..n] ];

    for r in [0..n] do
        if choice eq 3 then
            vecDs:=GT_Ds3(n,r,p,PR);
        end if;

        for i in [0..r] do
            if (i le maxdegx) and (r-i le maxdegy) then
                // first, compute the derivative
                derf:=GT_der(f,p,i,r,n,tab,eta);

                // now we need the Ds
                if choice ne 3 then
                    Ds:=GT_Ds(i,r,n,p,PR);
                    // Ds=[ [D_{r,n,0}^{(i,r-i)} , ... , D_{r,n,n-r}^{(i,r-i)}],
                    //      [D_{r+1,n,0}^{(i,r-i)} , ... , D_{r+1,n,n-r-1}^{(i,r-i)}],
                    //      ...,
                    //      [D_{n,n,0}^{(i,r-i)}] ]
                end if;

                for m in [r..n] do
                    for j in [r..m] do
                        // split the derivative (i.e., the \xi_i's)
                        // also takes care of the Frob and evaluation
                        vt:=&+[ (t[1][m-j+1])^(p^j)*(PR.1)^(t[2]*p^m)*(PR.(n+2))^(t[3]*p^m) : t in derf ];

                        for k in [r..j] do
                            if choice eq 3 then
                                D:=vecDs[[n,r,i,k,j-k]];
                            else
                                D:=Ds[k-r+1][j-k+1];
                            end if;

                            // get D_{r,m} from D_{r,n}
                            tmp:=Pol_Root(Evaluate(D,evalv[m+1]),p^(n-m));

                            if #vvars ne 0 then
                                res[m+1] cat:= [ Evaluate(term,vvars) : term in Terms(vt*tmp) ];
                            else
                                res[m+1] cat:= Terms(vt*tmp);
                            end if;
                        end for; // k
                    end for; // j
                end for; // m
            end if;
        end for; // i
    end for; // r

    // now add the etas...
    for i in [1..n] do
        ve:=eta(n-i+1,res[i]);
        for j in [(i+1)..(n+1)] do
            if ve[j-i] ne 0 then
                Append(~res[j],ve[j-i]);
            end if;
        end for;
    end for;

    return [ &+t : t in res ];
end function;


intrinsic GT(f::SeqEnum : choice:=1, pols:=[], bintab:=[], tab:=[], vvars:=[]) -> SeqEnum
{The Greenberg transform of f = [ ..., [* [a0,...,an], i, j *], ... ] (representing the sum of the terms (a0,...,an)*x^i*y^j), optionally evaluated at vvars = [x0,...,xn,y0,...,yn].}
    // f must be given by f:=[ ... , [* [a0,a1,...,an],i,j *] , ... ]
    // choice: 1, 2 or 3, for the method (see witt.m)
    // tab (optional): binomial table bin_tab(maxdeg,p^(n+1))
    // vvars (optional): values for x0,...,xn,y0,...,yn
    n:=#(f[1][1])-1;
    p:=Characteristic(Universe(f[1][1]));
    eta:=EtaFunction(p, choice, n : pols:=pols, bintab:=bintab);
    return GTEta(f, eta, choice : tab:=tab, vvars:=vvars);
end intrinsic;


// fixed method (for compatibility)
intrinsic GT1(f::SeqEnum : pols:=[], tab:=[], vvars:=[]) -> SeqEnum
{Same as GT with choice:=1.}
    return GT(f : choice:=1, pols:=pols, tab:=tab, vvars:=vvars);
end intrinsic;

intrinsic GT2(f::SeqEnum : bintab:=[], tab:=[], vvars:=[]) -> SeqEnum
{Same as GT with choice:=2.}
    return GT(f : choice:=2, bintab:=bintab, tab:=tab, vvars:=vvars);
end intrinsic;

intrinsic GT3(f::SeqEnum : bintab:=[], tab:=[], vvars:=[]) -> SeqEnum
{Same as GT with choice:=3.}
    return GT(f : choice:=3, bintab:=bintab, tab:=tab, vvars:=vvars);
end intrinsic;



// ///////////////////////////////////////
// POWERS
// ///////////////////////////////////////

// v^k, computed with the Greenberg transform of x^k
function WittPowerGT(v,k : choice:=1, pols:=[], bintab:=[])
    F:=GF(Characteristic(Universe(v)));
    l := #v;
    vone := [ F!1 ] cat [ F!0 : i in [2..l]];
    vzero:=[ F!0 : i in [1..l] ];
    return GT([ [* vone, k, 0 *] ] : choice:=choice, pols:=pols, bintab:=bintab, vvars:=v cat vzero);
end function;


intrinsic WittPower(v::SeqEnum, k::RngIntElt : choice:=1, pols:=[], bintab:=[]) -> SeqEnum
{The k-th power of the Witt vector v (k >= 0, or any k over finite fields).}
    // v^k, for k >= 0 (or any k over finite fields)
    P := Universe(v);

    // if over a finite field, perform in Zq
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | s[1]^k >, [v], P);
    end if;

    return WittPowerGT(v, k : choice:=choice, pols:=pols, bintab:=bintab);
end intrinsic;


// fixed method (for compatibility; never converts to p-adics)
intrinsic WittPower1(v::SeqEnum, k::RngIntElt : pols:=[]) -> SeqEnum
{The k-th power of v, always using the Greenberg transform with method 1.}
    return WittPowerGT(v, k : choice:=1, pols:=pols);
end intrinsic;

intrinsic WittPower2(v::SeqEnum, k::RngIntElt : bintab:=[]) -> SeqEnum
{The k-th power of v, always using the Greenberg transform with method 2.}
    return WittPowerGT(v, k : choice:=2, bintab:=bintab);
end intrinsic;

intrinsic WittPower3(v::SeqEnum, k::RngIntElt : bintab:=[]) -> SeqEnum
{The k-th power of v, always using the Greenberg transform with method 3.}
    return WittPowerGT(v, k : choice:=3, bintab:=bintab);
end intrinsic;
