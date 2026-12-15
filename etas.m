// Computation of the eta polynomials that help with
// computations of Witt vectors.
//
// eta_i(v) denotes the i-th "carry" of the sum of the entries of v.
// There are three ways of computing [ eta_1(v), ..., eta_k(v) ]:
//
//   vetav  (choice 1): stores the eta polynomials in two variables
//                      (computed by etapols) and evaluates them.
//   vetav2 (choice 2): stores only a table of binomial coefficients
//                      (computed by BinTab).  Saves memory, can be slower.
//   vetav3 (choice 3): like vetav2, but stores intermediate results.

// /////////////////////////////////////////
// CONVERSIONS
// /////////////////////////////////////////


// For Witt Vectors over finite fields, operations are
// *MUCH* more efficient if converting to p-adic extensions

// convert a Witt vector over a finite field to p-adic power series
function WittVToSeries(v : Zq:=0)

    FF:=Universe(v);
    p:=Characteristic(FF);
    n:=#v-1;

    // if ring is not given, create it
    if Zq cmpeq 0 then
        k:=Degree(FF);
        Zp:=pAdicRing(p : Precision:=n+1);
        Zq<aa>:= ext<Zp | k>;
    end if;

    return &+[ Zq!TeichmuellerLift(Root(v[i],p^(i-1)),quo<Zq | p^(n+2-i)>)*p^(i-1) : i in [1..(n+1)] ];

end function;


// convert p-adic power series to a Witt vector
function SeriesToWittV(s : F:=0)

    Zq:=Parent(s);
    n:=Zq`DefaultPrecision-1;
    k:=Degree(Zq);
    p:=Prime(Zq);

    // if finite field not given, create it
    if F cmpeq 0 then
        F<a>:=GF(p^k);
    end if;

    v:=[];

    a:=s;
    for i in [0..n] do
        t:=F!a;
        Append(~v,t);
        tt:= Zq!TeichmuellerLift(t,quo<Zq | p^(n+1-i)>);
        a:=(a - tt) div p;
    end for;
    return [ v[i+1]^(p^i) : i in [0..n] ];

end function;


// convert the integer k to a Witt vector of length n+1 over GF(p)
function IntToWitt(k,p,n)
    Zp := pAdicRing(p : Precision:=n+1);
    F:=GF(p);
    return SeriesToWittV(Zp!k : F:=F);
end function;



// ///////////////////////////////////////////////
// AUXILIARY FUNCTIONS
// ///////////////////////////////////////////////


// remove zeros of a vector to simplify comp. of etas
// if v is all zeros, return [0] to avoid problems with &+[]
function vRemoveZeros(v)
    tmp:=[ x : x in v | x ne 0 ];
    if #tmp ne 0 then
        return tmp;
    elif #v eq 0 then
        return [ 0 ];
    else
        return [ Parent(v[1])!0 ];
    end if;
end function;


// Shared step of vetav, vetav2 and vetav3 for #v > 2:
// split v in two halves, compute the etas of each half and of the
// sum of the halves, and combine them.
// eta(k, w) must return [ eta_1(w), ..., eta_k(w) ].
function EtaSplit(k, v, eta)
    lgt:=#v;
    v1:=v[1..(lgt div 2)];
    v2:=v[((lgt div 2)+1)..lgt];
    x1:=eta(k,v1);
    x2:=eta(k,v2);
    x3:=eta(k,[ &+v1, &+v2 ]);
    res:=[ vRemoveZeros([ x1[i],x2[i],x3[i] ]) : i in [1..k] ];
    delete x1,x2,x3,v1,v2;
    for i in [2..k] do
        tmp:=eta(k-i+1,res[i-1]);
        for t in [i..k] do
            if tmp[t-i+1] ne 0 then
                Append(~res[t],tmp[t-i+1]);
            end if;
        end for;
    end for;
    return [ &+x : x in res ];
end function;


// raise terms to p^r
pterms := function(f,p,r)
    return &+[ x^(p^r) : x in Terms(f) ];
end function;



// ///////////////////////////////////////////////
// ETAS: CHOICE 1 (stored polynomials)
// ///////////////////////////////////////////////


function etapols(p,n)
    // the eta polynomials eta_1(x,y), ..., eta_n(x,y) over GF(p)
    if n le 0 then
        return [ ];
    end if;
    PP<x,y>:=PolynomialRing(ResidueClassRing(p),2);
    res:=[* *];
    // res[i], at first has p^i*eta_i
    for i in [1..n] do
        P1<x,y>:=PolynomialRing(ResidueClassRing(p^(i+1)),2);
        res[i]:=x^(p^i)+y^(p^i) - (x+y)^(p^i);
    end for;
    // fix eta_1, which is done
    res[1]:=PP!(res[1] div p);
    // now add the power of the terms which we finish
    for i in [2..n] do
        t:=res[i-1];
        // add the powers of the precomputed to all
        for j in [i..n] do
            P1:=Parent(res[j]);
            t:=(P1!t)^p;
            res[j]-:=p^(i-1)*t;
        end for;
        res[i]:=PP!(res[i] div p^i);
        // res[i] is done!
    end for;
    return [ x : x in res ];
end function;


// MOST EFFICIENT (it seems)
function vetav(p,k,v : pols:=[ ])
    // the input v is a vector!
    // the output is a vector of resulting
    //    polynomials eta_i(v) for i=1, ... , k
    // pols (optional): etapols(p,m) for some m >= k

    // first, remove zeros!
    v:=vRemoveZeros(v);

    if #v eq 1 then
        P:=Parent(v[1]);
        return [ P!0 : i in [1..k] ];
    end if;
    if #pols eq 0 then
        pols:=etapols(p,k);
    end if;
    if #v eq 2 then
        return [ Evaluate(pols[i],v) : i in [1..k] ];
    end if;
    return EtaSplit(k, v, func< kk, w | vetav(p,kk,w : pols:=pols) >);
end function;



// ///////////////////////////////////////////////
// ETAS: CHOICE 2 (binomial table only)
// ///////////////////////////////////////////////


function BinTab(p,k)
    // the binomial coefficient data (over GF(p)) needed by vetav2
    // and vetav3 to compute eta_1, ..., eta_k
    R:=ResidueClassRing(p^(k+1));
    ZZ:=Integers();

    par:=(p mod 2); // parity of p

    res:=[ ];
    for i in [1..k] do
        num:=p^i;
        tmp:=[ R!1 ];  // 1/p*Binomial(p,1)
        for j in [2..(num-1)] do
            a:=num-(j-1);
            a:=R!(a div p^(Valuation(j-1,p)));
            b:=R!(j div p^(Valuation(j,p)));
            Append(~tmp,tmp[j-1]*a*b^(-1)); // add next binomial
        end for;
        // convert to Witt vectors and take the right coordinate
        Append(~res,[ IntToWitt(-ZZ!(tmp[j]),p,Valuation(j,p))[Valuation(j,p)+1] : j in [1..#tmp] ]);
        delete tmp;

        // now add the symmetric part at the end
        bg:=((num-par) div 2)+1;
        for j in [bg..(num-1)] do
            res[i][j]:=res[i][num-j];
        end for;
    end for;

    return res;
end function;


function vetav2(p,k,v : bintab:=[] )
    // the input v is a vector!
    // the output is a vector of resulting
    //    polynomials eta_i(v) for i=1, ... , k
    // bintab (optional): BinTab(p,m) for some m >= k

    // first, remove zeros!
    v:=vRemoveZeros(v);

    if #v eq 1 then
        P:=Parent(v[1]);
        return [ P!0 : i in [1..k] ];
    end if;

    if #bintab eq 0 then
        bintab:=BinTab(p,k);
    end if;

    if #v eq 2 then
        x:=v[1];
        y:=v[2];
        res:=[ [ bintab[j][i]*x^i*y^(p^j-i) : i in [1..(p^j-1)] ] : j in [1..k] ];
        for j in [1..(k-1)] do
            w:=vetav2(p,k-j,res[j] : bintab:=bintab);
            for i in [1..(k-j)] do
                if w[i] ne 0 then
                    Append(~res[j+i],w[i]);
                end if;
            end for;
        end for;
        return [ &+term : term in res ];
    end if;

    return EtaSplit(k, v, func< kk, w | vetav2(p,kk,w : bintab:=bintab) >);
end function;



// ///////////////////////////////////////////////
// ETAS: CHOICE 3 (binomial table, storing results)
// ///////////////////////////////////////////////


// This procedure stores ALL precomputed terms in the
// associative array pre: pre[<i,v>] = eta_i(v)
procedure vetav3p(p,k,v,~pre : bintab:=[] )

    if (not IsDefined(pre,<k,v>)) and (not IsDefined(pre,<k,vRemoveZeros(v)>)) then

        // first, remove zeros!
        v:=vRemoveZeros(v);

        lgt:=#v;
        if lgt eq 1 then
            P:=Parent(v[1]);
            for i in [1..k] do
                pre[<i,v>]:= P!0;
            end for;
        else

            if #bintab eq 0 then
                bintab:=BinTab(p,k);
            end if;

            if lgt eq 2 then

                x:=v[1];
                y:=v[2];

                res:=[ vRemoveZeros([ bintab[j][i]*x^i*y^(p^j-i) : i in [1..(p^j-1)]]) : j in [1..k] ];

                for j in [1..(k-1)] do
                    if #res[j] ne 1 then
                        if not IsDefined(pre,<k-j,res[j]>) then
                            $$(p,k-j,res[j],~pre : bintab:=bintab );
                        end if;
                        // if we have <k-j,res[j]>, we have all previous!
                        for i in [1..(k-j)] do
                            if pre[<i,res[j]>] ne 0 then
                                Append(~res[j+i],pre[<i,res[j]>]);
                            end if;
                        end for;
                    end if;
                end for;

                for t in [1..k] do
                    if not IsDefined(pre,<t,v>) then
                        pre[<t,v>]:=&+res[t];
                    end if;
                end for;

            else
                // split v in two
                v1:=[ v[i] : i in [1..(lgt div 2)] ];
                v2:=[ v[i] : i in [((lgt div 2)+1)..lgt] ];
                v3:=vRemoveZeros([ &+v1, &+v2 ]);

                if (#v1 ne 1) and (not IsDefined(pre,<k,v1>)) then
                    $$(p,k,v1,~pre : bintab:=bintab);
                end if;

                if not IsDefined(pre,<k,v2>) then
                    $$(p,k,v2,~pre : bintab:=bintab);
                end if;

                if (#v3 ne 1) and (not IsDefined(pre,<k,v3>)) then
                    $$(p,k,v3,~pre : bintab:=bintab);
                end if;

                res:=[ ];
                for i in [1..k] do
                    terms:=[ pre[<i,v2>] ];
                    if #v1 ne 1 then
                        terms:=[ pre[<i,v1>] ] cat terms;
                    end if;
                    if #v3 ne 1 then
                        Append(~terms, pre[<i,v3>]);
                    end if;
                    res[i]:=vRemoveZeros(terms);
                end for;
                delete v1,v2,v3;
                for i in [2..k] do
                    w:=vRemoveZeros(res[i-1]);
                    if not IsDefined(pre,<k-i+1,w>) then
                        $$(p,k-i+1,res[i-1],~pre : bintab:=bintab );
                    end if;
                    for t in [i..k] do
                        if pre[<t-i+1,w>] ne 0 then
                            Append(~res[t],pre[<t-i+1,w>]);
                        end if;
                    end for;
                end for;

                for t in [1..k] do
                    if not IsDefined(pre,<t,v>) then
                        pre[<t,v>]:=&+res[t];
                    end if;
                end for;

            end if;

        end if;
    end if;
end procedure;


function vetav3(p,k,v : bintab:=[] )
    // first, remove zeros!
    v:=vRemoveZeros(v);

    pre:=AssociativeArray();
    vetav3p(p,k,v,~pre : bintab:=bintab);
    return [ pre[<i,v>] : i in [1..k] ];
end function;



// ///////////////////////////////////////////////
// CHOOSING THE METHOD
// ///////////////////////////////////////////////


// Returns a function eta(k, v) giving [ eta_1(v), ..., eta_k(v) ]
// for k <= maxk, using vetav, vetav2 or vetav3 (choice 1, 2 or 3).
// The tables (pols or bintab) are computed once, if not given.
function EtaFunction(p, choice, maxk : pols:=[], bintab:=[])
    if choice eq 2 or choice eq 3 then
        if #bintab eq 0 and maxk ge 1 then
            bintab:=BinTab(p,maxk);
        end if;
        if choice eq 2 then
            return func< k, v | vetav2(p,k,v : bintab:=bintab) >;
        end if;
        return func< k, v | vetav3(p,k,v : bintab:=bintab) >;
    end if;
    if #pols eq 0 and maxk ge 1 then
        pols:=etapols(p,maxk);
    end if;
    return func< k, v | vetav(p,k,v : pols:=pols) >;
end function;
