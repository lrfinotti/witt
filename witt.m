// /////////////////////////////////////////////////
// WITT VECTORS
// Witt Vector Operations using the etas
// /////////////////////////////////////////////////
//
// All operations take the optional parameters
//   choice: 1, 2 or 3, to use vetav, vetav2 or vetav3 (see etas.m);
//   pols:   etapols(p,m) (for choice 1), to avoid recomputing it;
//   bintab: BinTab(p,m) (for choices 2 and 3), to avoid recomputing it;
// where m must be at least the length of the vectors minus one.
//
// Over finite fields, the computations are done with p-adic numbers
// instead (much faster), and these parameters are ignored.

load 'etas.m';


// ///////////////////////////////////////
// FINITE FIELDS
// ///////////////////////////////////////

function IsFiniteFieldUniverse(P)
    return IsFinite(P) and IsField(P);
end function;


// Applies op (a function on a sequence of p-adic numbers) to the
// p-adic numbers corresponding to the Witt vectors in vs (all of the
// same length, over the finite field P), and returns the result as a
// Witt vector over P.
function FFWittOp(op, vs, P)
    p:=Characteristic(P);
    n:=#vs[1]-1;
    Zp:=pAdicRing(p : Precision:=n+1);
    Zq<aa>:= ext<Zp | Degree(P)>;
    ss:=[ WittVToSeries(v : Zq:=Zq) : v in vs ];
    return [ P!x : x in SeriesToWittV(Zq!op(ss)) ];
end function;


// ///////////////////////////////////////
// OPERATIONS, GIVEN THE ETA FUNCTION
// eta(k, v) must return [ eta_1(v), ..., eta_k(v) ]
// (see EtaFunction in etas.m)
// ///////////////////////////////////////

// adds to res the carries coming from the coordinates from start on
procedure AddCarries(~res, start, eta)
    n:=#res-1;
    for i in [start..(n+1)] do
        l:=#res[i-1];
        for j in [2..l] do
            // add the terms coming from res[i-1]
            temp:=eta(n+2-i,[ res[i-1][j], &+(res[i-1][1..(j-1)]) ]);
            for t in [i..(n+1)] do
                if temp[t-i+1] ne 0 then
                    Append(~res[t],temp[t-i+1]);
                end if;
            end for;
        end for;
        // res[i] is done!
    end for;
end procedure;


function WittSumEta(v1, v2, eta)
    n:=#v1-1;
    res:=[ vRemoveZeros([ v1[i], v2[i] ]) : i in [1..(n+1)] ];
    AddCarries(~res, 2, eta);
    return [ &+x : x in res ];
end function;


function WittProdEta(v1, v2, eta)
    // needs eta only up to eta_{n-1}
    P:=Universe(v1 cat v2);
    p:=Characteristic(P);
    n:=#v1-1;
    res:=[ vRemoveZeros([ v1[j+1]^(p^(i-j))*v2[i-j+1]^(p^j) : j in [0..i] ]) : i in [0..n] ];
    // the first two coordinates have no carries
    AddCarries(~res, 3, eta);
    return [ &+x : x in res ];
end function;


function WittNegEta(v, eta)
    P:=Universe(v);
    if Characteristic(P) ne 2 then
        return [ -x : x in v ];
    end if;
    // in characteristic 2, -1 = (1, 1, 1, ...)
    return WittProdEta([ P!1 : i in [1..#v] ], v, eta);
end function;


function WittInvEta(v, eta)
    P:=Universe(v);
    p:=Characteristic(P);
    n:=#v-1;

    res:=[ 1/v[1] ];
    zero:=Universe(res)!0;
    for i in [1..n] do
        // The (i+1)-th coordinate of v*(res cat [x]) is
        // v[1]^(p^i)*x + (terms without x), and it must be 0.
        coord:=WittProdEta(v[1..(i+1)], res cat [ zero ], eta)[i+1];
        Append(~res,-coord/v[1]^(p^i));
    end for;
    return res;
end function;



// ///////////////////////////////////////
// MAIN FUNCTIONS
// ///////////////////////////////////////

function WittSum(v,w : choice:=1, pols:=[], bintab:=[])
    P := Universe(v cat w);
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | s[1] + s[2] >, [v,w], P);
    end if;
    eta:=EtaFunction(Characteristic(P), choice, #v-1 : pols:=pols, bintab:=bintab);
    return WittSumEta(v, w, eta);
end function;


function WittProd(v,w : choice:=1, pols:=[], bintab:=[])
    P := Universe(v cat w);
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | s[1] * s[2] >, [v,w], P);
    end if;
    eta:=EtaFunction(Characteristic(P), choice, #v-2 : pols:=pols, bintab:=bintab);
    return WittProdEta(v, w, eta);
end function;


function WittNeg(v : choice:=1, pols:=[], bintab:=[])
    P := Universe(v);
    if Characteristic(P) ne 2 then
        return [ -x : x in v ];
    end if;
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | -s[1] >, [v], P);
    end if;
    eta:=EtaFunction(2, choice, #v-2 : pols:=pols, bintab:=bintab);
    return WittNegEta(v, eta);
end function;


function WittInv(v : choice:=1, pols:=[], bintab:=[])
    P := Universe(v);
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | 1/s[1] >, [v], P);
    end if;
    eta:=EtaFunction(Characteristic(P), choice, #v-2 : pols:=pols, bintab:=bintab);
    return WittInvEta(v, eta);
end function;


function WittDiff(v,w : choice:=1, pols:=[], bintab:=[])
    P := Universe(v cat w);
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | s[1] - s[2] >, [v,w], P);
    end if;
    eta:=EtaFunction(Characteristic(P), choice, #v-1 : pols:=pols, bintab:=bintab);
    return WittSumEta(v, WittNegEta(w, eta), eta);
end function;


function WittDiv(v,w : choice:=1, pols:=[], bintab:=[])
    P := Universe(v cat w);
    if IsFiniteFieldUniverse(P) then
        return FFWittOp(func< s | s[1] / s[2] >, [v,w], P);
    end if;
    eta:=EtaFunction(Characteristic(P), choice, #v-2 : pols:=pols, bintab:=bintab);
    return WittProdEta(v, WittInvEta(w, eta), eta);
end function;


// powers are in gt.m!



// ///////////////////////////////////////
// FIXED METHOD
// (for compatibility: same as the main functions with choice:=1, 2
// or 3, but never converting to p-adics)
// ///////////////////////////////////////

function WittSum1(v1,v2 : pols:=[])
    p:=Characteristic(Universe(v1 cat v2));
    return WittSumEta(v1, v2, EtaFunction(p, 1, #v1-1 : pols:=pols));
end function;

function WittSum2(v1,v2 : bintab:=[])
    p:=Characteristic(Universe(v1 cat v2));
    return WittSumEta(v1, v2, EtaFunction(p, 2, #v1-1 : bintab:=bintab));
end function;

function WittSum3(v1,v2 : bintab:=[])
    p:=Characteristic(Universe(v1 cat v2));
    return WittSumEta(v1, v2, EtaFunction(p, 3, #v1-1 : bintab:=bintab));
end function;


function WittProd1(v1,v2 : pols:=[])
    p:=Characteristic(Universe(v1 cat v2));
    return WittProdEta(v1, v2, EtaFunction(p, 1, #v1-2 : pols:=pols));
end function;

function WittProd2(v1,v2 : bintab:=[])
    p:=Characteristic(Universe(v1 cat v2));
    return WittProdEta(v1, v2, EtaFunction(p, 2, #v1-2 : bintab:=bintab));
end function;

function WittProd3(v1,v2 : bintab:=[])
    p:=Characteristic(Universe(v1 cat v2));
    return WittProdEta(v1, v2, EtaFunction(p, 3, #v1-2 : bintab:=bintab));
end function;


function WittNeg1(v : pols:=[])
    p:=Characteristic(Universe(v));
    return WittNegEta(v, EtaFunction(p, 1, #v-2 : pols:=pols));
end function;

function WittNeg2(v : bintab:=[])
    p:=Characteristic(Universe(v));
    return WittNegEta(v, EtaFunction(p, 2, #v-2 : bintab:=bintab));
end function;

function WittNeg3(v : bintab:=[])
    p:=Characteristic(Universe(v));
    return WittNegEta(v, EtaFunction(p, 3, #v-2 : bintab:=bintab));
end function;


function WittInv1(v : pols:=[])
    p:=Characteristic(Universe(v));
    return WittInvEta(v, EtaFunction(p, 1, #v-2 : pols:=pols));
end function;

function WittInv2(v : bintab:=[])
    p:=Characteristic(Universe(v));
    return WittInvEta(v, EtaFunction(p, 2, #v-2 : bintab:=bintab));
end function;

function WittInv3(v : bintab:=[])
    p:=Characteristic(Universe(v));
    return WittInvEta(v, EtaFunction(p, 3, #v-2 : bintab:=bintab));
end function;
