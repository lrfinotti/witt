// Rings of (truncated) Witt vectors as a MAGMA type.
//
//   W := WittVectorRing(R, n : choice:=1);
//
// is the ring of Witt vectors of length n+1 over R (of characteristic
// p > 0).  Its elements are created with W![a0, ..., an] (or W!k, for
// an integer k), and can be added, multiplied, etc. with the usual
// operators +, -, *, /, ^, eq.
//
// choice (1, 2 or 3) gives the method used for the computations (see
// etas.m); the tables it needs (etapols or BinTab) are computed the
// first time they are needed and stored in W.  Over finite fields the
// computations are done with p-adic numbers instead (much faster).
//
// This is a file of the witt package: use AttachSpec("witt.spec").

import "witt.m": IsFiniteFieldUniverse, WittSumEta, WittProdEta, WittNegEta, WittInvEta;
import "gt.m": WittPowerGT;

declare type RngWittVec[RngWittVecElt];

declare attributes RngWittVec:
    BaseRing,  // R
    n,         // length - 1
    Choice,    // 1, 2 or 3
    Pols,      // etapols(p,n), for choice 1 (computed when needed)
    BinTab,    // BinTab(p,n), for choices 2 and 3 (computed when needed)
    Eta,       // EtaFunction(p,choice,n) (computed when needed)
    Zq;        // p-adic ring, for finite fields (computed when needed)

declare attributes RngWittVecElt:
    Parent,
    Coords;    // [ a0, ..., an ], in the base ring



// /////////////////////////////////////////////////
// AUXILIARY FUNCTIONS
// /////////////////////////////////////////////////

// the element of W with coordinates c (already in the base ring)
function MakeElt(W, c)
    x := New(RngWittVecElt);
    x`Parent := W;
    x`Coords := c;
    return x;
end function;


// computes (once) and stores the tables needed for the computations
procedure ComputeTables(W)
    if not assigned W`Eta then
        p := Characteristic(W`BaseRing);
        n := W`n;
        pols := [];
        bintab := [];
        if W`Choice eq 1 then
            pols := etapols(p,n);
            W`Pols := pols;
        else
            bintab := BinTab(p,n);
            W`BinTab := bintab;
        end if;
        W`Eta := EtaFunction(p, W`Choice, n : pols:=pols, bintab:=bintab);
    end if;
end procedure;


function TablePols(W)
    return (W`Choice eq 1) select W`Pols else [];
end function;

function TableBinTab(W)
    return (W`Choice eq 1) select [] else W`BinTab;
end function;


function IsFFRing(W)
    return IsFiniteFieldUniverse(W`BaseRing);
end function;


// Over finite fields: applies op (a function on a sequence of p-adic
// numbers) to the p-adic numbers corresponding to the elements of xs.
function FFOp(W, op, xs)
    if not assigned W`Zq then
        R := W`BaseRing;
        Zp := pAdicRing(Characteristic(R) : Precision:=W`n+1);
        W`Zq := ext<Zp | Degree(R)>;
    end if;
    Zq := W`Zq;
    ss := [ WittVToSeries(x`Coords : Zq:=Zq) : x in xs ];
    return MakeElt(W, [ W`BaseRing!c : c in SeriesToWittV(Zq!op(ss)) ]);
end function;


// coerces the sequence c to the base ring of W, giving an element of W
// (or an error if not possible)
function FromCoords(W, c, msg)
    R := W`BaseRing;
    res := [];
    for a in c do
        ok, b := IsCoercible(R, a);
        error if not ok, msg;
        Append(~res, b);
    end for;
    return MakeElt(W, res);
end function;


procedure CheckSameRing(x, y)
    error if not (x`Parent eq y`Parent),
        "The Witt vectors are not in the same ring.";
end procedure;



// /////////////////////////////////////////////////
// THE RING
// /////////////////////////////////////////////////

intrinsic WittVectorRing(R::Rng, n::RngIntElt : choice:=1) -> RngWittVec
{The ring of Witt vectors of length n+1 over R (of characteristic p > 0).
choice (1, 2 or 3) is the method for the computations (see vetav, vetav2 and vetav3).}
    p := Characteristic(R);
    require p gt 0 and IsPrime(p): "The base ring must have prime characteristic.";
    require n ge 0: "n (the length minus one) must be non-negative.";
    require choice in [1,2,3]: "choice must be 1, 2 or 3.";
    W := New(RngWittVec);
    W`BaseRing := R;
    W`n := n;
    W`Choice := choice;
    return W;
end intrinsic;


intrinsic Print(W::RngWittVec, level::MonStgElt)
{Prints W.}
    printf "Ring of Witt vectors of length %o over %o", W`n+1, W`BaseRing;
    if W`Choice ne 1 then
        printf " (using method %o)", W`Choice;
    end if;
end intrinsic;


intrinsic BaseRing(W::RngWittVec) -> Rng
{The ring of the coordinates of the elements of W.}
    return W`BaseRing;
end intrinsic;


intrinsic Length(W::RngWittVec) -> RngIntElt
{The length of the Witt vectors in W (i.e., n+1).}
    return W`n + 1;
end intrinsic;


intrinsic Characteristic(W::RngWittVec) -> RngIntElt
{The characteristic of W, i.e., p^(n+1).}
    return Characteristic(W`BaseRing)^(W`n + 1);
end intrinsic;


intrinsic 'eq'(W1::RngWittVec, W2::RngWittVec) -> BoolElt
{True if W1 and W2 have the same base ring and length.}
    return (W1`BaseRing cmpeq W2`BaseRing) and (W1`n eq W2`n);
end intrinsic;


intrinsic Zero(W::RngWittVec) -> RngWittVecElt
{The zero of W.}
    R := W`BaseRing;
    return MakeElt(W, [ R!0 : i in [0..W`n] ]);
end intrinsic;


intrinsic One(W::RngWittVec) -> RngWittVecElt
{The one of W.}
    R := W`BaseRing;
    return MakeElt(W, [ R!1 ] cat [ R!0 : i in [1..W`n] ]);
end intrinsic;


intrinsic Random(W::RngWittVec) -> RngWittVecElt
{A random element of W (the base ring must allow Random).}
    R := W`BaseRing;
    return MakeElt(W, [ Random(R) : i in [0..W`n] ]);
end intrinsic;


intrinsic IsCoercible(W::RngWittVec, y::.) -> BoolElt, .
{Coerces y into W: y can be a sequence of n+1 elements of the base ring
(the coordinates), an integer, an element of the base ring (giving its
Teichmuller lift [y, 0, ..., 0]) or an element of a ring of Witt vectors
equal to W.}
    R := W`BaseRing;
    if Type(y) eq RngWittVecElt then
        if y`Parent eq W then
            return true, MakeElt(W, y`Coords);
        end if;
        return false, "Illegal coercion: different rings of Witt vectors.";
    end if;
    if Type(y) eq SeqEnum then
        if #y ne W`n + 1 then
            return false, "Illegal coercion: the sequence must have length " cat IntegerToString(W`n + 1) cat ".";
        end if;
        res := [];
        for a in y do
            ok, b := IsCoercible(R, a);
            if not ok then
                return false, "Illegal coercion: the coordinates must be in the base ring.";
            end if;
            Append(~res, b);
        end for;
        return true, MakeElt(W, res);
    end if;
    if Type(y) eq RngIntElt then
        p := Characteristic(R);
        return true, MakeElt(W, [ R!a : a in IntToWitt(y, p, W`n) ]);
    end if;
    ok, b := IsCoercible(R, y);
    if ok then
        return true, MakeElt(W, [ b ] cat [ R!0 : i in [1..W`n] ]);
    end if;
    return false, "Illegal coercion.";
end intrinsic;


intrinsic 'in'(x::RngWittVecElt, W::RngWittVec) -> BoolElt
{True if x is in W.}
    return x`Parent eq W;
end intrinsic;



// /////////////////////////////////////////////////
// ELEMENTS
// /////////////////////////////////////////////////

intrinsic Print(x::RngWittVecElt, level::MonStgElt)
{Prints x (as the sequence of its coordinates).}
    strs := [ Sprint(a) : a in x`Coords ];
    if &+[ #s + 2 : s in strs ] le 70 and forall{ s : s in strs | not ("\n" in s) } then
        // short: on one line
        printf "[ %o ]", Join(strs, ", ");
    else
        // long: one coordinate per (indented) line, as for sequences
        printf "[";
        IndentPush();
        for i in [1..#strs] do
            printf "\n%o%o", x`Coords[i], (i lt #strs) select "," else "";
        end for;
        IndentPop();
        printf "\n]";
    end if;
end intrinsic;


intrinsic Parent(x::RngWittVecElt) -> RngWittVec
{The ring of Witt vectors containing x.}
    return x`Parent;
end intrinsic;


intrinsic Eltseq(x::RngWittVecElt) -> SeqEnum
{The coordinates [ a0, ..., an ] of x.}
    return x`Coords;
end intrinsic;


intrinsic ElementToSequence(x::RngWittVecElt) -> SeqEnum
{The coordinates [ a0, ..., an ] of x.}
    return x`Coords;
end intrinsic;


// (MAGMA does not allow new signatures for '[]', so x[i] cannot be used)
intrinsic WittCoordinate(x::RngWittVecElt, i::RngIntElt) -> RngElt
{The coordinate a_i of x = (a0, ..., an), i.e., counting from 0:
WittCoordinate(x, 0) is the first coordinate.}
    n := x`Parent`n;
    require i ge 0 and i le n:
        "The coordinate index must be between 0 and " cat IntegerToString(n) cat ".";
    return x`Coords[i+1];
end intrinsic;


intrinsic 'eq'(x::RngWittVecElt, y::RngWittVecElt) -> BoolElt
{True if x equals y.}
    return (x`Parent eq y`Parent) and (x`Coords eq y`Coords);
end intrinsic;


intrinsic 'eq'(x::RngWittVecElt, k::RngIntElt) -> BoolElt
{True if x equals the integer k.}
    return x eq x`Parent!k;
end intrinsic;


intrinsic IsZero(x::RngWittVecElt) -> BoolElt
{True if x is zero.}
    return forall{ a : a in x`Coords | a eq 0 };
end intrinsic;


intrinsic IsOne(x::RngWittVecElt) -> BoolElt
{True if x is one.}
    return x eq One(x`Parent);
end intrinsic;


intrinsic IsUnit(x::RngWittVecElt) -> BoolElt
{True if x is a unit, i.e., if its first coordinate is a unit of the base ring.}
    return IsUnit(x`Coords[1]);
end intrinsic;



// /////////////////////////////////////////////////
// ARITHMETIC
// /////////////////////////////////////////////////

intrinsic '+'(x::RngWittVecElt, y::RngWittVecElt) -> RngWittVecElt
{The sum of x and y.}
    CheckSameRing(x, y);
    W := x`Parent;
    if IsFFRing(W) then
        return FFOp(W, func< s | s[1] + s[2] >, [x, y]);
    end if;
    ComputeTables(W);
    return MakeElt(W, WittSumEta(x`Coords, y`Coords, W`Eta));
end intrinsic;


intrinsic '-'(x::RngWittVecElt) -> RngWittVecElt
{The negative of x.}
    W := x`Parent;
    if Characteristic(W`BaseRing) ne 2 then
        return MakeElt(W, [ -a : a in x`Coords ]);
    end if;
    if IsFFRing(W) then
        return FFOp(W, func< s | -s[1] >, [x]);
    end if;
    ComputeTables(W);
    return MakeElt(W, WittNegEta(x`Coords, W`Eta));
end intrinsic;


intrinsic '-'(x::RngWittVecElt, y::RngWittVecElt) -> RngWittVecElt
{The difference of x and y.}
    CheckSameRing(x, y);
    W := x`Parent;
    if IsFFRing(W) then
        return FFOp(W, func< s | s[1] - s[2] >, [x, y]);
    end if;
    return x + (-y);
end intrinsic;


intrinsic '*'(x::RngWittVecElt, y::RngWittVecElt) -> RngWittVecElt
{The product of x and y.}
    CheckSameRing(x, y);
    W := x`Parent;
    if IsFFRing(W) then
        return FFOp(W, func< s | s[1] * s[2] >, [x, y]);
    end if;
    ComputeTables(W);
    return MakeElt(W, WittProdEta(x`Coords, y`Coords, W`Eta));
end intrinsic;


intrinsic Inverse(x::RngWittVecElt) -> RngWittVecElt
{The multiplicative inverse of x (if it exists).}
    W := x`Parent;
    require IsUnit(x): "The Witt vector is not invertible.";
    if IsFFRing(W) then
        return FFOp(W, func< s | 1/s[1] >, [x]);
    end if;
    ComputeTables(W);
    return FromCoords(W, WittInvEta(x`Coords, W`Eta),
                      "The Witt vector is not invertible.");
end intrinsic;


intrinsic '/'(x::RngWittVecElt, y::RngWittVecElt) -> RngWittVecElt
{The quotient of x by y (if it exists).}
    CheckSameRing(x, y);
    W := x`Parent;
    require IsUnit(y): "The Witt vector is not invertible.";
    if IsFFRing(W) then
        return FFOp(W, func< s | s[1] / s[2] >, [x, y]);
    end if;
    return x * Inverse(y);
end intrinsic;


intrinsic '^'(x::RngWittVecElt, k::RngIntElt) -> RngWittVecElt
{The k-th power of x (for k < 0, x must be invertible).}
    W := x`Parent;
    if IsFFRing(W) then
        if k lt 0 then
            require IsUnit(x): "The Witt vector is not invertible.";
        end if;
        return FFOp(W, func< s | s[1]^k >, [x]);
    end if;
    if k eq 0 then
        return One(W);
    end if;
    if k lt 0 then
        x := Inverse(x);
        k := -k;
    end if;
    ComputeTables(W);
    return MakeElt(W, WittPowerGT(x`Coords, k : choice:=W`Choice,
                                  pols:=TablePols(W), bintab:=TableBinTab(W)));
end intrinsic;


// operations with integers

intrinsic '+'(x::RngWittVecElt, k::RngIntElt) -> RngWittVecElt
{x + k.}
    return x + x`Parent!k;
end intrinsic;

intrinsic '+'(k::RngIntElt, x::RngWittVecElt) -> RngWittVecElt
{k + x.}
    return x`Parent!k + x;
end intrinsic;

intrinsic '-'(x::RngWittVecElt, k::RngIntElt) -> RngWittVecElt
{x - k.}
    return x - x`Parent!k;
end intrinsic;

intrinsic '-'(k::RngIntElt, x::RngWittVecElt) -> RngWittVecElt
{k - x.}
    return x`Parent!k - x;
end intrinsic;

intrinsic '*'(x::RngWittVecElt, k::RngIntElt) -> RngWittVecElt
{x * k.}
    return x * x`Parent!k;
end intrinsic;

intrinsic '*'(k::RngIntElt, x::RngWittVecElt) -> RngWittVecElt
{k * x.}
    return x`Parent!k * x;
end intrinsic;

intrinsic '/'(x::RngWittVecElt, k::RngIntElt) -> RngWittVecElt
{x / k.}
    return x / x`Parent!k;
end intrinsic;

intrinsic '/'(k::RngIntElt, x::RngWittVecElt) -> RngWittVecElt
{k / x.}
    return x`Parent!k / x;
end intrinsic;



// /////////////////////////////////////////////////
// GREENBERG TRANSFORM
// /////////////////////////////////////////////////

// GT of f (in the format of GT) in W, evaluated at vvars (if not empty)
function GTinW(W, f, vvars)
    ComputeTables(W);
    return GT(f : choice:=W`Choice, pols:=TablePols(W), bintab:=TableBinTab(W),
              vvars:=vvars);
end function;


// converts a polynomial f in two variables over the integers to the
// format of GT, for W
function GTFormInt(W, f)
    error if Rank(Parent(f)) ne 2, "The polynomial must have two variables.";
    ok, g := IsCoercible(PolynomialRing(Integers(), 2), f);
    error if not ok, "The polynomial must have integer coefficients.";
    return Pol_GT_Form(g, Characteristic(W`BaseRing), W`n);
end function;


intrinsic GT(f::RngMPolElt, W::RngWittVec) -> SeqEnum
{The Greenberg transform of the polynomial f in two variables, with
integer coefficients, for W: the polynomials (in x0, ..., xn, y0, ..., yn)
giving the coordinates of f((x0, ..., xn), (y0, ..., yn)).}
    return GTinW(W, GTFormInt(W, f), []);
end intrinsic;


intrinsic GT(f::RngMPolElt, x::RngWittVecElt, y::RngWittVecElt) -> RngWittVecElt
{The value f(x, y) for the polynomial f in two variables with integer
coefficients and x, y in the same ring of Witt vectors, computed with
the Greenberg transform.}
    CheckSameRing(x, y);
    W := x`Parent;
    return FromCoords(W, GTinW(W, GTFormInt(W, f), x`Coords cat y`Coords),
                      "Could not coerce the result to the base ring.");
end intrinsic;


intrinsic GT(f::RngUPolElt, x::RngWittVecElt) -> RngWittVecElt
{The value f(x) for the polynomial f in one variable with integer
coefficients, computed with the Greenberg transform.}
    W := x`Parent;
    P2<X,Y> := PolynomialRing(Integers(), 2);
    ok, g := IsCoercible(PolynomialRing(Integers()), f);
    require ok: "The polynomial must have integer coefficients.";
    return GT(Evaluate(g, X), x, Zero(W));
end intrinsic;


intrinsic GT(f::SeqEnum, x::RngWittVecElt, y::RngWittVecElt) -> RngWittVecElt
{The value f(x, y), computed with the Greenberg transform, where
f = [ ..., [* c, i, j *], ... ] represents the sum of the terms
c*x^i*y^j, with c an element of the ring of Witt vectors of x and y
(or an integer).}
    CheckSameRing(x, y);
    W := x`Parent;
    form := [ [* Eltseq(W!t[1]), t[2], t[3] *] : t in f ];
    return FromCoords(W, GTinW(W, form, x`Coords cat y`Coords),
                      "Could not coerce the result to the base ring.");
end intrinsic;
