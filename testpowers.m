// Compare WittPower (with each choice) with repeated products.

AttachSpec("witt.spec");

p:=3;
m:=5;
F:=GF(p^m);
n:=5;
v:=[ Random(F) : i in [0..n] ];
k:=4;

// over a finite field, WittPower uses p-adic numbers
v2:=v;
for i in [2..k] do
    v2:=WittProd(v2,v);
end for;
WittPower(v,k) eq v2;

// in a polynomial ring it uses the Greenberg transform
PR:=PolynomialRing(F);
vg:=[ PR!x : x in v ];
pols:=etapols(p,n);
bintab:=BinTab(p,n);
for c in [1,2,3] do
    [ F!x : x in WittPower(vg,k : choice:=c, pols:=pols, bintab:=bintab) ] eq v2;
end for;
