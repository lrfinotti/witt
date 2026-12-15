// Benchmark: compare GT2 and GT3 evaluated at random vectors.

AttachSpec("witt.spec");

P<x,y>:=PolynomialRing(Integers(),2);

f:=x^10-5*x^2+x-1;
//f:=x^3*y + y^2 -5*x + 2*y -1;

p:=7;
k:=3;
n:=7;
ff:=Pol_GT_Form(f,p,n);
F:=GF(p^k);
v:=[ Random(F) : i in [0..n] ];
w:=[ Random(F) : i in [0..n] ];


time tab:=bin_tab(10,p^(n+1));


time gt1:=GT2(ff : tab:=tab, vvars:=v cat w );
time gt2:=GT3(ff : tab:=tab, vvars:=v cat w );


PP:=Parent(gt1[1]);
gt1 eq [ PP!xx : xx in gt2 ];
