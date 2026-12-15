p:=7;
F<a0,b0> := RationalFunctionField(GF(p), 2);

load "lift_ed.m";
n := 3;

A, B, X, Y := lift_ted(a0, b0, n: timeit:=true);

load "lift_ed_pol.m";

AA, BB, XX, YY := lift_ted(a0, b0, n: timeit:=true);
