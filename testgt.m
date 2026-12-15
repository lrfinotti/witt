// Compare the Greenberg transform with direct computations.
// (testall.m has a faster version of this test.)

AttachSpec("witt.spec");

p:=5;

F:=GF(p);

f:=[ [* [ F!1, F!0, F!2 ], 1, 2 *], [* [ F!1, F!1, F!1 ], 3, 2 *] ];


pols:=etapols(p,2);

PR<x0,x1,x2,y0,y1,y2>:=PolynomialRing(F,6);
x:=[ x0, x1, x2 ];
y:=[ y0, y1, y2 ];
ff:=WittProd([ F!1, F!0, F!2 ], x : pols:=pols);
y2:=WittProd(y,y : pols:=pols);
ff:=WittProd( ff, y2 : pols:=pols);
x3:=WittProd(x,x : pols:=pols);
x3:=WittProd(x3,x : pols:=pols);
tmp:=WittProd( [ F!1, F!1, F!1 ], x3 : pols:=pols);
tmp:=WittProd( tmp, y2 : pols:=pols);
ff:=WittSum(ff, tmp : pols:=pols);
gg:=GT(f);
ff eq [ PR!term : term in gg ];



f:=[ [* [ F!1, F!0, F!2, F!1 ], 1, 0 *], [* [ F!0, F!2, F!1, F!0 ], 2 , 2 *],
[* [ F!1, F!1, F!1, F!2 ], 3, 2 *] ];

gg:=GT(f);

pols:=etapols(p,3);
PR<x0,x1,x2,x3,y0,y1,y2,y3>:=PolynomialRing(F,8);
x:=[ x0, x1, x2, x3 ];
y:=[ y0, y1, y2, y3 ];
ff:=WittProd([ F!1, F!0, F!2, F!1 ], x : pols:=pols);
x2:=WittProd(x,x : pols:=pols);
y2:=WittProd(y,y : pols:=pols);
tmp:=WittProd( x2, y2 : pols:=pols);
tmp:=WittProd([ F!0, F!2, F!1, F!0 ], tmp : pols:=pols);
ff:=WittSum(ff, tmp : pols:=pols);
tmp:=WittProd(x, x2 : pols:=pols);
tmp:=WittProd(tmp, y2 : pols:=pols);
tmp:=WittProd(tmp, [ F!1, F!1, F!1, F!2 ] : pols:=pols);
ff:=WittSum(ff, tmp : pols:=pols);
ff eq [ PR!term : term in gg ];
