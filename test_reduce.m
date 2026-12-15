load 'lift_ed.m';

p:=5;
F<a0,b0>:=RationalFunctionField(GF(p),2);
PR<x0,y0,z0,w0>:=PolynomialRing(F,4);
CurveEq := b0^2*x0^2 + y0^2 - 1 - a0*x0^2*y0^2;
Q<xx0, yy0>:=quo<PR | CurveEq>;


f:=x0^5*y0^4*z0*w0^2 + 3*x0^7*w0 + 2*x0^3*y0*z0 + x0*y0^8*w0^5 + x0^10*y0^2 + x0^12*y0^7 + a0*x0^11*y0^8 + w0 + z0*w0^3;


print "My reduction:";
t := Cputime();
g := reduce_pol(f,a0,b0);
print g;
print "Time: ", Cputime(t);

print "Magma's reduction:";
t := Cputime();
h := PR!(Q!f);
print h;
print "Time: ", Cputime(t);

print "Equal:", g eq h;
