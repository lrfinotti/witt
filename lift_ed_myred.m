// Computes the canonical lifting of an Elliptic Curve in Edwards Form
// by way of computing the coefficients

// we need the functions for the Greenberg transform
load "gt.m"; // which loads etas.m, and witt_gen.m

function my_int(f, var)
    // formal integral of polynomials
    // var: number for the variable of integration
    deg:=Degree(f);
    P:=Parent(f);
    p:=Characteristic(P);
    res:=0;
    for d in [0..deg] do
        if ((d+1) mod p) ne 0 then
            res+:=Coefficient(f,var,d)/(d+1)*(P.var)^(d+1);
        end if;
    end for;
    return res;

end function;


function my_x_int(f)
    return my_int(f, 1);
end function;

function my_y_int(f)
    return my_int(f, 2);
end function;

/* // Does not seem to be necessary: use reduction modulo ideal instead. */
function reduce_pol2(f, a0, b0)
    // reduce polynomial f module b0^2*x0^2 + y0^2 - 1 - a0*x0^2y0^2
    // the result should be of the form f1(x0) + f2(y0) + x0*f3(y0) + y0*f4(x0)
    //
    // NOTE: this seems to be the same as reducing modulo the equation in Magma,
    // which should be faster!!!
    P := Parent(f);
    x0 := P.1;
    y0 := P.2;

    repl_pol := b0^2/a0*x0^2 + y0^2/a0 - 1/a0;

    res := 0;
    g := f;
    // let's add the "good" terms to the result
    while g ne 0 do
        good_terms := 0;
        for mon in Monomials(g) do
            if (Degree(mon,1) eq 0) or (Degree(mon,2) eq 0) or (Degree(mon,1) eq 1)
                or (Degree(mon,2) eq 1) then
                good_terms +:= MonomialCoefficient(g, mon)*mon;
            end if;
        end for;

        g -:= good_terms; // "bad terms"
        res +:= good_terms;

        // let's remove some bad terms from g
        newg := 0;
        for mon in Monomials(g) do
            m := Degree(mon,1);
            n := Degree(mon,2);
            minexp := Minimum(m div 2, n div 2);

            newmon := P!(mon/((x0*y0)^(2*minexp)));

            newg +:= MonomialCoefficient(g, mon)*newmon*repl_pol^minexp;
        end for;

        g:=newg;
    end while;

    return res;
end function;

function reduce_pol_old(f, a0, b0)
    P := Parent(f);
    x0 := P.1;
    y0 := P.2;
    g := b0^2*x0^2 + y0^2 - (1 + a0*x0^2*y0^2);
    Q := quo<P | g>;
    return P!(Q!f);
end function;


function reduce_pol(f, a0, b0, cache)
    // chache has cahce of valus for polynomials

    // already in proper form
    if (Degree(f, 1) le 1) or (Degree(f, 2) le 1) then
        return f, cache;
    end if;

    P := Parent(f);
    p := Characteristic(P);
    x0 := P.1;
    y0 := P.2;

    repl_pol := b0^2/a0*x0^2 + y0^2/a0 - 1/a0;

    res := 0;
    for mon in Monomials(f) do
        coef := MonomialCoefficient(f, mon);
        degx := Degree(mon, 1);
        degy := Degree(mon, 2);

       if (degx le 1) or (degy le 1) then
            res +:= coef*mon;
       else
           if IsDefined(cache, [degx, degy]) then
               res +:= coef*cache[[degx, degy]];
           else
               if degx eq degy then
                   mon_res, cache := $$(P.1^(degx-1) * P.2^(degx-1), a0, b0, cache);
                   mon_res, cache := $$(x0*y0*mon_res, a0, b0, cache);
                   cache[[degx, degx]] := mon_res;
                   res +:= coef*mon_res;
               elif degx gt degy then
                   d := degx - degy;
                   t_res, cache := $$(P.1^degy * P.2^degy, a0, b0, cache);
                   mon_res, cache := $$(x0^d*t_res, a0, b0, cache);
                   cache[[degx, degy]] := mon_res;
                   res +:= coef*mon_res;
               else
                   d := degy - degx;
                   t_res, cache := $$(P.1^degx * P.2^degx, a0, b0, cache);
                   mon_res, cache := $$(y0^d*t_res, a0, b0, cache);
                   cache[[degx, degy]] := mon_res;
                   res +:= coef*mon_res;
               end if;
           end if;
       end if;
    end for;

    return res, cache;
end function;


function split_pol(f)
    P:=Parent(f);
    f1 := Coefficient(f, 2, 0);  // no y
    f2 := Coefficient(f, 1, 0) - ConstantTerm(f); // no x
    tmp := Coefficient(f, 1, 1);
    f3 := P.1*(tmp - ConstantTerm(tmp));
    tmp := Coefficient(f, 2, 1);
    f4 := P.2*(tmp - ConstantTerm(tmp) - Term(tmp, 1, 1));
    return f1, f2, f3, f4;
end function;

/* cache := AssociativeArray(); */
/* cache[[2,2]] := (b0^2*x0^2 + y0^2 - 1)/a0; */
function reduce_mon(mon, cache)
    P:=Parent(mon);
    p:=Characteristic(P);
    x0:=P.1;
    y0:=P.2;
    degx:=Degree(mon, 1);
    degy:=Degree(mon, 2);

    if degx le 1 or degy le 1 then
        return mon, cache;
    end if;

    if IsDefined(cache, [degx, degy]) then
        return cache[[degx, degy]], cache;
    end if;

    M := Max(degx, degy);

    for i in [3..M] do
        if not [2, i] in Keys(cache) then
            f1, f2, f3, f4 := split_pol(cache[[2,i-1]]);
            tres:=y0*(f1 + f2 + f3);
            if f4 ne 0 then
                tres+:=&+[MonomialCoefficient(f4, nmon)*cache[[Degree(nmon,1), 2]] : nmon in Monomials(f4)];
            end if;
            cache[[2, i]]:=tres;
        end if;
        if not [i, 2] in Keys(cache) then
            f1, f2, f3, f4 := split_pol(cache[[i-1,2]]);
            tres:=x0*(f1 + f2 + f4);
            if f3 ne 0 then
            tres+:=&+[MonomialCoefficient(f3, nmon)*cache[[2, Degree(nmon,2)]] : nmon in Monomials(f3)];
            end if;
            cache[[i, 2]]:=tres;
        end if;
    end for;

    if degx le degy then
        for i in [3..degx]  do
            if not [i,degy] in Keys(cache) then
                f1, f2, f3, f4 := split_pol(cache[[i-1,degy]]);
                tres:=x0*(f1 + f2 + f4);
                for nmon in Monomials(f3) do
                    nterm, _ := reduce_mon(x0*nmon, cache);
                    nterm*:=MonomialCoefficient(f3, nmon);
                    tres+:=nterm;
                end for;
                cache[[i, degy]]:=tres;
            end if;
        end for;
    else
        for i in [3..degy]  do
            if not [degx,i] in Keys(cache) then
                f1, f2, f3, f4 := split_pol(cache[[degx,i-1]]);
                tres:=y0*(f1 + f2 + f3);
                for nmon in Monomials(f4) do
                    nterm, _ := reduce_mon(y0*nmon, cache);
                    nterm*:=MonomialCoefficient(f4, nmon);
                    tres+:=nterm;
                end for;
                cache[[degx,i]]:=tres;
            end if;
        end for;
    end if;

    return cache[[degx, degy]], cache;
end function;


/* cache := AssociativeArray(); */
/* cache[[2,2]] := (b0^2*x0^2 + y0^2 - 1)/a0; */
function reduce_monh(mon, cache)
    P:=Parent(mon);
    p:=Characteristic(P);
    x0:=P.1;
    y0:=P.2;
    degx:=Degree(mon, 1);
    degy:=Degree(mon, 2);

    if degx le 1 or degy le 1 then
        return mon, cache;
    end if;

    if IsDefined(cache, [degx, degy]) then
        return cache[[degx, degy]], cache;
    end if;

    M := Max(degx, degy);

    for i in [3..M] do
        if not [2, i] in Keys(cache) then
            f1, f2, f3, f4 := split_pol(cache[[2,i-1]]);
            tres:=y0*(f1 + f2 + f3);
            if f4 ne 0 then
                tres+:=&+[MonomialCoefficient(f4, nmon)*cache[[Degree(nmon,1), 2]] : nmon in Monomials(f4)];
            end if;
            cache[[2, i]]:=tres;
        end if;
        if not [i, 2] in Keys(cache) then
            f1, f2, f3, f4 := split_pol(cache[[i-1,2]]);
            tres:=x0*(f1 + f2 + f4);
            if f3 ne 0 then
            tres+:=&+[MonomialCoefficient(f3, nmon)*cache[[2, Degree(nmon,2)]] : nmon in Monomials(f3)];
            end if;
            cache[[i, 2]]:=tres;
        end if;
    end for;

    if degx le degy then
        for i in [3..degx]  do
            if not [i,degy] in Keys(cache) then
                f1, f2, f3, f4 := split_pol(cache[[i-1,degy]]);
                tres:=x0*(f1 + f2 + f4);
                for nmon in Monomials(f3) do
                    nterm, _ := reduce_mon(x0*nmon, cache);
                    nterm*:=MonomialCoefficient(f3, nmon);
                    tres+:=nterm;
                end for;
                cache[[i, degy]]:=tres;
            end if;
        end for;
    else
        for i in [3..degy]  do
            if not [degx,i] in Keys(cache) then
                f1, f2, f3, f4 := split_pol(cache[[degx,i-1]]);
                tres:=y0*(f1 + f2 + f3);
                for nmon in Monomials(f4) do
                    nterm, _ := reduce_mon(y0*nmon, cache);
                    nterm*:=MonomialCoefficient(f4, nmon);
                    tres+:=nterm;
                end for;
                cache[[degx,i]]:=tres;
            end if;
        end for;
    end if;

    return cache[[degx, degy]], cache;
end function;


function reduce_pol_mon(f, cache)
    if Degree(f, 1) le 1 or Degree(f, 2) le 1 then
        return f, cache;
    end if;

    res := 0;
    /* res := ConstantTerm(f); */
    /* f -:= res; */
    for mon in Reverse(Monomials(f)) do
        if Degree(mon, 1) le 1 or Degree(mon, 2) le 1 then
            res +:= MonomialCoefficient(f, mon)*mon;
        else
            mres, cache := reduce_monh(mon, cache);
            res +:= MonomialCoefficient(f, mon)*mres;
        end if;
    end for;

    return res, cache;
end function;


function lift_ted(a0, b0, n : pols:=[], verb:=true, minimal:=false, timeit:=false)
    // Lift twisted Edwards curve.
    // Note: makes b = (b0, 0, 0, ...)

    if timeit then
        totaltime:=Cputime();
    end if;


    F:=Universe([a0,b0]);
    p:=Characteristic(F);

    if #pols eq 0 then
        pols:=etapols(p,n);
    end if;

    Pres<x0,y0>:=PolynomialRing(F,2);

    resa:=[a0];
    resb:=[b0];
    resx:=[x0];
    resy:=[y0];


    xf:=(b0^2*x0^2-1)*(a0*x0^2-1); // Important Equation used in derivative of x_n

    ff:=xf^((p-1) div 2);

    HI:=F!(Coefficient(ff, 1, p-1)); //Hasse Invaraint

    if HI eq 0 then
            return "This Curve is not Ordinary";
    end if;


    //main loop
    for i in [1..n] do
        if verb or timeit then
            print "# ################################################ #";
            print "Working on i equals: ", i;
            print "";
        end if;

        if timeit then
            ti:=Cputime();
        end if;

        // necessary variables
        // we only need the coefficients below the degree of the derivative
        // We also only need ODD powers!
        M:=p^(i-1);

        Pi:=PolynomialRing(F,2 + 1 + M + 1);
        // x_0, y_0, a_n, c_i's, (recall c_0=0)
        // plus one additional variable to help with inverses in the computation
        // of higher degree terms

        // a temporary power of f to help compute x_i's:
        if i eq 1 then
                tmppf:=ff;
        else
                tmppf:=tmppf^p*ff;
        end if;

        if verb or timeit then
            print "Computing Fi.";
            print "";
        end if;

        if timeit then
            t:=Cputime();
        end if;


        xi:= HI^(-(p^i-1) div (p-1))*tmppf - x0^(p^i-1);
        if i gt 1 then
                xi-:=&+[ resx[j+1]^(p^(i-j)-1)*Derivative(resx[j+1],1) :
                        j in [1..(i-1)] ];
        end if;

        xi:=my_x_int(xi);
        xi:=Evaluate(xi,[Pi.1,Pi.2]);

        xi+:=&+[ Pi.(3+j)*(Pi.1)^((2*j-1)*p) : j in [1..M] ];

        // get yi from xi
        yi := &+[ b0^(p^i-j)*Coefficient(xi, 1, j) * (Pi.2)^j : j in [0..Degree(xi, 1)]];

        if verb or timeit then
            print "    Done with derivative.";
            if timeit then
                print "    Time: ", Cputime(t);
                t:=Cputime();
                print "";
            end if;
        end if;


        // print xi;
        // print yi;

        // find higher degree terms
        if (i gt 1) and (not minimal) then
            // to invert
            Fi := FieldOfFractions(Pi);

            vx:=[ Fi!Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [Fi.(M+4)];

            // xi
            vinvi:=WittInv(vx : pols:=pols)[i+1];
            num:=Pi!Numerator(vinvi);
            den:=Pi!Denominator(vinvi);

            rem_terms:=Coefficient(num,Pi.(M+4),0); // terms without xi

            degn:=Degree(Coefficient(num,Pi.(M+4),1),1);
            degd := Degree(den,Pi.1);

            for k in [((degd-degn) div p)..((i+1)*p^(i-1)-i*p^(i-2))] do
                cur_coef := Coefficient(rem_terms,1,k*p+degn);
                xi +:= cur_coef*(Pi.1)^(k*p);
                yi +:= b0^(p^i - k*p)*cur_coef*(Pi.2)^(k*p);
            end for;
        end if;

        if verb or timeit then
            print "    Done with higher degrees.";
            if timeit then
                print "    Time: ", Cputime(t);
                t:=Cputime();
                print "";
            end if;
        end if;

        va:=[ Pi!x : x in resa ] cat [Pi.3];
        // vb:=[ Pi!x : x in resb ] cat [0];
        vb:=[Pi!b0] cat [Pi!0 : j in [1..i]];
        // vb2:=WittPower(vb, 2 : pols:=pols);
        vb2:=[Pi!b0^2] cat [Pi!0 : j in [1..i]];;
        vx:=[ Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [xi];
        vy:=[ Evaluate(y,[Pi.1,Pi.2]) : y in resy ] cat [yi];
        vone:=[Pi!1] cat [ Pi!0 : j in [1..i]];

        vvars:=vx cat vy;


        // Compute the Greenberg Transform
        if verb or timeit then
            print "Computing the GT.";
            if timeit then
                t:=Cputime();
            end if;
        end if;

        LeftGT:=GT( [[* vb2,2,0 *], [* vone,0,2 *]] : pols:=pols, vvars:=vvars);
        RightGT:=GT( [[* va,2,2 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);

        difference:=RightGT[i+1] - LeftGT[i+1];

        // We need to add the extra conditions from tau(0,1)=(0,1)
        maxd := Degree(difference,1);

        difference +:= Evaluate(yi, Pi.2, 1)*Pi.1^(maxd + 1);

        // Satisfied by the symmetry: x -> y/b, y -> x*b.
        // Now tau((1/b0,0)) = (1/b, 0)
        // extra_term := WittInv(vb : pols:=pols)[i+1];
        /* extra_term := Pi!0; */
        /* difference +:= (Evaluate(xi, Pi.1, 1/b0) - extra_term)*Pi.1^(maxd + 2); */

        if verb or timeit then
            print "    Done actual GT.";
            if timeit then
                print "    Time: ", Cputime(t);
                t:=Cputime();
                print "";
            end if;
        end if;


        if verb or timeit then
            print "    Reducing.";
            if timeit then
                t:=Cputime();
            end if;
        end if;

        // put in reduced form
        difference:=reduce_pol(difference, a0, b0);

        if verb or timeit then
            print "    Done with reducing.";
            if timeit then
                print "    Time: ", Cputime(t);
                t:=Cputime();
                print "";
            end if;
        end if;

        /* for xx in [4..(3+M)] do */
        /*     print Coefficient(difference, xx, 1); */
        /* end for; */

        if verb or timeit then
            print "Done with GT.";
            /* if timeit then */
            /*     print "Time: ", Cputime(t); */
            /*     t:=Cputime(); */
            print "";
        end if;

        if verb or timeit then
            print "Setting and solving the system.";
        end if;

       // collect the coefficients, which then have to be zero
        eqts:=[];
        for coefx in Coefficients(difference, Pi.1) do
            for coefxy in Coefficients(coefx, Pi.2) do
                if coefxy ne 0 then
                    Append(~eqts, coefxy);
                end if;
            end for;
        end for;

        neqts:=#eqts;

        print "------------------------------------------------------------------";
        print "System has", 3+M, "variables and", neqts, "equations.";
        print "------------------------------------------------------------------";

        // print eqts;

        Mat:=Matrix(F,1 + M,neqts,
                [[Coefficient(eqts[j],k+2,1) : j in [1..neqts]]
                        : k in [1..(1+M)]]);

        vec:=Vector(F,
                 [ -Evaluate(eqts[j], [ 0 : k in [1..(3+M+1)] ]) : j in [1..neqts] ]);

        if verb or timeit then
            print "Solving the system";
        end if;

        vsol:=Solution(Mat,vec);

        //print vsol;

        // to convert solutions to Pres/F
        evalvec:=[x0,y0] cat [ vsol[j] : j in [1..1+M]] cat [0];

       // print #evalvec;

        Append(~resa,vsol[1]);
        Append(~resb,0);
        Append(~resx,Evaluate(xi,evalvec));
        Append(~resy,Evaluate(yi,evalvec));

        if verb or timeit then
            print "Done solving the system.";
            if timeit then
                print "Time: ", Cputime(t);
                t:=Cputime();
                print "";
            end if;
        end if;

        if verb or timeit then
            print "";
            print "";
            print "Done with i = ", i;
            if timeit then
                print "Time: ", Cputime(ti);
                ti:=Cputime();
                print "";
                print "";
            end if;
        end if;

    end for;

    if timeit then
        print "Total time: ", Cputime(totaltime);
        t:=Cputime();
        print "";
    end if;

    return resa, resb, resx, resy;
end function;




function lift_ed(a0, n : pols:=[], verb:=true, minimal:=false, timeit:=false)

    F:=Parent(a0);
    p:=Characteristic(F);

    if #pols eq 0 then
            pols:=etapols(p,n);
    end if;

    Pres<x0,y0>:=PolynomialRing(F,2);

    resa:=[a0];
    resx:=[x0];
    resy:=[y0];


    xf:=(x0^2-1)*(a0*x0^2-1); // Important Equation used in derivative of x_n

    ff:=xf^((p-1) div 2);

    HI:=F!(Coefficient(ff, 1, p-1)); //Hasse Invaraint

    if HI eq 0 then
            return "This Curve is not Ordinary";
    end if;


    //main loop
    for i in [1..n] do
        if verb or timeit then
            print "Working on i equals: ", i;
        end if;

        // necessary variables
        // we only need the coefficients below the degree of the derivative
        // We also only need ODD powers!
        M:=p^(i-1);


        Pi:=PolynomialRing(F,2 + 1 + M + 1);
        // x_0, y_0, a_n, epsilon_i' (recall epsilon_0=delta_0=0)
        // plus one additional variable to help with inverses in the computation
        // of higher degree terms

        // a temporary power of f to help compute x_i's and y_i's:
        if i eq 1 then
                tmppf:=ff;
        else
                tmppf:=tmppf^p*ff;
        end if;

        // compute x_i
        xi:= HI^(-(p^i-1) div (p-1))*tmppf - x0^(p^i-1);
        if i gt 1 then
                xi-:=&+[ resx[j+1]^(p^(i-j)-1)*Derivative(resx[j+1],1) :
                        j in [1..(i-1)] ];
        end if;

        print "i = ", i, "; deg der = ", Degree(xi, 1);

        xi:=my_x_int(xi);


        yi:=Evaluate(xi,[Pi.2,Pi.1]);
        xi:=Evaluate(xi,[Pi.1,Pi.2]);

        // NOT YET: will make epsilon_(p^(n-1))=0
        // we have epsilon_0 = 0
        // xi+:=&+[ Pi.(5+j)*(Pi.1)^(p*j) : j in [1..M] | j ne p^(i-1) ];
        xi+:=&+[ Pi.(3+j)*(Pi.1)^((2*j-1)*p) : j in [1..M] ];
        yi+:=&+[ Pi.(3+j)*(Pi.2)^((2*j-1)*p) : j in [1..M] ];



        // find higher degree terms
        if (i gt 1) and (not minimal) then

            if verb or timeit then
                print "Computing higher degree terms.";
            end if;

            if timeit then
                t:=Cputime();
            end if;

            // to invert
            Fi := FieldOfFractions(Pi);

            vx:=[ Fi!Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [Fi.(M+4) ];

            // xi
            vinvi:=WittInv(vx : pols:=pols)[i+1];
            num:=Pi!Numerator(vinvi);
            den:=Pi!Denominator(vinvi);

            rem_terms:=Coefficient(num,Pi.(M+4),0); // terms without xi

            degn:=Degree(Coefficient(num,Pi.(M+4),1),1);
            degd := Degree(den,Pi.1);

            for k in [((degd-degn) div p)..((i+1)*p^(i-1)-i*p^(i-2))] do
                xi +:= Coefficient(rem_terms,1,k*p+degn)*(Pi.1)^(k*p);
                yi +:= Coefficient(rem_terms,1,k*p+degn)*(Pi.2)^(k*p);
            end for;
            print "===", (degd - degn) div p;

            if timeit then
                print "Total time: ", Cputime(t);
                print "";
            end if;


        end if;


        va:=[ Pi!x : x in resa ] cat [Pi.3];
        vx:=[ Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [xi];
        vy:=[ Evaluate(y,[Pi.1,Pi.2]) : y in resy ] cat [yi];
        vone:=[Pi!1] cat [ Pi!0 : j in [1..i]];

        // only x^2 and y^2 show up...
        vx2:=WittPower(vx,2 : pols:=pols);
        vy2:=[ Evaluate(x,[Pi.2,Pi.1] cat [Pi.j : j in [3..(M+4)]]) : x in vx2 ];

        // vvars:=vx cat vy;
        vvars:=vx2 cat vy2;

        // Compute the Greenberg Transform
        if verb or timeit then
            print "Computing the GT.";
        end if;

        if timeit then
            t:=Cputime();
        end if;


        // LeftGT:=GT( [[* vone,2,0 *], [* vone,0,2 *]] : pols:=pols, vvars:=vvars);
        // RightGT:=GT( [[* va,2,2 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);
        LeftGT:=GT( [[* vone,1,0 *], [* vone,0,1 *]] : pols:=pols, vvars:=vvars);
                RightGT:=GT( [[* va,1,1 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);

        if timeit then
            print "Total time: ", Cputime(t);
            print "";
        end if;

        if timeit then
            print "Computing the equations.";
            t:=Cputime();
        end if;


        if timeit then
            print "    Difference...";
            t:=Cputime();
        end if;

        difference:=RightGT[i+1] - LeftGT[i+1];

        if timeit then
            print "    Time: ", Cputime(t);
            print "";
        end if;

        // We need to add the extra conditions from tau(0,1)=(0,1)
        maxd := Degree(difference,1);

        // this adds that xi(1) = yi(1) = 0
        difference +:= Evaluate(xi, Pi.1, 1)*Pi.1^(maxd + 1);

        // mod out by the curve -- this does the job of reducing
        CurveEq := (Pi.1)^2 + (Pi.2)^2 - 1 - a0*(Pi.1)^2*(Pi.2)^2;
        Qi:=quo<Pi | CurveEq>;

        if timeit then
            print "    Reducing...";
            t:=Cputime();
        end if;

        difference := Pi!(Qi!difference);

        if timeit then
            print "    Time: ", Cputime(t);
            print "";
        end if;


        if timeit then
            print "    Matrix/vector...";
            t:=Cputime();
        end if;

        // collect the coefficients, which then have to be zero
        eqts:=[];
        for coefx in Coefficients(difference, Pi.1) do
            for coefxy in Coefficients(coefx, Pi.2) do
                if coefxy ne 0 then
                    Append(~eqts, coefxy);
                end if;
            end for;
        end for;

        neqts:=#eqts;

        Mat:=Matrix(F,1 + M,neqts,
                [[Coefficient(eqts[j],k+2,1) : j in [1..neqts]]
                        : k in [1..(1+M)]]);

        vec:=Vector(F,
                    [ -Evaluate(eqts[j], [ 0 : k in [1..(3+M+1)] ]) : j in [1..neqts] ]);

        if timeit then
            print "    Time: ", Cputime(t);
        end if;


        if timeit then
            print "Total time: ", Cputime(t);
            print "";
        end if;

        if verb or timeit then
            print "Solving the system";
        end if;

        if timeit then
            t:=Cputime();
        end if;

        vsol:=Solution(Mat,vec);

        // to convert solutions to Pres/F
        evalvec:=[x0,y0] cat [ vsol[j] : j in [1..1+M]] cat [0];

       // print #evalvec;

        Append(~resa,vsol[1]);
        Append(~resx,Evaluate(xi,evalvec));
        Append(~resy,Evaluate(yi,evalvec));

        if timeit then
            print "Total time: ", Cputime(t);
        end if;

    end for;

    return resa, resx, resy;

end function;




// ////////////////////////////////////////////////////////////////

function lift_ed2(a0, n : pols:=[], verb:=true, minimal:=false, timeit:=false)

    F:=Parent(a0);
    p:=Characteristic(F);

    if #pols eq 0 then
            pols:=etapols(p,n);
    end if;

    Pres<x0,y0>:=PolynomialRing(F,2);

    resa:=[a0];
    resx:=[x0];
    resy:=[y0];


    xf:=(x0^2-1)*(a0*x0^2-1); // Important Equation used in derivative of x_n

    ff:=xf^((p-1) div 2);

    HI:=F!(Coefficient(ff, 1, p-1)); //Hasse Invaraint

    if HI eq 0 then
            return "This Curve is not Ordinary";
    end if;


    //main loop
    for i in [1..n] do
        if verb or timeit then
            print "Working on i equals: ", i;
        end if;

        // necessary variables
        // we only need the coefficients below the degree of the derivative
        // We also only need ODD powers!
        M:=p^(i-1);


        Pi:=PolynomialRing(F,2 + 1 + M + 1);
        // x_0, y_0, a_n, epsilon_i' (recall epsilon_0=delta_0=0)
        // plus one additional variable to help with inverses in the computation
        // of higher degree terms

        // a temporary power of f to help compute x_i's and y_i's:
        if i eq 1 then
                tmppf:=ff;
        else
                tmppf:=tmppf^p*ff;
        end if;

        // compute x_i
        xi:= HI^(-(p^i-1) div (p-1))*tmppf - x0^(p^i-1);
        if i gt 1 then
                xi-:=&+[ resx[j+1]^(p^(i-j)-1)*Derivative(resx[j+1],1) :
                        j in [1..(i-1)] ];
        end if;

        xi:=my_x_int(xi);


        yi:=Evaluate(xi,[Pi.2,Pi.1]);
        xi:=Evaluate(xi,[Pi.1,Pi.2]);

        // NOT YET: will make epsilon_(p^(n-1))=0
        // we have epsilon_0 = 0
        // xi+:=&+[ Pi.(5+j)*(Pi.1)^(p*j) : j in [1..M] | j ne p^(i-1) ];
        xi+:=&+[ Pi.(3+j)*(Pi.1)^((2*j-1)*p) : j in [1..M] ];
        yi+:=&+[ Pi.(3+j)*(Pi.2)^((2*j-1)*p) : j in [1..M] ];



        // find higher degree terms
        if (i gt 1) and (not minimal) then

            if verb or timeit then
                print "Computing higher degree terms.";
            end if;

            if timeit then
                t:=Cputime();
            end if;

            // to invert
            Fi := FieldOfFractions(Pi);

            vx:=[ Fi!Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [Fi.(M+4) ];

            // xi
            vinvi:=WittInv(vx : pols:=pols)[i+1];
            num:=Pi!Numerator(vinvi);
            den:=Pi!Denominator(vinvi);

            rem_terms:=Coefficient(num,Pi.(M+4),0); // terms without xi

            degn:=Degree(Coefficient(num,Pi.(M+4),1),1);
            degd := Degree(den,Pi.1);

            for k in [((degd-degn) div p)..((i+1)*p^(i-1)-i*p^(i-2))] do
                xi +:= Coefficient(rem_terms,1,k*p+degn)*(Pi.1)^(k*p);
                yi +:= Coefficient(rem_terms,1,k*p+degn)*(Pi.2)^(k*p);
            end for;

            if timeit then
                print "Total time: ", Cputime(t);
                print "";
            end if;


        end if;


        // /////////////////////////////////////////////////////////////

        CurveEq := (Pi.1)^2 + (Pi.2)^2 - 1 - a0*(Pi.1)^2*(Pi.2)^2;
        Qi:=quo<Pi | CurveEq>;

        va:=[ Qi!x : x in resa ] cat [Qi.3];
        vx:=[ Evaluate(x,[Qi.1,Qi.2]) : x in resx ] cat [Qi!xi];
        vy:=[ Evaluate(y,[Qi.1,Qi.2]) : y in resy ] cat [Qi!yi];
        vone:=[Qi!1] cat [ Qi!0 : j in [1..i]];

        vx2:=WittPower(vx,2 : pols:=pols);
        vy2:=[ Evaluate(x,[Qi.2,Qi.1] cat [Qi.j : j in [3..(M+4)]]) : x in vx2 ];

        // vvars:=vx cat vy;
        vvars:=vx2 cat vy2;

        // Compute the Greenberg Transform
        if verb then
            print "Computing the GT.";
        end if;

        if timeit then
            t:=Cputime();
        end if;

        // LeftGT:=GT( [[* vone,2,0 *], [* vone,0,2 *]] : pols:=pols, vvars:=vvars);
        // RightGT:=GT( [[* va,2,2 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);
        LeftGT:=GT( [[* vone,1,0 *], [* vone,0,1 *]] : pols:=pols, vvars:=vvars);
        RightGT:=GT( [[* va,1,1 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);

        if timeit then
            print "Total time: ", Cputime(t);
            print "";
        end if;

        if timeit then
            print "Computing the equations.";
            t:=Cputime();
        end if;


        if timeit then
            print "    Difference...";
            t:=Cputime();
        end if;

        difference:=RightGT[i+1] - LeftGT[i+1];

         // We need to add the extra conditions from tau(0,1)=(0,1)
        maxd := Degree(difference,1);

        // this adds that xi(1) = yi(1) = 0
        difference +:= Qi!(Evaluate(yi, Pi.2, 1)*Pi.1^(maxd + 1));


        // put in reduced form
        // difference:=reduce_pol(difference, a0, b0);

        difference := Pi!difference;


        // /////////////////////////////////////////////////////////////


        if timeit then
            print "    Time: ", Cputime(t);
            print "";
        end if;


        if timeit then
            print "    Matrix/vector...";
            t:=Cputime();
        end if;

        // collect the coefficients, which then have to be zero
        eqts:=[];
        for coefx in Coefficients(difference, Pi.1) do
            for coefxy in Coefficients(coefx, Pi.2) do
                if coefxy ne 0 then
                    Append(~eqts, coefxy);
                end if;
            end for;
        end for;

        neqts:=#eqts;

        Mat:=Matrix(F,1 + M,neqts,
                [[Coefficient(eqts[j],k+2,1) : j in [1..neqts]]
                        : k in [1..(1+M)]]);

        vec:=Vector(F,
                    [ -Evaluate(eqts[j], [ 0 : k in [1..(3+M+1)] ]) : j in [1..neqts] ]);

        if timeit then
            print "    Time: ", Cputime(t);
        end if;


        if timeit then
            print "Total time: ", Cputime(t);
            print "";
        end if;

        if verb or timeit then
            print "Solving the system";
        end if;

        if timeit then
            t:=Cputime();
        end if;

        vsol:=Solution(Mat,vec);

        // to convert solutions to Pres/F
        evalvec:=[x0,y0] cat [ vsol[j] : j in [1..1+M]] cat [0];

       // print #evalvec;

        Append(~resa,vsol[1]);
        Append(~resx,Evaluate(xi,evalvec));
        Append(~resy,Evaluate(yi,evalvec));

        if timeit then
            print "Total time: ", Cputime(t);
        end if;

    end for;

    return resa, resx, resy;

end function;

// ////////////////////////////////////////////////////////////////



function lift_ed3(a0, n : pols:=[], verb:=true, minimal:=false, timeit:=false)

    F:=Parent(a0);
    p:=Characteristic(F);

    if #pols eq 0 then
            pols:=etapols(p,n);
    end if;

    Pres<x0,y0>:=PolynomialRing(F,2);

    resa:=[a0];
    resx:=[x0];
    resy:=[y0];


    xf:=(x0^2-1)*(a0*x0^2-1); // Important Equation used in derivative of x_n

    ff:=xf^((p-1) div 2);

    HI:=F!(Coefficient(ff, 1, p-1)); //Hasse Invaraint

    if HI eq 0 then
            return "This Curve is not Ordinary";
    end if;


    //main loop
    for i in [1..n] do
        if verb or timeit then
            print "Working on i equals: ", i;
        end if;

        // necessary variables
        // we only need the coefficients below the degree of the derivative
        // We also only need ODD powers!
        M:=p^(i-1);


        Pi:=PolynomialRing(F,2 + 1 + M + 1);
        // x_0, y_0, a_n, epsilon_i' (recall epsilon_0=delta_0=0)
        // plus one additional variable to help with inverses in the computation
        // of higher degree terms

        // a temporary power of f to help compute x_i's and y_i's:
        if i eq 1 then
                tmppf:=ff;
        else
                tmppf:=tmppf^p*ff;
        end if;

        // compute x_i
        xi:= HI^(-(p^i-1) div (p-1))*tmppf - x0^(p^i-1);
        if i gt 1 then
                xi-:=&+[ resx[j+1]^(p^(i-j)-1)*Derivative(resx[j+1],1) :
                        j in [1..(i-1)] ];
        end if;

        xi:=my_x_int(xi);


        yi:=Evaluate(xi,[Pi.2,Pi.1]);
        xi:=Evaluate(xi,[Pi.1,Pi.2]);

        // NOT YET: will make epsilon_(p^(n-1))=0
        // we have epsilon_0 = 0
        // xi+:=&+[ Pi.(5+j)*(Pi.1)^(p*j) : j in [1..M] | j ne p^(i-1) ];
        xi+:=&+[ Pi.(3+j)*(Pi.1)^((2*j-1)*p) : j in [1..M] ];
        yi+:=&+[ Pi.(3+j)*(Pi.2)^((2*j-1)*p) : j in [1..M] ];



        // find higher degree terms
        if (i gt 1) and (not minimal) then

            if verb or timeit then
                print "Computing higher degree terms.";
            end if;

            if timeit then
                t:=Cputime();
            end if;

            // to invert
            Fi := FieldOfFractions(Pi);

            vx:=[ Fi!Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [Fi.(M+4) ];

            // xi
            vinvi:=WittInv(vx : pols:=pols)[i+1];
            num:=Pi!Numerator(vinvi);
            den:=Pi!Denominator(vinvi);

            rem_terms:=Coefficient(num,Pi.(M+4),0); // terms without xi

            degn:=Degree(Coefficient(num,Pi.(M+4),1),1);
            degd := Degree(den,Pi.1);

            for k in [((degd-degn) div p)..((i+1)*p^(i-1)-i*p^(i-2))] do
                xi +:= Coefficient(rem_terms,1,k*p+degn)*(Pi.1)^(k*p);
                yi +:= Coefficient(rem_terms,1,k*p+degn)*(Pi.2)^(k*p);
            end for;

            if timeit then
                print "Total time: ", Cputime(t);
                print "";
            end if;


        end if;


        va:=[ Pi!x : x in resa ] cat [Pi.3];
        vx:=[ Evaluate(x,[Pi.1,Pi.2]) : x in resx ] cat [xi];
        vy:=[ Evaluate(y,[Pi.1,Pi.2]) : y in resy ] cat [yi];
        vone:=[Pi!1] cat [ Pi!0 : j in [1..i]];

        // only x^2 and y^2 show up...
        vx2:=WittPower(vx,2 : pols:=pols);
        vy2:=[ Evaluate(x,[Pi.2,Pi.1] cat [Pi.j : j in [3..(M+4)]]) : x in vx2 ];

        // vvars:=vx cat vy;
        vvars:=vx2 cat vy2;

        // Compute the Greenberg Transform
        if verb or timeit then
            print "Computing the GT.";
        end if;

        if timeit then
            t:=Cputime();
        end if;


        // LeftGT:=GT( [[* vone,2,0 *], [* vone,0,2 *]] : pols:=pols, vvars:=vvars);
        // RightGT:=GT( [[* va,2,2 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);
        LeftGT:=GT( [[* vone,1,0 *], [* vone,0,1 *]] : pols:=pols, vvars:=vvars);
        RightGT:=GT( [[* va,1,1 *], [* vone,0,0 *]] : pols:=pols, vvars:=vvars);

        if timeit then
            print "Total time: ", Cputime(t);
            print "";
        end if;

        if timeit then
            print "Computing the equations.";
            t:=Cputime();
        end if;


        if timeit then
            print "    Difference...";
            t:=Cputime();
        end if;

        difference:=RightGT[i+1] - LeftGT[i+1];

        if timeit then
            print "    Time: ", Cputime(t);
            print "";
        end if;

        // We need to add the extra conditions from tau(0,1)=(0,1)
        maxd := Degree(difference,1);

        // this adds that xi(1) = yi(1) = 0
        difference +:= Evaluate(xi, Pi.1, 1)*Pi.1^(maxd + 1);

        if timeit then
            print "    Reducing...";
            t:=Cputime();
        end if;

        // difference := reduce_pol(difference,a0,Pi!1);

        if timeit then
            print "    Time: ", Cputime(t);
            print "";
        end if;


        if timeit then
            print "    Matrix/vector...";
            t:=Cputime();
        end if;

        // collect the coefficients, which then have to be zero
        eqts:=[];
        for coefx in Coefficients(difference, Pi.1) do
            for coefxy in Coefficients(coefx, Pi.2) do
                if coefxy ne 0 then
                    Append(~eqts, coefxy);
                end if;
            end for;
        end for;

        neqts:=#eqts;

        Mat:=Matrix(F,1 + M,neqts,
                [[Coefficient(eqts[j],k+2,1) : j in [1..neqts]]
                        : k in [1..(1+M)]]);

        vec:=Vector(F,
                    [ -Evaluate(eqts[j], [ 0 : k in [1..(3+M+1)] ]) : j in [1..neqts] ]);

        if timeit then
            print "    Time: ", Cputime(t);
        end if;


        if timeit then
            print "Total time: ", Cputime(t);
            print "";
        end if;

        if verb or timeit then
            print "Solving the system";
        end if;

        if timeit then
            t:=Cputime();
        end if;

        vsol:=Solution(Mat,vec);

        // to convert solutions to Pres/F
        evalvec:=[x0,y0] cat [ vsol[j] : j in [1..1+M]] cat [0];

       // print #evalvec;

        Append(~resa,vsol[1]);
        Append(~resx,Evaluate(xi,evalvec));
        Append(~resy,Evaluate(yi,evalvec));

        if timeit then
            print "Total time: ", Cputime(t);
        end if;

    end for;

    return resa, resx, resy;

end function;
