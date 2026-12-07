(* Exact identities used in the high-purity spectral bounds and switch proof. *)
ClearAll["Global`*"];
check[name_, expr_] := If[Together[expr] === 0, Print["PASS ",name],
    Print["FAIL ",name];Exit[1]];
n=16+10g-2g^2+3g^3;
p=1/4+(1-g)(6-2g-g^2)/(2(2+g^2)^2);
a=g(2+g)^2/(2+g^2)^2;
d=2(1-p);
r=4(2+g)^2/n;
j=3(2+g^2)^2(2+2g-g^2)(32+26g+2g^2+3g^3)/(8(2+g)^4 n);
check["normalized squared boundary",2a/d-r];
check["regular endpoint factor",(1-r^(-2))/d-j];
check["endpoint asymptotic", Limit[(r-1)/d,g->0]-3/16];
(* On 0<=g<=1/2 the first factor below is negative since 6g^2<=3g.
   The second is negative since the positive monomials at 1/2 sum to <186.
   These signs prove j'<0 on every interval used by the first checker. *)
fac=-4-6g+6g^2+g^3;
bpol=-416-32g+628g^2+188g^3+32g^4+92g^5-15g^6+9g^7;
check["monotonic spectral factor",D[j,g]+3(2+g^2)fac bpol/(4(2+g)^5 n^2)];
If[!(628/4+188/8+32/16+92/32+9/128<186),Exit[1]];
check["monotonic D", D[d,g]-(16+20g-30g^2+2g^3+g^4)/(2+g^2)^3];
t=2-4p; nn=(4-g)/(2+g);
np=D[nn,g]/nn; dp=D[a,g]/a-D[t,g]/t;
check["slope of equal branch",2D[a,g]/D[t,g]-(2+g)/(4-g)];
f=Together[np/dp]; pol=-128+640g-464g^2+208g^3+52g^4-176g^5+64g^6-8g^7+g^8;
check["monotonicity identity for the low-purity crossing",
   D[f,g]-6pol/((g-4)^2(g-2)^2 fac^2)];
check["upper endpoint of derivative ratio",Limit[f,g->1]-2];
q1=1+p2^2+(1-p2)^2((1-j2)^2+j2^2); v2=4-2q1 ta;
l1=1-ta;l2=ta p2;l3=ta(1-p2)(1-j2);l4=ta(1-p2)j2;
check["purity constraint",2(1-l1^2-l2^2-l3^2-l4^2)-ta v2];
Exit[0];
