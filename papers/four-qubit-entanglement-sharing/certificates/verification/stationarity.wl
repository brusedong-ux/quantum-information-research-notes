(* Exact identities for obtaining all stationary parameters, with independent
   second-derivative verification in paired_hessian.wl. *)
ClearAll["Global`*"];
check[name_, expr_] := If[Together[expr] === 0, Print["PASS ", name],
  Print["FAIL ", name]; Exit[1]];
u=k b;
den=(1+u)^2(3-k+2u);
vv=(3+u)(1-3k+5u-k u+2u^2)/den;
q0=b(1-v)/(1-b);
ss=(2/(1+u)+2v-q0)/(2+u);
check["necessary linear equation for v",
 q0^2-(1+v-ss)^2+4v u^2/(1+u)^2-
  b^2(1+k)(v-1)den(v-vv)/((1-b)^2(1+u)^2(2+u)^2)];
check["necessary purity",((ss+v)/.v->vv)-
 (9-19k+30u-8k u+15u^2-k u^2+2u^3)/den];
check["necessary squared-sum",((1-v)/(1-b)/.v->vv)-
 4k(2+u)/den];
(* The expansion at the alpha=6 endpoint, before eliminating the purity parameter. *)
p=1/4+(1-g)(6-2g-g^2)/(2(2+g^2)^2);
a=g(2+g)^2/(2+g^2)^2;
e=p-1/4;
check["marginal expansion",Limit[(a-1+2e-4e^2)/e^2,g->1]];
check["cubic gap at power six",Limit[(1+(2-4p)^3-2a^3)/e^3,g->1]-336];
Exit[0];
