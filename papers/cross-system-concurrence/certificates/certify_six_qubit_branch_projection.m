% Projection polynomials: parameter values at which real roots/physical
% inequalities can change. Exact symbolic arithmetic, no random searches.
syms k h real
Q=(12*k^3-3*k)*h^4+(-12*k^4+9*k^2+8*k+1)*h^3 ...
    -(9*k^3+3*k)*h^2+(3*k^4+8*k^3+3*k^2-16*k-4)*h-k^3+4*k;
c=4*k+3*h*k-3*h*k^3-9*k^2+3*k^4+2;
b=-9*h^3*k+9*h^2*k^2+9*h*k-3*k^2-4*k-2;
tests={diff(Q,h),c,b+c,k^2*b+h^2*c,b,h};
names={'discriminant','z_zero','z_one','inner_zero','denominator','h_zero'};
for j=1:numel(tests)
    fprintf('%s:\n',names{j}); disp(factor(resultant(Q,tests{j},h)));
end
fprintf('k=1/2 Q:');disp(factor(subs(Q,k,sym(1)/2)));
fprintf('k=1 Q:');disp(factor(subs(Q,k,1)));
fprintf('k=2 Q:');disp(factor(subs(Q,k,2)));
save('six_qubit_projection.mat','Q','c','b');
