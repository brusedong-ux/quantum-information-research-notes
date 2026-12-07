load('six_qubit_projection.mat','Q','c','b');
load('six_qubit_bound_projection.mat','R','S','Pnum');
syms k h real
fprintf('Second denominator resultant:\n');
b2=4*h-3*h*k+3*h^3*k+9*h^2-3*h^4-2;
disp(factor(resultant(Q,b2,h)));
% Numerator of dP/dk along Q(k,h)=0, omitting nonzero scale factors.
Dk=diff(Pnum,k)*R-2*Pnum*diff(R,k);
Dh=diff(Pnum,h)*R-2*Pnum*diff(R,h);
N=expand(Dk*diff(Q,h)-Dh*diff(Q,k));
fprintf('Purity derivative resultant:\n');
f=factor(resultant(Q,N,h));disp(f);
fid=fopen('purity_derivative_factors.txt','w');
for j=1:numel(f), fprintf(fid,'%s\n',char(f(j))); end
fclose(fid);
