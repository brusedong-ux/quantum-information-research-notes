load('six_qubit_projection.mat','Q','c','b');
syms k h real
R=(1+3*k^2)*b-(1+3*h^2)*c;
S=(k+k^2)*b-(h-h^2)*c;
Pnum=(1+3*k^4)*b^2-6*c*b*(1+3*k^2*h^2)+c^2*(1+3*h^4);
tests={3*Pnum-2*R^2,48*S^2-7*R^2};
names={'P_equal_one_third','Y_equal_seven_fourths'};
for j=1:2
    fprintf('%s:\n',names{j}); f=factor(resultant(Q,expand(tests{j}),h));disp(f);
    factors=cell(numel(f),1);
    for i=1:numel(f)
        factors{i}=char(f(i));
    end
    fid=fopen([names{j} '_factors.txt'],'w');
    fprintf(fid,'%s\n',factors{:});fclose(fid);
end
save('six_qubit_bound_projection.mat','R','S','Pnum');
