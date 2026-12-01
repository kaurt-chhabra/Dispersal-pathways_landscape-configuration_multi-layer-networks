function dz = rhs_two_layer(z,par,net,W,ep,D)
% Eqs. (1)-(2). z = [x1; x2], biomass in layer 1 and layer 2.
n = numel(z)/2;
x1 = max(z(1:n),0);
x2 = max(z(n+1:end),0);
F1 = par.r*x1.*(1-x1/par.K) - W*x1./(x1+par.H);
F2 = par.r*x2.*(1-x2/par.K) - W*x2./(x2+par.H);
dz = [F1 + ep*(net.M1*x1) + D*(net.B*x2  - net.Drow*x1); ...
      F2 + ep*(net.M2*x2) + D*(net.B'*x1 - net.Dcol*x2)];
end
