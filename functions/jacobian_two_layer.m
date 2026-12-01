function J = jacobian_two_layer(par,net,x,W,ep,D)
% Eqs. (5)-(6): J = R + ep*Sintra + D*Sinter
R = par.r - 2*par.r*x/par.K - W*par.H./((x+par.H).^2);
J = diag(R) + ep*net.Sintra + D*net.Sinter;
end
